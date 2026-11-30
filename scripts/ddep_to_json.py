#!/usr/bin/env python3
"""
Convert the DDEP raw files (raw/ddep/<name>.lara.txt) into data/ddep/<name>.json (readme 004).

- Only the rows of the nuclide itself: some files hold the whole chain, with a column
  'Parent' and one section per nuclide (Ac-225, Ac-228...).
- Types: g -> gamma, g511 -> annihilation, X... -> X, a and a* (long-range alpha, from
  an excited state) -> alpha. The DDEP type is kept in the column 'type'.
- X-ray totals (XKTot, XLTot...): skipped when the individual lines of the same shell
  are there (they would be counted twice); otherwise kept, at the middle of their
  energy range, with the range as text in 'energy_range_keV'.
- Levels are given by DDEP as indices (columns level_start_index, level_end_index).
- Decay modes from the line 'Daughter(s)'. The alpha branching is truncated in the
  text export ("1" for 100 %): when the fractions do not sum to 1, the alpha fraction
  is set to 1 - the other modes.
- Isomer level energy: from data/ensdf/<name>.json if present, else the QIT of DDEP.

Usage: python scripts/ddep_to_json.py [--nuclides Lu-177 Tc-99m]
"""
import argparse
import json
import re
import sys
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ensdf_to_json import dumps  # noqa: E402  (same JSON layout)

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "raw" / "ddep"
OUT = ROOT / "data" / "ddep"
ENSDF = ROOT / "data" / "ensdf"
URL = "https://www.lnhb.fr/nuclides/{}.lara.txt"
PROVIDES = ["gamma", "X", "annihilation", "alpha"]
MODES = {"B-": "B-", "B+, EC": "B+EC", "B+,EC": "B+EC", "EC": "EC", "B+": "B+",
         "I.T.": "IT", "alpha": "A", "SF": "SF", "2B-": "2B-"}
COLUMNS = ["energy_keV", "energy_unc_keV", "intensity", "intensity_unc", "type", "origin",
           "level_start_index", "level_end_index"]

warnings = defaultdict(int)


def num(s):
    s = (s or "").strip()
    if not s:
        return None
    try:
        return Decimal(s)
    except InvalidOperation:
        warnings[f"not a number: {s}"] += 1
        return None


def frac(s):
    d = num(s)
    return None if d is None else d.scaleb(-2)


def integer(s):
    s = (s or "").strip()
    try:
        return int(s)
    except ValueError:
        return None if not s else s


def parse(path):
    name = path.name.removesuffix(".lara.txt")
    lines = path.read_bytes().decode("utf-8", errors="replace").replace("\r", "").split("\n")
    head, rows, section, header = {}, [], name, None
    for line in lines:
        f = [x.strip() for x in line.split(";")]
        if line.startswith("---") and line.strip("- ").strip():
            section = line.strip("- ").strip()  # chain files: one section per nuclide
            continue
        if line.startswith("Energy (keV)"):
            header = f
            continue
        if header is None:
            if len(f) >= 2 and f[0]:
                head[f[0]] = f[1:]
            continue
        if len(f) < 6 or not f[0] or line.startswith("==="):
            continue
        row = dict(zip(header, f))
        parent = row.get("Parent") or section
        if parent != name:
            continue
        rows.append(row)
    return name, head, rows


def decay_modes(head):
    """'Daughter(s) ; (B-) ; Th-228 ; 100 ;  ; (alpha) ; Fr-224 ; 0 ;' -> modes"""
    f = head.get("Daughter(s)", [])
    modes, i = [], 0
    while i < len(f):
        m = re.match(r"\((.*)\)$", f[i])
        if m:
            mode = MODES.get(m.group(1).strip(), "other")
            if mode == "other":
                warnings[f"mode {m.group(1)}"] += 1
            daughter = f[i + 1] if i + 1 < len(f) else None
            fr = frac(f[i + 2]) if i + 2 < len(f) else None
            modes.append({"mode": mode, "fraction": fr, "fraction_unc": None, "daughter": daughter or None})
            i += 3
        else:
            i += 1
    # The text export truncates the alpha branching ("1" for 100 %, "3" for 35.93 %):
    # if the fractions do not sum to 1, the alpha fraction is 1 - the other modes.
    total = sum(x["fraction"] or 0 for x in modes)
    alphas = [x for x in modes if x["mode"] == "A"]
    if len(alphas) == 1 and abs(total - 1) > Decimal("0.001"):
        others = sum(x["fraction"] or 0 for x in modes if x["mode"] != "A")
        alphas[0]["fraction"] = 1 - others
        warnings["alpha fraction recomputed as 1 - other modes"] += 1
    elif abs(total - 1) > Decimal("0.001"):
        warnings[f"fractions sum to {total}"] += 1
    return modes


def level_of(name, head):
    m = re.match(r"([A-Z][a-z]?)-(\d+)(m\d?)?$", name)
    if not m.group(3):
        return Decimal(0)
    f = ENSDF / f"{name}.json"
    if f.exists():
        return Decimal(str(json.loads(f.read_text())["nuclide"]["level_keV"]))
    q = head.get("QIT")
    if q:
        return num(q[0])
    warnings[f"{name}: level energy unknown (0 used)"] += 1
    return Decimal(0)


def build(name, head, rows):
    m = re.match(r"([A-Z][a-z]?)-(\d+)", name)
    tables = defaultdict(list)
    shells_with_lines = set()
    for r in rows:
        t = r["Type"]
        if t.startswith("X") and not t.endswith("Tot"):
            shells_with_lines.add(t[1])  # K, L, M, N
    for r in rows:
        t = r["Type"]
        e_txt, rng = r["Energy (keV)"], None
        if t.startswith("X") and t.endswith("Tot"):
            if t[1] in shells_with_lines:
                continue
            if " - " in e_txt:
                lo, hi = (Decimal(x) for x in e_txt.split(" - "))
                rng, e_txt = e_txt, str((lo + hi) / 2)
        if t == "g":
            kind = "gamma"
        elif t == "g511":
            kind = "annihilation"
        elif t.startswith("X"):
            kind = "X"
        elif t in ("a", "a*"):
            kind = "alpha"
        else:
            warnings[f"type {t}"] += 1
            continue
        row = [num(e_txt), num(r["Ener. unc. (keV)"]), frac(r["Intensity (%)"]), frac(r["Int. unc. (%)"]),
               t, r.get("Origin") or None, integer(r.get("Lvl. start")), integer(r.get("Lvl. end"))]
        if kind == "X":
            row.append(rng)
        tables[kind].append(row)
    emissions = {}
    for kind in ["gamma", "X", "annihilation", "alpha"]:
        if tables[kind]:
            cols = COLUMNS + (["energy_range_keV"] if kind == "X" else [])
            data = sorted(tables[kind], key=lambda r: (r[0] is None, r[0] or 0))
            emissions[kind] = {"columns": cols, "data": data}
    hl = head.get("Half-life (s)", [None, None])
    ref = head.get("Reference", [""])[0]
    year = re.search(r"(\d{4})\s*$", ref)
    return {
        "schema_version": 1,
        "nuclide": {
            "name": name, "Z": int(head["Z"][0]), "A": int(m.group(2)), "level_keV": level_of(name, head),
            "half_life_s": num(hl[0]), "half_life_unc_s": num(hl[1]) if len(hl) > 1 else None,
            "name_in_source": name,
        },
        "source": {
            "database": "ddep",
            "evaluation": f"DDEP, {ref}",
            "evaluation_date": year.group(1) if year else None,
            "url": URL.format(name),
            "raw": f"raw/ddep/{name}.lara.txt",
            "extraction_date": DOWNLOAD_DATE,
            "provides": PROVIDES,
        },
        "decay_modes": decay_modes(head),
        "emissions": emissions,
    }


DOWNLOAD_DATE = json.loads((RAW / "download_info.json").read_text())["download_date"]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--nuclides", nargs="*", help="e.g. Lu-177 Tc-99m (default: all)")
    args = p.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if not args.nuclides:
        for f in OUT.glob("*.json"):
            f.unlink()
    n = 0
    for path in sorted(RAW.glob("*.lara.txt")):
        name, head, rows = parse(path)
        if args.nuclides and name not in args.nuclides:
            continue
        (OUT / f"{name}.json").write_text(dumps(build(name, head, rows)) + "\n")
        n += 1
    print(f"{n} files in {OUT}")
    for w, c in sorted(warnings.items()):
        print(f"warning: {w} ({c})")


if __name__ == "__main__":
    main()
