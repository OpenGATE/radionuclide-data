#!/usr/bin/env python3
"""
Convert the ENSDF raw files (raw/ensdf/*.csv.gz) into data/ensdf/<name>.json (readme 004).

One file per parent state (ground state or isomer). Values are kept as the source
text (Decimal), the % are turned into fractions by shifting the decimal point.
data/ensdf/ is emptied first, so a nuclide removed from the source disappears.

Usage: python scripts/ensdf_to_json.py [--nuclides Lu-177 Tc-99m]
"""
import argparse
import csv
import datetime
import gzip
import io
import json
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "raw" / "ensdf"
OUT = ROOT / "data" / "ensdf"
API = "https://nds.iaea.org/relnsd/v1/data?fields=decay_rads&nuclides={}&rad_types=g"
PROVIDES = ["gamma", "X", "beta-", "beta+", "ce", "auger", "alpha", "spectra:beta-", "spectra:beta+"]
MODES = {"B-": "B-", "EC+B+": "B+EC", "EC": "EC", "B+": "B+", "IT": "IT", "A": "A", "2B-": "2B-", "SF": "SF"}
MONTHS = {m: i + 1 for i, m in enumerate("Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split())}

warnings = defaultdict(int)


def num(s):
    """Source text -> Decimal (or None)."""
    s = (s or "").strip()
    if not s:
        return None
    try:
        return Decimal(s)
    except InvalidOperation:
        warnings[f"not a number: {s}"] += 1
        return None


def lvl(s):
    """Level energy: a number, or the text for levels above an unknown one ('X+102.89')."""
    s = (s or "").strip()
    if not s:
        return None
    try:
        return Decimal(s)
    except InvalidOperation:
        return s


def frac(s):
    """'6.223' (%) -> Decimal('0.06223')"""
    d = num(s)
    return None if d is None else d.scaleb(-2)


def text(s):
    s = (s or "").strip()
    return s or None


def read(name):
    """Header (list) and rows (lists) of raw/ensdf/<name>.csv.gz"""
    t = gzip.decompress((RAW / f"{name}.csv.gz").read_bytes()).decode()
    r = list(csv.reader(io.StringIO(t)))
    return r[0], [x for x in r[1:] if x]


def getter(header):
    """col(row, name, k): value of the k-th column called name (bm has 'unc_me' twice)."""
    pos = defaultdict(list)
    for i, h in enumerate(header):
        pos[h].append(i)

    def col(row, name, k=0):
        return row[pos[name][k]] if name in pos else ""  # bin_beta has no p_energy_shift

    return col


def parent_key(col, r):
    z, n = int(col(r, "p_z")), int(col(r, "p_n"))
    return z, n, num(col(r, "p_energy")) or Decimal(0), col(r, "p_energy_shift").strip()


def iso_date(s):
    """'30-Aug-2019' -> '2019-08-30'"""
    try:
        d, m, y = s.strip().split("-")
        return datetime.date(int(y), MONTHS[m.capitalize()], int(d)).isoformat()
    except (ValueError, KeyError):
        return text(s)


class Parent:
    def __init__(self):
        self.tables = defaultdict(list)
        self.spectra = defaultdict(lambda: ([], [], []))
        self.modes = {}
        self.info = {}


def collect():
    parents = defaultdict(Parent)

    def common(p, col, r):
        if not p.info:
            p.info = {
                "symbol": col(r, "p_symbol"),
                "half_life_s": num(col(r, "half_life_sec")),
                "half_life_unc_s": num(col(r, "unc_hls")),
                "authors": " ".join(col(r, "ensdf_authors").split()),
                "cutoff": col(r, "ensdf_publication_cut-off"),
                "extraction": col(r, "Extraction_date"),
            }
        mode = col(r, "decay")
        if mode and mode not in p.modes:
            dz, dn = col(r, "d_z"), col(r, "d_n")
            daughter = f"{col(r, 'd_symbol')}-{int(dz) + int(dn)}" if dz and dn else None
            p.modes[mode] = (frac(col(r, "decay_%")), frac(col(r, "unc_d")), daughter)

    # gamma (the g query also gives the X-rays: no start level, taken from x instead)
    h, rows = read("decay_rads_g")
    col = getter(h)
    for r in rows:
        p = parents[parent_key(col, r)]
        common(p, col, r)
        if not col(r, "start_level_energy").strip():
            continue
        p.tables["gamma"].append([
            num(col(r, "energy")), num(col(r, "unc_en")), frac(col(r, "intensity")), frac(col(r, "unc_i")),
            lvl(col(r, "start_level_energy")), lvl(col(r, "end_level_energy")),
            text(col(r, "multipolarity")), num(col(r, "conversion_coeff")), num(col(r, "unc_cc")),
        ])

    for name, kinds in [("decay_rads_x", {"X": "X"}), ("decay_rads_e", {"CE": "ce", "AU": "auger"})]:
        h, rows = read(name)
        col = getter(h)
        for r in rows:
            p = parents[parent_key(col, r)]
            common(p, col, r)
            kind = kinds.get(col(r, "type"))
            if kind is None:
                warnings[f"{name}: type {col(r, 'type')}"] += 1
                continue
            p.tables[kind].append([
                num(col(r, "energy")), num(col(r, "unc_en")), frac(col(r, "intensity")), frac(col(r, "unc_i")),
                text(col(r, "shell")),
            ])

    h, rows = read("decay_rads_a")
    col = getter(h)
    for r in rows:
        p = parents[parent_key(col, r)]
        common(p, col, r)
        p.tables["alpha"].append([
            num(col(r, "energy")), num(col(r, "unc_en")), frac(col(r, "intensity")), frac(col(r, "unc_i")),
            lvl(col(r, "daughter_level_energy")),
        ])

    h, rows = read("decay_rads_bm")
    col = getter(h)
    for r in rows:
        p = parents[parent_key(col, r)]
        common(p, col, r)
        if not col(r, "mean_energy").strip():
            continue
        p.tables["beta-"].append([
            num(col(r, "mean_energy")), num(col(r, "unc_me", 0)),
            frac(col(r, "intensity_beta")), frac(col(r, "unc_ib")),
            num(col(r, "max_energy")), num(col(r, "unc_me", 1)),
            lvl(col(r, "daughter_level_energy")), num(col(r, "log_ft")), num(col(r, "unc_lf")),
        ])

    h, rows = read("decay_rads_bp")
    col = getter(h)
    for r in rows:
        p = parents[parent_key(col, r)]
        common(p, col, r)
        if not col(r, "mean_energy").strip():
            continue  # pure EC branch
        p.tables["beta+"].append([
            num(col(r, "mean_energy")), num(col(r, "unc_me")),
            frac(col(r, "intensity_beta")), frac(col(r, "unc_ib")),
            lvl(col(r, "daughter_level_energy")), num(col(r, "log_ft")), num(col(r, "unc_lf")),
        ])

    for t in ["bm", "bp"]:
        h, rows = read(f"bin_beta_{t}")
        col = getter(h)
        for r in rows:
            key = parent_key(col, r)
            if key not in parents:
                warnings[f"bin_beta_{t}: spectrum without lines"] += 1
            e, d, u = parents[key].spectra["beta-" if t == "bm" else "beta+"]
            e.append(num(col(r, "bin_en")))
            d.append(num(col(r, "dn_de")))
            u.append(num(col(r, "unc_dn_de")))

    # ground states: decay modes and half-life (also for states without radiation rows)
    h, rows = read("ground_states")
    col = getter(h)
    gs = {}
    for r in rows:
        gs[(int(col(r, "z")), int(col(r, "n")))] = r
    return parents, gs, col


COLUMNS = {
    "gamma": ["energy_keV", "energy_unc_keV", "intensity", "intensity_unc", "level_start_keV",
              "level_end_keV", "multipolarity", "conversion_coeff", "conversion_coeff_unc"],
    "X": ["energy_keV", "energy_unc_keV", "intensity", "intensity_unc", "shell"],
    "ce": ["energy_keV", "energy_unc_keV", "intensity", "intensity_unc", "shell"],
    "auger": ["energy_keV", "energy_unc_keV", "intensity", "intensity_unc", "shell"],
    "alpha": ["energy_keV", "energy_unc_keV", "intensity", "intensity_unc", "level_end_keV"],
    "beta-": ["energy_keV", "energy_unc_keV", "intensity", "intensity_unc", "max_energy_keV",
              "max_energy_unc_keV", "level_end_keV", "log_ft", "log_ft_unc"],
    "beta+": ["energy_keV", "energy_unc_keV", "intensity", "intensity_unc", "level_end_keV",
              "log_ft", "log_ft_unc"],
}


def names(parents):
    """(Z, N, level, shift) -> 'Lu-177', 'Lu-177m', 'Ir-192m2' (isomers by increasing level)."""
    by_zn = defaultdict(list)
    for k in parents:
        by_zn[k[:2]].append(k)
    out = {}
    for (z, n), keys in by_zn.items():
        sym = parents[keys[0]].info.get("symbol") or "?"
        base = f"{sym}-{z + n}"
        iso = sorted((k for k in keys if k[2] != 0 or k[3]), key=lambda k: (k[2], k[3]))
        for k in keys:
            if k[2] == 0 and not k[3]:
                out[k] = base
        for i, k in enumerate(iso):
            out[k] = base + ("m" if i == 0 else f"m{i + 1}")
    return out


def trapezoid(e, d):
    s = 0.0
    for i in range(len(e) - 1):
        s += (float(e[i + 1]) - float(e[i])) * (float(d[i]) + float(d[i + 1])) / 2
    return Decimal(f"{s:.6g}")


def drop_totals(name, p):
    """
    The IAEA tables give the K shell X-rays and Auger electrons twice: the
    components (X: KpB1, KpB2; Auger: KLL, KLX, KXY) and their sum (X: KB;
    Auger: K). The ce lines of the N shell may be given as N, O... and as
    their sum N+, at the same energy. The sums are dropped, so that the
    intensities can be added (readme 001). A sum is kept (with a warning) if
    it does not match its components within 15 %.
    """
    for kind, total, comps in (("X", "KB", ("KpB1", "KpB2")), ("auger", "K", ("KLL", "KLX", "KXY"))):
        rows = p.tables.get(kind, [])
        tot = [r for r in rows if r[4] == total]
        com = [r for r in rows if r[4] in comps]
        if not tot or not com:
            continue
        st = sum(r[2] or 0 for r in tot)
        sc = sum(r[2] or 0 for r in com)
        if st > 0 and abs(float(sc / st) - 1) > 0.15:
            warnings[f"{kind} {total} kept: sum of the components / {total} = {float(sc / st):.2f} ({name})"] += 1
            continue
        p.tables[kind] = [r for r in rows if r[4] != total]
        warnings[f"{kind} {total} dropped (sum of {'+'.join(comps)})"] += 1
    rows = p.tables.get("ce", [])
    n_energies = {r[0] for r in rows if r[4] == "N" and r[0] is not None}
    keep = [r for r in rows if not (r[4] == "N+" and r[0] in n_energies)]
    if len(keep) < len(rows):
        warnings["ce N+ dropped (N at the same energy)"] += len(rows) - len(keep)
        p.tables["ce"] = keep


def build(key, name, p, gs, gcol):
    z, n, level, shift = key
    drop_totals(name, p)
    modes = []
    for m, (f, fu, dau) in p.modes.items():
        modes.append({"mode": MODES.get(m, "other"), "fraction": f, "fraction_unc": fu, "daughter": dau})
    if level == 0 and not shift and (z, n) in gs:  # modes without radiation rows
        r = gs[(z, n)]
        for i in (1, 2, 3):
            m = gcol(r, f"decay_{i}")
            if m and m not in p.modes:
                modes.append({"mode": MODES.get(m, "other"), "fraction": frac(gcol(r, f"decay_{i}_%")),
                              "fraction_unc": frac(gcol(r, f"unc_{i}")), "daughter": None})
    emissions = {}
    for t, cols in COLUMNS.items():
        if p.tables.get(t):
            rows = sorted(p.tables[t], key=lambda r: (r[0] is None, r[0] or 0))
            emissions[t] = {"columns": cols, "data": rows}
    spectra = {}
    for t, (e, d, u) in p.spectra.items():
        if e:
            spectra[t] = {"binning": "points", "energy_keV": e, "dn_de": d, "dn_de_unc": u,
                          "normalisation": trapezoid(e, d)}
    info = p.info
    level_txt = f"{level}" + (f"+{shift}" if shift else "")
    obj = {
        "schema_version": 1,
        "nuclide": {
            # a level above one of unknown energy ('0+X') has no known energy: null
            "name": name, "Z": z, "A": z + n, "level_keV": None if shift else level,
            "half_life_s": info.get("half_life_s"), "half_life_unc_s": info.get("half_life_unc_s"),
            "name_in_source": f"{z + n}{(info.get('symbol') or '').lower()} level {level_txt} keV",
        },
        "source": {
            "database": "ensdf",
            "evaluation": f"ENSDF, {info.get('authors', '')}",
            "evaluation_date": iso_date(info.get("cutoff", "")),
            "url": API.format(f"{z + n}{(info.get('symbol') or '').lower()}"),
            "raw": "raw/ensdf/decay_rads_*.csv.gz, raw/ensdf/bin_beta_*.csv.gz",
            "extraction_date": info.get("extraction", ""),
            "provides": PROVIDES,
        },
        "decay_modes": modes,
        "emissions": emissions,
    }
    if spectra:
        obj["spectra"] = spectra
    return obj


def dumps(v, indent=0, key=None):
    """JSON with Decimal kept as written, table rows one per line, arrays of numbers on one line."""
    pad, pad1 = " " * indent, " " * (indent + 1)
    if v is None:
        return "null"
    if isinstance(v, Decimal):
        s = str(v)
        return s if s not in ("-0", "-0.0") else s[1:]
    if isinstance(v, (bool, int, float, str)):
        return json.dumps(v)
    if isinstance(v, dict):
        items = [f"{pad1}{json.dumps(k)}: {dumps(x, indent + 1, k)}" for k, x in v.items()]
        return "{\n" + ",\n".join(items) + "\n" + pad + "}"
    if isinstance(v, list):
        if key == "data":
            return "[\n" + ",\n".join(pad1 + dumps(r, 0, "row") for r in v) + "\n" + pad + "]"
        if key in ("row", "columns", "energy_keV", "dn_de", "dn_de_unc", "provides"):
            return "[" + ", ".join(dumps(x) for x in v) + "]"
        return "[\n" + ",\n".join(pad1 + dumps(x, indent + 1) for x in v) + "\n" + pad + "]"
    raise TypeError(type(v))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--nuclides", nargs="*", help="e.g. Lu-177 Tc-99m (default: all)")
    args = p.parse_args()

    parents, gs, gcol = collect()
    nm = names(parents)
    OUT.mkdir(parents=True, exist_ok=True)
    if not args.nuclides:
        for f in OUT.glob("*.json"):
            f.unlink()
    n = 0
    for key in sorted(parents, key=lambda k: (k[0] + k[1], k[0], k[2], k[3])):
        if key[0] == 0:
            continue  # the free neutron
        name = nm[key]
        if args.nuclides and name not in args.nuclides:
            continue
        obj = build(key, name, parents[key], gs, gcol)
        (OUT / f"{name}.json").write_text(dumps(obj) + "\n")
        n += 1
    print(f"{n} files in {OUT}")
    for w, c in sorted(warnings.items()):
        print(f"warning: {w} ({c})")


if __name__ == "__main__":
    main()
