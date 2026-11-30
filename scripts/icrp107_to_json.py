#!/usr/bin/env python3
"""
Convert the ICRP 107 raw files (raw/icrp107/ICRP-07.*) into data/icrp107/<name>.json (readme 004).

- ICRP-07.NDX: half-life, decay modes, daughters and branching (fixed-width columns).
- ICRP-07.RAD: per nuclide, a header 'name half-life n', then n rows 'code yield energy
  label' (yield per decay, energy in MeV). Codes: 1 gamma (G, PG prompt and DG delayed
  fission gammas), 2 X, 3 annihilation (AQ), 4 beta+ (mean energy), 5 beta- (B-, DB
  delayed fission betas), 6 conversion electrons (IE), 7 Auger (AE), 8 alpha,
  9 alpha recoil (AR), 10 fission fragments, 11 neutrons. The label is kept in 'type'.
- ICRP-07.BET: per nuclide, 'name n' then n points 'E (MeV) dN/dE (1/MeV per decay)'.
  One spectrum per nuclide: beta- and beta+ together when a nuclide has both
  (stored as 'beta', e.g. Cu-64), else 'beta-' or 'beta+'.
- No uncertainties (null). MeV -> keV, 1/MeV -> 1/keV by shifting the decimal point.
- Names: ICRP writes the isomers m, n (Ir-192n). The isomer takes the name and the
  level energy of the ENSDF isomer of the same nuclide with the closest half-life
  (within a factor 1.3), from data/ensdf/ (run the ENSDF conversion first); else m, m2,
  m3 for m, n, p, and level null. The ICRP name is kept in nuclide.name_in_source.
- Half-life units: ms, us, s, m, h, d, y; 1 y = 365.2422 d (as ENSDF).

Usage: python scripts/icrp107_to_json.py [--nuclides Lu-177 Tc-99m]
"""
import argparse
import csv
import gzip
import io
import json
import math
import re
import sys
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ensdf_to_json import dumps, trapezoid  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "raw" / "icrp107"
OUT = ROOT / "data" / "icrp107"
ENSDF = ROOT / "data" / "ensdf"
INFO = json.loads((RAW / "download_info.json").read_text())
PROVIDES = ["gamma", "X", "annihilation", "beta-", "beta+", "ce", "auger", "alpha",
            "alpha_recoil", "fission_fragment", "neutron", "spectra:beta-", "spectra:beta+", "spectra:beta"]
KINDS = {1: "gamma", 2: "X", 3: "annihilation", 4: "beta+", 5: "beta-", 6: "ce", 7: "auger",
         8: "alpha", 9: "alpha_recoil", 10: "fission_fragment", 11: "neutron"}
UNITS = {"us": Decimal("1e-6"), "ms": Decimal("1e-3"), "s": Decimal(1), "m": Decimal(60),
         "h": Decimal(3600), "d": Decimal(86400), "y": Decimal("365.2422") * 86400}
COLUMNS = ["energy_keV", "energy_unc_keV", "intensity", "intensity_unc", "type"]
NAME = re.compile(r"^([A-Z][a-z]?)-(\d+)([a-z]?)$")

warnings = defaultdict(int)


def lines_of(path):
    data = path.read_bytes()
    if path.suffix == ".gz":
        data = gzip.decompress(data)
    return data.decode("latin-1").replace("\r", "").split("\n")


def read_ndx():
    """name -> dict(half_life, unit, mode, daughters [(name, branching)])"""
    out = {}
    for line in lines_of(RAW / "ICRP-07.NDX")[1:]:
        if len(line) < 152:
            continue
        name = line[0:7].strip()
        daughters = []
        for start in (53, 78, 103, 128):
            d, br = line[start:start + 7].strip(), line[start + 13:start + 24].strip()
            if d:
                daughters.append((d, Decimal(br)))
        out[name] = {"hl": Decimal(line[7:15].strip()), "unit": line[15:17].strip(),
                     "mode": line[17:25].strip(), "daughters": daughters}
    return out


def read_blocks(path, row):
    """RAD or BET: name -> list of rows (a header line, then n rows)."""
    out, lines, i = {}, lines_of(path), 0
    while i < len(lines):
        f = lines[i].split()
        if f and NAME.match(f[0]):
            n = int(f[-1])
            out[f[0]] = [row(x.split()) for x in lines[i + 1:i + 1 + n]]
            i += n + 1
        else:
            i += 1
    return out


def ensdf_states():
    """(Z, A) -> list of (half_life_s, level_keV, name) of the ENSDF isomers; symbol -> Z
    (from the ENSDF ground states, all elements)."""
    states, z_of = defaultdict(list), {}
    for f in ENSDF.glob("*.json"):
        n = json.loads(f.read_text())["nuclide"]
        if re.search(r"m\d?$", n["name"]):
            states[(n["Z"], n["A"])].append((n["half_life_s"], n["level_keV"], n["name"]))
    gs = gzip.decompress((ROOT / "raw" / "ensdf" / "ground_states.csv.gz").read_bytes()).decode()
    for r in csv.DictReader(io.StringIO(gs)):
        z_of[r["symbol"].capitalize()] = int(r["z"])
    return states, z_of


def canonical(icrp_name, hl_s, states, z_of):
    sym, a, iso = NAME.match(icrp_name).groups()
    z = z_of.get(sym)
    if z is None:
        warnings[f"unknown element {sym}"] += 1
    if not iso:
        return f"{sym}-{a}", z, int(a), Decimal(0)
    best = None
    for t, level, name in states.get((z, int(a)), []):
        if t and hl_s and abs(math.log(t / float(hl_s))) < math.log(1.3):
            if best is None or abs(math.log(t / float(hl_s))) < abs(math.log(best[0] / float(hl_s))):
                best = (t, level, name)
    if best:
        return best[2], z, int(a), None if best[1] is None else Decimal(str(best[1]))
    warnings["isomer without ENSDF match (level null)"] += 1
    suffix = {"m": "m", "n": "m2", "p": "m3"}.get(iso, "m9")
    return f"{sym}-{a}{suffix}", z, int(a), None


def mode_of(parent_z, parent_a, daughter, mode_str, z_of):
    m = re.match(r"^([A-Z][a-z]?)-(\d+)", daughter)
    dz, da = z_of.get(m.group(1)), int(m.group(2))
    if dz is None:
        return "other"
    if da == parent_a - 4 and dz == parent_z - 2:
        return "A"
    if da == parent_a and dz == parent_z:
        return "IT"
    if da == parent_a and dz == parent_z + 1:
        return "B-"
    if da == parent_a and dz == parent_z + 2:
        return "2B-"
    if da == parent_a and dz == parent_z - 1:
        if "B+" in mode_str:
            return "B+EC" if "EC" in mode_str else "B+"
        return "EC"
    return "other"


def build(icrp_name, ndx, rad, bet, states, z_of):
    hl_s = ndx["hl"] * UNITS[ndx["unit"]]
    name, z, a, level = canonical(icrp_name, hl_s, states, z_of)
    tables = defaultdict(list)
    for code, y, e, label in rad:
        tables[KINDS[code]].append([e.scaleb(3), None, y, None, label])
    emissions = {}
    for kind in KINDS.values():
        if tables[kind]:
            emissions[kind] = {"columns": COLUMNS, "data": sorted(tables[kind], key=lambda r: r[0])}
    modes = []
    for d, br in ndx["daughters"]:
        if d == "SF":  # spontaneous fission: listed as a daughter called SF
            modes.append({"mode": "SF", "fraction": br, "fraction_unc": None, "daughter": None})
        else:
            modes.append({"mode": mode_of(z, a, d, ndx["mode"], z_of), "fraction": br,
                          "fraction_unc": None, "daughter": d})
    obj = {
        "schema_version": 1,
        "nuclide": {"name": name, "Z": z, "A": a, "level_keV": level, "half_life_s": hl_s,
                    "half_life_unc_s": None, "name_in_source": icrp_name},
        "source": {
            "database": "icrp107",
            "evaluation": "ICRP Publication 107 (2008), A. Endo and K.F. Eckerman",
            "evaluation_date": "2008",
            "url": INFO["url"],
            "raw": "raw/icrp107/ICRP-07.NDX, ICRP-07.RAD.gz, ICRP-07.BET.gz",
            "extraction_date": INFO["import_date"],
            "provides": PROVIDES,
        },
        "decay_modes": modes,
        "emissions": emissions,
    }
    if bet:
        has_m, has_p = bool(tables["beta-"]), bool(tables["beta+"])
        kind = "beta" if has_m and has_p else ("beta+" if has_p else "beta-")
        e = [x[0].scaleb(3) for x in bet]
        d = [x[1].scaleb(-3) for x in bet]
        obj["spectra"] = {kind: {"binning": "points", "energy_keV": e, "dn_de": d,
                                 "normalisation": trapezoid(e, d)}}
    return obj


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--nuclides", nargs="*", help="ICRP names, e.g. Lu-177 Ir-192n (default: all)")
    args = p.parse_args()
    ndx = read_ndx()
    rad = read_blocks(RAW / "ICRP-07.RAD.gz",
                      lambda f: (int(f[0]), Decimal(f[1]), Decimal(f[2]), f[3] if len(f) > 3 else None))
    # fixed width: 'E' has 5 decimals, and fills the space above 10 MeV ('10.000001.711E-03')
    bet_row = re.compile(r"^\s*(\d+\.\d{5})\s*(\S+)$")
    bet = read_blocks(RAW / "ICRP-07.BET.gz",
                      lambda f: tuple(Decimal(x) for x in bet_row.match(" ".join(f)).groups()))
    states, z_of = ensdf_states()
    OUT.mkdir(parents=True, exist_ok=True)
    if not args.nuclides:
        for f in OUT.glob("*.json"):
            f.unlink()
    n, seen = 0, {}
    for icrp_name in ndx:
        if args.nuclides and icrp_name not in args.nuclides:
            continue
        obj = build(icrp_name, ndx[icrp_name], rad.get(icrp_name, []), bet.get(icrp_name), states, z_of)
        name = obj["nuclide"]["name"]
        if name in seen:
            warnings[f"two ICRP names give {name}: {seen[name]}, {icrp_name}"] += 1
        seen[name] = icrp_name
        (OUT / f"{name}.json").write_text(dumps(obj) + "\n")
        n += 1
    print(f"{n} files in {OUT} ({len(ndx)} nuclides in the NDX, {len(rad)} in RAD, {len(bet)} in BET)")
    for w, c in sorted(warnings.items()):
        print(f"warning: {w} ({c})")


if __name__ == "__main__":
    main()
