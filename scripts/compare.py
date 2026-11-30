#!/usr/bin/env python3
"""
Compare the three sources (readme 006). Write csv tables in --out:

- sources.csv: per source, number of nuclides (ground states, isomers), with
  gamma lines, with beta spectra; evaluation and extraction dates.
- overlap.csv: number of nuclides in each combination of sources.
- totals.csv: per nuclide, type and source: number of lines, yield (sum of the
  intensities, per decay) and energy per decay (sum of E x I, keV).
- gamma_lines.csv: gamma lines matched by energy between the sources, for the
  nuclides in at least two sources: one row per line, intensity of each source.
- half_life.csv: half-life of each source.
- beta_spectra.csv: per nuclide, type and source: integral and mean energy of the
  spectrum, endpoint, sum of the beta lines.

Then print, for the gamma lines, how many differ between two sources, and the main
lines of a few nuclides (--nuclides).

Usage: python scripts/compare.py --out /path/to/folder [--nuclides Lu-177 Tc-99m]
"""
import argparse
import csv
import statistics
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import radionuclide_data as rd  # noqa: E402

NUCLEAR_MEDICINE = ["F-18", "Ga-68", "Cu-64", "Zr-89", "Y-90", "Tc-99m", "In-111", "I-123", "I-124",
                    "I-131", "Sm-153", "Ho-166", "Lu-177", "Tb-161", "Re-188", "Tl-201", "Pb-212",
                    "Bi-212", "Ra-223", "Ac-225"]
# two lines match if their energies differ by less than this (keV)
E_TOL_ABS, E_TOL_REL = 0.3, 2e-3


def lines_or_none(n, kind, db):
    """rd.lines, or None when the source has no intensity for this type (readme 005)."""
    try:
        return rd.lines(n, kind, db)
    except rd.NotInDatabase:
        return None


def write(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    print(f"{path.name}: {len(rows)} rows")


def fmt(x):
    return "" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:.6g}"


def sources_table(names):
    rows = []
    for db in rd.DATABASES:
        objs = [rd.load(n, db) for n in names[db]]
        iso = sum(1 for o in objs if o["nuclide"]["name"][-1] == "m" or o["nuclide"]["name"][-2:-1] == "m")
        dates = sorted(o["source"].get("evaluation_date") or "" for o in objs)
        dates = [d[:4] for d in dates if d]
        rows.append([db, len(objs), len(objs) - iso, iso,
                     sum(1 for o in objs if o["emissions"].get("gamma")),
                     sum(1 for o in objs if o.get("spectra")),
                     dates[0] if dates else "", statistics.median_low(dates) if dates else "",
                     dates[-1] if dates else "", objs[0]["source"]["extraction_date"]])
    return rows


def overlap_table(names):
    sets = {db: set(names[db]) for db in rd.DATABASES}
    rows = []
    for k in (1, 2, 3):
        for combo in combinations(rd.DATABASES, k):
            inside = set.intersection(*(sets[d] for d in combo))
            outside = set.union(set(), *(sets[d] for d in rd.DATABASES if d not in combo))
            rows.append(["+".join(combo), len(inside), len(inside - outside)])
    return rows


def totals_table(names):
    rows = []
    for db in rd.DATABASES:
        for n in names[db]:
            o = rd.load(n, db)
            for kind in rd.EMISSIONS:
                if kind not in o["source"]["provides"]:
                    continue
                t = lines_or_none(n, kind, db)
                if t is None or len(t["energy_keV"]) == 0:
                    continue
                rows.append([n, kind, db, len(t["energy_keV"]), fmt(t["intensity"].sum()),
                             fmt((t["energy_keV"] * t["intensity"]).sum())])
    return rows


def match(ref_e, other_e, other_i):
    """For each reference energy, the intensity of the closest line of 'other' within
    the tolerance (each line used once, the closest pairs first)."""
    out = [None] * len(ref_e)
    pairs = sorted((abs(a - b), i, j) for i, a in enumerate(ref_e) for j, b in enumerate(other_e)
                   if abs(a - b) < E_TOL_ABS + E_TOL_REL * a)
    used_i, used_j = set(), set()
    for _, i, j in pairs:
        if i not in used_i and j not in used_j:
            out[i] = (other_e[j], other_i[j])
            used_i.add(i)
            used_j.add(j)
    return out, used_j


def gamma_lines(names, nuclides):
    """Lines of all the sources, merged by energy. Reference energies: ENSDF, then
    the unmatched lines of DDEP, then of ICRP 107."""
    rows = []
    for n in nuclides:
        lines = {}
        for db in rd.DATABASES:
            t = lines_or_none(n, "gamma", db) if n in names[db] else None
            if t is not None:
                lines[db] = (list(t["energy_keV"]), list(t["intensity"]))
        if len(lines) < 2:
            continue
        merged = []  # [energy, {db: (e, i)}]
        for db, (es, its) in lines.items():
            ref = [m[0] for m in merged]
            found, used = match(ref, es, its)
            for m, f in zip(merged, found):
                if f:
                    m[1][db] = f
            for j, (e, i) in enumerate(zip(es, its)):
                if j not in used:
                    merged.append([e, {db: (e, i)}])
        for e, d in sorted(merged, key=lambda m: m[0]):
            rows.append([n, fmt(e)] + [fmt(d[db][1]) if db in d else ("" if db not in lines else "0")
                                       for db in rd.DATABASES]
                        + [fmt(d[db][0] - e) if db in d else "" for db in rd.DATABASES])
    return rows


def half_life_table(names):
    every = sorted(set().union(*names.values()))
    rows = []
    for n in every:
        rows.append([n] + [fmt(rd.half_life(n, db)) if n in names[db] else "" for db in rd.DATABASES])
    return rows


def beta_table(names):
    rows = []
    for db in rd.DATABASES:
        for n in names[db]:
            o = rd.load(n, db)
            for kind in o.get("spectra", {}):
                s = rd.spectrum(n, kind, db)
                h = rd.spectrum_histogram(n, kind, db)
                mid = 0.5 * (h["edges_keV"][1:] + h["edges_keV"][:-1])
                total = h["weights"].sum()
                mean = (mid * h["weights"]).sum() / total if total else None
                nz = np.nonzero(s["dn_de"])[0]
                end = s["energy_keV"][nz[-1] + 1] if len(nz) and nz[-1] + 1 < len(s["energy_keV"]) \
                    else s["energy_keV"][-1]
                kinds = ["beta-", "beta+"] if kind == "beta" else [kind]
                lines = sum(t["intensity"].sum() for k in kinds if (t := lines_or_none(n, k, db)))
                rows.append([n, kind, db, fmt(total), fmt(mean), fmt(end), fmt(lines)])
    return rows


def pair_summary(rows, min_intensity=0.01):
    """Gamma lines above min_intensity in one of two sources: how many differ by more
    than 2, 5, 10 %, and how many are missing in one of them."""
    print(f"\nGamma lines above {min_intensity} per decay, nuclides in both sources:")
    col = {db: 2 + i for i, db in enumerate(rd.DATABASES)}
    for a, b in [("ddep", "ensdf"), ("icrp107", "ensdf"), ("icrp107", "ddep")]:
        d, missing = [], 0
        for r in rows:
            if r[col[a]] == "" or r[col[b]] == "":
                continue
            ia, ib = float(r[col[a]]), float(r[col[b]])
            if max(ia, ib) < min_intensity:
                continue
            if ia == 0 or ib == 0:
                missing += 1
            else:
                d.append(abs(ia / ib - 1))
        d = np.array(d)
        print(f"  {a}/{b}: {len(d)} lines, median |ratio - 1| {np.median(d):.2%}, "
              f"> 2 %: {(d > 0.02).sum()}, > 5 %: {(d > 0.05).sum()}, > 10 %: {(d > 0.1).sum()}; "
              f"missing in one: {missing}")


def show(names, nuclides, min_intensity=0.01):
    print(f"\nGamma lines above {min_intensity} per decay (intensity per decay; ratio to ENSDF)")
    for n in nuclides:
        dbs = [db for db in rd.DATABASES if n in names[db]]
        if not dbs:
            continue
        print(f"\n{n} ({', '.join(dbs)})")
        print(f"  {'keV':>9} " + " ".join(f"{db:>10}" for db in rd.DATABASES) + "   ddep/ensdf icrp/ensdf")
        for r in gamma_lines(names, [n]):
            vals = [float(x) if x else None for x in r[2:5]]
            if max(v or 0 for v in vals) < min_intensity:
                continue
            ref = vals[0]
            ratios = [f"{v / ref:10.3f}" if v is not None and ref else f"{'':>10}" for v in vals[1:]]
            print(f"  {float(r[1]):9.2f} " + " ".join(f"{v:10.5g}" if v is not None else f"{'-':>10}"
                                                       for v in vals) + "  " + " ".join(ratios))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", required=True, help="folder of the csv tables")
    p.add_argument("--nuclides", nargs="*", default=NUCLEAR_MEDICINE)
    args = p.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    names = {db: rd.nuclides(db) for db in rd.DATABASES}
    sh = [rd.nuclide_name(n) for n in args.nuclides]

    write(out / "sources.csv", ["database", "nuclides", "ground_states", "isomers", "with_gamma",
                                "with_beta_spectrum", "evaluation_first", "evaluation_median",
                                "evaluation_last", "extraction_date"], sources_table(names))
    write(out / "overlap.csv", ["sources", "in_all_of_them", "only_in_them"], overlap_table(names))
    write(out / "totals.csv", ["nuclide", "type", "database", "n_lines", "yield", "energy_keV_per_decay"],
          totals_table(names))
    common = sorted(n for n in set().union(*names.values())
                    if sum(n in names[db] for db in rd.DATABASES) >= 2)
    rows = gamma_lines(names, common)
    write(out / "gamma_lines.csv", ["nuclide", "energy_keV"] + [f"I_{db}" for db in rd.DATABASES]
          + [f"dE_{db}" for db in rd.DATABASES], rows)
    write(out / "half_life.csv", ["nuclide"] + [f"T_{db}_s" for db in rd.DATABASES], half_life_table(names))
    write(out / "beta_spectra.csv", ["nuclide", "type", "database", "integral", "mean_keV", "endpoint_keV",
                                     "sum_of_lines"], beta_table(names))
    pair_summary(rows)
    show(names, sh)


if __name__ == "__main__":
    main()
