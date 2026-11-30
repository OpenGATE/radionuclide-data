#!/usr/bin/env python3
"""
Check the database files (readme 004):
- every data/<source>/*.json against schema/nuclide.schema.json (needs jsonschema);
- every table row has as many values as columns;
- beta spectra: the normalisation (integral) is close to the sum of the beta
  intensities of the lines (tolerance --tol, relative);
- a few reference values (Lu-177, Tc-99m, Bi-212).

Usage: python scripts/validate.py [ensdf ddep icrp107]
"""
import argparse
import json
import sys
from pathlib import Path

import jsonschema

ROOT = Path(__file__).resolve().parent.parent
SCHEMA = json.loads((ROOT / "schema" / "nuclide.schema.json").read_text())

# (source, nuclide, type, energy keV, expected intensity per decay, relative tolerance)
REFERENCE = [
    ("ensdf", "Lu-177", "gamma", 112.95, 0.0623, 0.01),
    ("ensdf", "Lu-177", "gamma", 208.37, 0.1041, 0.01),
    ("ensdf", "Tc-99m", "gamma", 140.51, 0.89, 0.01),
    ("ensdf", "Bi-212", "gamma", 727.33, 0.0667, 0.01),
    ("ddep", "Lu-177", "gamma", 112.95, 0.06223, 0.01),
    ("ddep", "Tc-99m", "gamma", 140.51, 0.885, 0.01),
    ("icrp107", "Lu-177", "gamma", 112.95, 0.064, 0.01),
    ("icrp107", "Bi-212", "gamma", 727.33, 0.0658, 0.01),
]


def line(obj, kind, energy):
    t = obj["emissions"].get(kind)
    if not t:
        return None
    best = min(t["data"], key=lambda r: abs(r[0] - energy))
    return best if abs(best[0] - energy) < 0.1 else None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("sources", nargs="*", default=["ensdf", "ddep", "icrp107"])
    p.add_argument("--tol", type=float, default=0.05)
    args = p.parse_args()

    validator = jsonschema.Draft202012Validator(SCHEMA)
    errors, notes = [], []
    for src in args.sources:
        files = sorted((ROOT / "data" / src).glob("*.json"))
        if not files:
            print(f"{src}: no file")
            continue
        for f in files:
            obj = json.loads(f.read_text())
            for e in validator.iter_errors(obj):
                errors.append(f"{f.name}: {e.json_path}: {e.message[:120]}")
            for kind, t in obj["emissions"].items():
                for r in t["data"]:
                    if len(r) != len(t["columns"]):
                        errors.append(f"{f.name}: {kind}: row length {len(r)}")
                        break
            for kind, s in obj.get("spectra", {}).items():
                lines = obj["emissions"].get(kind, {"data": []})["data"]
                total = sum(r[2] or 0 for r in lines)
                norm = s.get("normalisation")
                if norm and total and abs(norm - total) > args.tol * total:
                    notes.append(f"{src}/{f.stem} {kind}: spectrum {norm:.4g}, lines {total:.4g}")
        print(f"{src}: {len(files)} files")

    for src, nuc, kind, e, expected, tol in REFERENCE:
        f = ROOT / "data" / src / f"{nuc}.json"
        if not f.exists():
            continue
        r = line(json.loads(f.read_text()), kind, e)
        if r is None or abs(r[2] - expected) > tol * expected:
            errors.append(f"reference {src} {nuc} {e} keV: {r and r[2]} instead of {expected}")
        else:
            print(f"reference {src} {nuc} {kind} {e} keV: {r[2]} ok")

    print(f"\n{len(notes)} spectra with normalisation != sum of the lines (> {args.tol:.0%}):")
    for n in notes[:30]:
        print("  " + n)
    print(f"\n{len(errors)} errors")
    for e in errors[:50]:
        print("  " + e)
    sys.exit(1 if errors else 0)


if __name__ == "__main__":
    main()
