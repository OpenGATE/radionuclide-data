#!/usr/bin/env python3
"""
Download the ENSDF decay radiations from the IAEA LiveChart API (readme 001).

For each nuclide, one call per radiation type (the API takes one type per call):
  decay_rads: a, bp, bm, g, e, x      (lines; g also holds the X-rays, see readme 001)
  bin_beta:   bm, bp                  (binned beta spectra, 0.5 keV)
A call on a nuclide returns every parent level (ground state and isomers, e.g.
"99tc" gives Tc99 and Tc99m).

Nuclides: the ENSDF ground states with a half-life above --min-half-life, plus the
nuclides of ICRP 107 (for the isomers whose ground state is stable or short-lived,
e.g. In113m), if icrp107_database is installed.

The answers are cached in raw/ensdf/cache/<nuclide>/<field>_<type>.csv (not in git),
so the script can be stopped and run again. At the end, the cache is merged into one
gzipped csv per field and type in raw/ensdf/, with download_info.json.

Usage: python scripts/ensdf_download.py [--workers 4] [--nuclides 177lu 99tc]
"""
import argparse
import csv
import datetime
import gzip
import io
import json
import re
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

API = "https://nds.iaea.org/relnsd/v1/data"
HEADERS = {"User-Agent": "Mozilla/5.0"}  # the API refuses the default urllib agent
QUERIES = [("decay_rads", t) for t in ["a", "bp", "bm", "g", "e", "x"]] + [
    ("bin_beta", t) for t in ["bm", "bp"]
]
ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "raw" / "ensdf"
CACHE = OUT / "cache"


def fetch(url, retries=4):
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read().decode("utf-8")
        except Exception as e:
            if i == retries - 1:
                raise
            time.sleep(2 * (i + 1))


def is_csv(text):
    # an error is a short code (e.g. "5"), a valid answer starts with a header
    return "," in text.split("\n", 1)[0]


def ground_states():
    text = fetch(f"{API}?fields=ground_states&nuclides=all")
    (OUT / "ground_states.csv.gz").write_bytes(gzip.compress(text.encode()))
    return list(csv.DictReader(io.StringIO(text)))


def nuclide_list(gs, min_half_life):
    names = set()
    for r in gs:
        try:
            hl = float(r["half_life_sec"])
        except ValueError:
            continue  # STABLE or unknown
        if hl >= min_half_life:
            names.add(f"{int(r['z']) + int(r['n'])}{r['symbol'].lower()}")
    try:
        import icrp107_database

        folder = Path(icrp107_database.__file__).parent / "icrp107"
        for f in folder.glob("*.json"):
            m = re.match(r"([A-Za-z]+)-(\d+)", f.stem)
            names.add(f"{m.group(2)}{m.group(1).lower()}")
    except ImportError:
        print("icrp107_database not installed: isomers of stable nuclides are missed")
    return sorted(names, key=lambda s: (int(re.match(r"\d+", s).group()), s))


def download_one(nuc, field, rtype):
    path = CACHE / nuc / f"{field}_{rtype}.csv"
    if path.exists():
        return "cached"
    url = f"{API}?fields={field}&nuclides={nuc}&rad_types={rtype}"
    text = fetch(url)
    if text.strip() == "0":  # the API answers "0" when there is no data
        text = ""
    elif not is_csv(text):
        return f"error {text.strip()[:20]}"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return "ok"


def merge(nuclides):
    """One gzipped csv per query, header once, rows of all nuclides."""
    counts = {}
    for field, rtype in QUERIES:
        header, rows = None, []
        for nuc in nuclides:
            p = CACHE / nuc / f"{field}_{rtype}.csv"
            if not p.exists():
                continue
            lines = [l for l in p.read_text().splitlines() if l.strip()]
            if len(lines) < 2:
                continue
            header = header or lines[0]
            if lines[0] != header:
                raise ValueError(f"header differs in {p}")
            rows.extend(lines[1:])
        text = (header or "") + "\n" + "\n".join(rows) + "\n"
        name = f"{field}_{rtype}.csv.gz"
        # mtime=0: the same content gives the same file (clean git diff)
        buf = io.BytesIO()
        with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0) as g:
            g.write(text.encode())
        (OUT / name).write_bytes(buf.getvalue())
        counts[name] = len(rows)
    return counts


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--min-half-life", type=float, default=60, help="seconds")
    p.add_argument("--nuclides", nargs="*", help="e.g. 177lu 99tc (default: all)")
    p.add_argument("--no-merge", action="store_true")
    args = p.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    gs = ground_states()
    nuclides = args.nuclides or nuclide_list(gs, args.min_half_life)
    jobs = [(n, f, t) for n in nuclides for f, t in QUERIES]
    print(f"{len(nuclides)} nuclides, {len(jobs)} queries")

    errors, t0, done = {}, time.time(), 0
    with ThreadPoolExecutor(args.workers) as ex:
        futures = {ex.submit(download_one, *j): j for j in jobs}
        for fu in as_completed(futures):
            j = futures[fu]
            try:
                status = fu.result()
            except Exception as e:
                status = f"error {e}"
            if status.startswith("error"):
                errors["/".join(j)] = status
            done += 1
            if done % 200 == 0:
                print(f"{done}/{len(jobs)}  {time.time() - t0:.0f} s  errors {len(errors)}", flush=True)

    if args.no_merge:
        return
    counts = merge(nuclides)
    info = {
        "source": "ENSDF, IAEA LiveChart of Nuclides API",
        "url": API,
        "download_date": datetime.date.today().isoformat(),
        "min_half_life_s": args.min_half_life,
        "n_nuclides": len(nuclides),
        "nuclides": nuclides,
        "rows": counts,
        "errors": errors,
    }
    (OUT / "download_info.json").write_text(json.dumps(info, indent=1) + "\n")
    print(json.dumps(counts, indent=1), f"\nerrors: {len(errors)}")


if __name__ == "__main__":
    main()
