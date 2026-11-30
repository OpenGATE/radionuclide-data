#!/usr/bin/env python3
"""
Download the DDEP decay tables from LNHB (Laraweb), as text (readme 002).

One file per nuclide: https://www.lnhb.fr/nuclides/<Lu-177>.lara.txt
There is no plain list of the nuclides, so candidate names are tried:
- the ENSDF ground states with T1/2 >= 60 s (raw/ensdf/ground_states.csv.gz, written
  by ensdf_download.py);
- the nuclides of ICRP 107 (for the isomers, e.g. Tc-99m), if icrp107_database is
  installed.
A missing nuclide gives a 404.

Files are kept as received in raw/ddep/<name>.lara.txt (small, plain text, in git).
The answers are cached in raw/ddep/cache/ (not in git): found.json and missing.json,
so a second run only tries the new names (--recheck to try all again).
At the end: raw/ddep/download_info.json (date, nuclides, reference of each one).

Usage: python -I scripts/ddep_download.py [--workers 4] [--nuclides Lu-177 Tc-99m]
"""
import argparse
import csv
import datetime
import gzip
import io
import json
import re
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

URL = "https://www.lnhb.fr/nuclides/{}.lara.txt"
HEADERS = {"User-Agent": "Mozilla/5.0"}
ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "raw" / "ddep"
CACHE = OUT / "cache"
ENSDF_GS = ROOT / "raw" / "ensdf" / "ground_states.csv.gz"


def candidates():
    names = set()
    if ENSDF_GS.exists():
        gs = csv.DictReader(io.StringIO(gzip.decompress(ENSDF_GS.read_bytes()).decode()))
        for r in gs:
            try:
                if float(r["half_life_sec"]) >= 60:
                    names.add(f"{r['symbol'].capitalize()}-{int(r['z']) + int(r['n'])}")
            except ValueError:
                pass
    else:
        print("no ENSDF ground states: run scripts/ensdf_download.py first, or give --nuclides")
    try:
        import icrp107_database

        folder = Path(icrp107_database.__file__).parent / "icrp107"
        names.update(f.stem for f in folder.glob("*.json"))  # e.g. Tc-99m
    except ImportError:
        print("icrp107_database not installed: the isomers are missed")
    return sorted(names, key=lambda s: (int(re.search(r"\d+", s).group()), s))


def fetch(name, retries=4):
    """Return the text, or None if the nuclide is not in Laraweb (404)."""
    req = urllib.request.Request(URL.format(name), headers=HEADERS)
    for i in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if i == retries - 1:
                raise
        except Exception:
            if i == retries - 1:
                raise
        time.sleep(2 * (i + 1))


def header_fields(text):
    """First lines 'key ; value ; ...' -> dict (until the emission table)."""
    d = {}
    for line in text.splitlines():
        if line.startswith("Emissions") or line.startswith("---"):
            break
        f = [x.strip() for x in line.split(";")]
        if len(f) >= 2:
            d[f[0]] = f[1] if len(f) == 2 or not f[2] else f[1:]
    return d


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--nuclides", nargs="*", help="e.g. Lu-177 Tc-99m (default: all)")
    p.add_argument("--recheck", action="store_true", help="try the missing ones again")
    args = p.parse_args()

    CACHE.mkdir(parents=True, exist_ok=True)
    missing_f = CACHE / "missing.json"
    missing = set() if args.recheck or not missing_f.exists() else set(json.loads(missing_f.read_text()))
    names = args.nuclides or candidates()
    todo = [n for n in names if n not in missing]
    print(f"{len(names)} candidates, {len(todo)} to try")

    errors, done, t0 = {}, 0, time.time()
    with ThreadPoolExecutor(args.workers) as ex:
        futures = {ex.submit(fetch, n): n for n in todo}
        for fu in as_completed(futures):
            n = futures[fu]
            try:
                data = fu.result()
            except Exception as e:
                errors[n] = str(e)
                continue
            if data is None:
                missing.add(n)
            else:
                (OUT / f"{n}.lara.txt").write_bytes(data)
                missing.discard(n)
            done += 1
            if done % 200 == 0:
                print(f"{done}/{len(todo)}  {time.time() - t0:.0f} s", flush=True)
    missing_f.write_text(json.dumps(sorted(missing), indent=0) + "\n")

    # summary of all the files present
    found = {}
    for f in sorted(OUT.glob("*.lara.txt")):
        h = header_fields(f.read_bytes().decode("utf-8", errors="replace"))
        found[f.name.removesuffix(".lara.txt")] = {
            "reference": h.get("Reference", ""),
            "half_life_s": h.get("Half-life (s)", ""),
        }
    info = {
        "source": "DDEP, LNHB Laraweb (Table de Radionucleides)",
        "url": URL,
        "download_date": datetime.date.today().isoformat(),
        "n_candidates": len(names),
        "n_found": len(found),
        "nuclides": found,
        "errors": errors,
    }
    (OUT / "download_info.json").write_text(json.dumps(info, indent=1) + "\n")
    print(f"found {len(found)}, missing {len(missing)}, errors {len(errors)}")


if __name__ == "__main__":
    main()
