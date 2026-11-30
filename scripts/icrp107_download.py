#!/usr/bin/env python3
"""
Get the ICRP 107 data files (ICRP-07.*, Endo and Eckerman 2008) into raw/icrp107/ (readme 003).

The publisher (journals.sagepub.com) refuses scripted downloads (403), so the zip of
the supplemental material is downloaded with a browser:
  https://journals.sagepub.com/doi/suppl/10.1177/ANIB_38_3/suppl_file/P107JAICRP_38_3_Nuclear_Decay_Data_suppl_data.zip
and given to this script, either as the zip or as an unpacked folder (the ICRP 107 CD
holds the same files):
  python scripts/icrp107_download.py --source <zip or folder>

Kept in raw/icrp107/:
  ICRP-07.NDX  index: nuclides, half-lives, decay modes, daughters, pointers (plain)
  ICRP-07.RAD  radiations of each nuclide (gzipped)
  ICRP-07.BET  beta spectra (gzipped)
  ICRP-07.ACK  Auger and Coster-Kronig electrons (gzipped)
  ICRP-07.NSF  spontaneous fission neutrons (plain)
  LICENSE.TXT  must go with every copy (see the file)
and download_info.json: origin, date, sha256 of each original file.
"""
import argparse
import datetime
import gzip
import hashlib
import io
import json
import zipfile
from pathlib import Path

URL = (
    "https://journals.sagepub.com/doi/suppl/10.1177/ANIB_38_3/suppl_file/"
    "P107JAICRP_38_3_Nuclear_Decay_Data_suppl_data.zip"
)
ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "raw" / "icrp107"
FILES = {  # name: gzip it?
    "ICRP-07.NDX": False,
    "ICRP-07.RAD": True,
    "ICRP-07.BET": True,
    "ICRP-07.ACK": True,
    "ICRP-07.NSF": False,
    "LICENSE.TXT": False,
}


def read_source(src):
    """Return {name: bytes} for the FILES found in a zip or a folder (any depth)."""
    src = Path(src)
    found = {}
    if src.is_dir():
        for name in FILES:
            hits = [p for p in src.rglob(name) if "ARCHIVE" not in p.parts]
            if hits:
                found[name] = hits[0].read_bytes()
    else:
        with zipfile.ZipFile(src) as z:
            for info in z.infolist():
                name = Path(info.filename).name
                if name in FILES and name not in found:
                    found[name] = z.read(info)
    return found


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--source", required=True, help="zip of ICRP 107 or folder")
    args = p.parse_args()

    found = read_source(args.source)
    missing = [n for n in FILES if n not in found]
    if missing:
        raise SystemExit(f"not found in {args.source}: {missing}")

    OUT.mkdir(parents=True, exist_ok=True)
    sha = {}
    for name, data in found.items():
        sha[name] = hashlib.sha256(data).hexdigest()
        if FILES[name]:
            buf = io.BytesIO()
            with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0) as g:
                g.write(data)
            (OUT / f"{name}.gz").write_bytes(buf.getvalue())
        else:
            (OUT / name).write_bytes(data)

    # first line of the NDX: number of records, copyright, build date
    ndx_head = found["ICRP-07.NDX"].split(b"\n", 1)[0].decode("latin-1")
    info = {
        "source": "ICRP Publication 107 (2008), Nuclear Decay Data for Dosimetric "
        "Calculations, data files ICRP-07 by A. Endo and K.F. Eckerman",
        "url": URL,
        "origin": Path(args.source).name,
        "import_date": datetime.date.today().isoformat(),
        "ndx_header": " ".join(ndx_head.split()[:8]) + " ... "
        + ndx_head[ndx_head.find("Build on") :].strip(),
        "sha256_original_files": sha,
        "license": "LICENSE.TXT: use, copy and distribute for educational, research "
        "and not-for-profit purposes; LICENSE.TXT must go with every copy",
    }
    (OUT / "download_info.json").write_text(json.dumps(info, indent=1) + "\n")
    print(json.dumps(info, indent=1))


if __name__ == "__main__":
    main()
