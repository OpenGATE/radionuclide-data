# readme 002: DDEP

## Source

DDEP (Decay Data Evaluation Project), published by LNHB (CEA/LNE) as the
"Table de Radionucléides". Laraweb (https://www.lnhb.fr/Laraweb/) gives
each table as text: `https://www.lnhb.fr/nuclides/<Lu-177>.lara.txt`
(also as pdf: `<Lu-177>_tables.pdf`).

The text file holds: nuclide, Z, daughters with branching, Q, half-life,
the reference of the evaluation (laboratory and year, e.g.
`CEA/LNE-LNHB - 2025`), then the emissions sorted by energy: energy and
uncertainty (keV), intensity and uncertainty (%), type (`g`, `XKa1`,
`XL`, ...), origin, start and end levels.

The reference names the laboratory that made the evaluation: LNHB, KRI,
NIST, LBNL, CNDC... (all DDEP members).

## Download

`python -I scripts/ddep_download.py [--workers 4] [--nuclides Lu-177 Tc-99m]`

- There is no plain list of the nuclides. The script tries names: the
  ENSDF ground states with T1/2 >= 60 s (`raw/ensdf/ground_states.csv.gz`,
  so run `ensdf_download.py` first) and the ICRP 107 nuclides (isomers).
  A missing nuclide gives a 404.
- Files are kept as received in `raw/ddep/<name>.lara.txt` (plain text,
  small, in git). `raw/ddep/download_info.json`: date, number found,
  reference and half-life of each nuclide.
- `raw/ddep/cache/missing.json` (not in git): the names already tried
  without success; `--recheck` tries them again.
