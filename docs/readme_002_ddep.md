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

## Content of the text tables

Only photons and alphas: types `g` (gamma), `g511` (annihilation),
`X...` (X-rays: `XKa1`, `XK'b1`, `XL`, ..., and totals `XKTot`,
`XLTot`, ...), `a` and `a*` (long-range alphas, from an excited level of
the daughter, e.g. Po-212 after Bi-212). No beta, no electron: the pdf
tables have them, the text export does not.

About 110 files hold the whole decay chain (Ac-225, Ac-228...): one
section per nuclide and a column `Parent`.

The alpha branching in the line `Daughter(s)` and `Qalpha` are truncated
in the text export: Ac-225 `(alpha) ; Fr-221 ; 1`, Bi-212 `(alpha) ;
Tl-208 ; 3` (35.93 %), `Qalpha ; 5`. The alpha lines are not affected.

## Conversion

`python scripts/ddep_to_json.py [--nuclides Lu-177 Tc-99m]` writes
`data/ddep/<name>.json` (format: readme 004).

- Only the rows whose parent is the nuclide (chain files).
- `g` -> `gamma`, `g511` -> `annihilation`, `X...` -> `X`, `a` and `a*`
  -> `alpha`; the DDEP type is kept in the column `type`, and the
  `origin` (e.g. `Hf-177`, `Hf`).
- X-ray totals: skipped when the lines of the same shell are there
  (counted twice otherwise, e.g. Cs-131 `XKTot`); else kept at the middle
  of their range, the range in `energy_range_keV` (Cs-131 `XLTot`).
- Levels are indices (`level_start_index`, `level_end_index`), not
  energies.
- Decay modes: when the fractions do not sum to 1 (truncated alpha), the
  alpha fraction is 1 - the other modes (38 files): Bi-212 0.3593,
  At-211 0.4178.
- Isomer level energy: from `data/ensdf/<name>.json` (run the ENSDF
  conversion first), else the `QIT` of DDEP.
