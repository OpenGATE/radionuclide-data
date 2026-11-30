# readme 003: ICRP 107

## Source

ICRP Publication 107 (2008), Nuclear Decay Data for Dosimetric
Calculations, Ann. ICRP 38(3). Data files `ICRP-07.*` by A. Endo and
K.F. Eckerman (build of 16 June 2008): 1252 radionuclides of 97 elements.
Supplemental material:
https://journals.sagepub.com/doi/suppl/10.1177/ANIB_38_3/suppl_file/P107JAICRP_38_3_Nuclear_Decay_Data_suppl_data.zip

The files:

| file | content |
| --- | --- |
| `ICRP-07.NDX` | index: nuclide, half-life, decay modes, daughters and branching, pointers into the other files |
| `ICRP-07.RAD` | radiations of each nuclide: type code, yield, energy (MeV) |
| `ICRP-07.BET` | beta spectra |
| `ICRP-07.ACK` | Auger and Coster-Kronig electrons (detailed) |
| `ICRP-07.NSF` | spontaneous fission neutrons |

## License

`LICENSE.TXT` (Endo and Eckerman): use, copy and distribute for
educational, research and not-for-profit purposes, without fee, provided
that `LICENSE.TXT` goes with every copy. It is kept in `raw/icrp107/`.

## Import

The publisher refuses scripted downloads (HTTP 403). Download the zip
with a browser, then:

`python scripts/icrp107_download.py --source <zip or unpacked folder>`

- Copies the five data files and `LICENSE.TXT` into `raw/icrp107/`; RAD,
  BET and ACK are gzipped (gzip mtime=0, reproducible bytes).
- `raw/icrp107/download_info.json`: origin, date, header of the NDX, and
  the sha256 of each original file (to check that another copy is the
  same).
- The current files come from a copy of the ICRP 107 CD (DECDATA), dated
  August 2008.

## Conversion

`python scripts/icrp107_to_json.py [--nuclides Lu-177 Ir-192n]` writes
`data/icrp107/<name>.json` (format: readme 004). Run the ENSDF
conversion first (names and levels of the isomers).

- `ICRP-07.NDX`, fixed-width columns: name (7), half-life (8), unit (2),
  modes (8), pointers, then up to four daughters (name, pointer,
  branching). Spontaneous fission is a daughter called `SF`. The mode of
  each daughter comes from the change of Z and A.
- `ICRP-07.RAD`: per nuclide a header `name half-life n`, then n rows
  `code yield energy(MeV) label`. Codes: 1 gamma (G; PG and DG: prompt
  and delayed fission gammas), 2 X, 3 annihilation (AQ), 4 beta+, 5 beta-
  (B-; DB: delayed fission betas), 6 conversion electrons (IE), 7 Auger
  (AE), 8 alpha, 9 alpha recoil (AR), 10 fission fragments, 11 neutrons.
  The label is kept in the column `type`. Beta rows give the mean energy.
- `ICRP-07.BET`: per nuclide `name n`, then n points `E (MeV) dN/dE
  (1/MeV per decay)`, fixed width (above 10 MeV the energy fills the
  space: `10.000001.711E-03`). One spectrum per nuclide: for a nuclide
  with both beta- and beta+ it is their sum (Cu-64: 0.565 = 0.390 +
  0.174), stored as `beta`.
- No uncertainties (null). MeV -> keV and 1/MeV -> 1/keV by shifting the
  decimal point.
- Half-life units ms, us, s, m, h, d, y, with 1 y = 365.2422 d as in
  ENSDF (the ICRP 107 documents do not say; Geant4 uses 365 d).
- Isomers: ICRP writes m, n (`Ir-192n`). An isomer takes the name and
  level of the ENSDF isomer of the same nuclide with the closest
  half-life (factor 1.3 at most): `Ir-192n` -> `Ir-192m2` (168.14 keV),
  `Bi-212n` -> `Bi-212m2`. Without a match (7 isomers, e.g. `Y-84m`,
  which is the ground state in ENSDF, or `Ag-109m`, absent from the IAEA
  API) the name is m, m2, m3 for m, n, p and the level is null.
- The branching fractions of a few nuclides sum to less than 1 in ICRP
  107 (At-219 0.97, U-228 0.975, Es-250 0.985): kept as given.
