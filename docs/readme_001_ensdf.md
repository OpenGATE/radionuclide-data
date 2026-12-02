# readme 001: ENSDF

## Source

ENSDF (Evaluated Nuclear Structure Data File), through the API of the IAEA
LiveChart of Nuclides: `https://nds.iaea.org/relnsd/v1/data`.
Documentation of the API: https://www-nds.iaea.org/relnsd/vcharthtml/api_v0_guide.html

## Download

`python -I scripts/ensdf_download.py [--workers 4] [--nuclides 177lu 99tc]`

- Nuclides: the ENSDF ground states with a half-life of 60 s or more, plus
  the nuclides of ICRP 107 (to get the isomers of stable or short-lived
  ground states, e.g. In113m).
- One call per nuclide and radiation type: `fields=decay_rads` with
  `rad_types` a, bp, bm, g, e, x (lines), and `fields=bin_beta` with bm, bp
  (beta spectra in 0.5 keV bins, dN/dE with uncertainties, also the
  (anti)neutrino).
- A call on a nuclide returns every parent level: `99tc` gives Tc99 and
  Tc99m (`p_energy` = 142.68 keV). Filter on `p_energy`.
- The API refuses the default python User-Agent. It answers `0` when
  there is no data.
- The answers are cached in `raw/ensdf/cache/` (not in git), then merged in
  one file per query, `raw/ensdf/<field>_<type>.csv.gz`, with
  `download_info.json` (date, nuclides, number of rows, errors) and
  `ground_states.csv.gz`.

## Content of the lines

- Intensities are per 100 decays of the parent (all modes together):
  Bi-212 (64 % beta-), 727 keV: 6.67, as in DDEP (6.65 per 100 decays).
  The column `decay_%` gives the branching of the mode of each line.
- The `g` query also returns the X-rays: they have no start level
  (`start_level_energy` empty). The `x` query gives them too.

## Conversion

`python scripts/ensdf_to_json.py [--nuclides Lu-177 Tc-99m]` writes
`data/ensdf/<name>.json` (format: readme 004), one file per parent state
(ground state or isomer), from the raw files only (no network).

- Lines: `gamma` (rows of the `g` query with a start level), `X`, `ce`
  and `auger` (from `e`, column `type` CE / AU), `alpha`, `beta-`,
  `beta+` (rows without mean energy, i.e. pure EC branches, are skipped).
- The `bm` csv has two columns called `unc_me`: the first is the
  uncertainty of the mean energy, the second of the max energy.
- Levels above a level of unknown energy are kept as text (`X+102.89`).
- The X-ray and Auger intensities are computed by IAEA and come with many
  digits (0.030365354846606): kept as given.
- The IAEA tables give some lines twice: the components and their sum.
  X-rays: `KB` = `KpB1` + `KpB2`; Auger: `K` = `KLL` + `KLX` + `KXY`; ce:
  `N+` (N, O and higher shells) next to `N`, `O`... at the same energy as
  `N`. The sums are dropped when the components are there, so that the
  intensities of a table can be added (Lu177: the Kβ X-rays were counted
  twice, 0.0115 per decay). A sum that differs from its components by more
  than 15 % is kept, with a warning (none in the current download).
- Beta spectra: values at points (keV, 1/keV per decay of the parent);
  `normalisation` = integral (trapezoid). It matches the sum of the beta
  intensities of the lines within 1 % for most beta- spectra, less well
  for beta+ (see the report).
- Decay modes from the rows, plus the modes of the ground states
  (`ground_states.csv.gz`) without radiation rows. The free neutron is
  skipped.

`python scripts/validate.py ensdf` checks the files against the schema,
the row lengths, the spectra normalisation, and a few reference values.
