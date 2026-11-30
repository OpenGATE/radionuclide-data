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

- Intensities are per 100 decays of the decay mode (column `decay_%` gives
  the branching of the mode).
- The `g` query also returns the X-rays: they have no start level
  (`start_level_energy` empty). The `x` query gives them too.
