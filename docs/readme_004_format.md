# readme 004: format of the database

## Files

`data/<source>/<name>.json`, one file per source and radionuclide state,
e.g. `data/ensdf/Lu-177.json`, `data/ddep/Tc-99m.json`. The JSON schema
is `schema/nuclide.schema.json` (version 1).

## Conventions

- Energies in keV (ICRP 107 gives MeV: converted).
- Intensities (yields) per decay of the parent, as a fraction: 0.06223,
  not 6.223 %. ENSDF and DDEP give % per 100 decays of the parent: the
  decimal point is shifted on the text value (no division, no float
  noise: 10.425 % gives 0.10425).
- Half-lives in s.
- Unknown values (e.g. the uncertainties of ICRP 107) are `null`.
- Names: `<Element>-<A>` for the ground state, `m`, `m2`, ... for the
  isomers by increasing energy (`Tc-99m`, `Ir-192m2`). ICRP 107 writes the
  second isomer `n` (`Ir-192n`): stored as `m2`, the original name in
  `nuclide.name_in_source`. `nuclide.level_keV` gives the level, to match
  the states between sources; it is null when unknown (ENSDF levels
  above a level of unknown energy, `0+X`; ICRP 107 isomers without an
  ENSDF match).

## Content

- `nuclide`: name, Z, A, level, half-life.
- `source`: database (`icrp107`, `ensdf`, `ddep`), evaluation (authors or
  laboratory) and its date, url, raw file, extraction date, and
  `provides`: the emission types this source gives at all. A type in
  `provides` but absent from `emissions` means none for this nuclide; a
  type not in `provides` means the source does not say (e.g. DDEP text
  tables have no electrons).
- `decay_modes`: mode, fraction, daughter.
- `emissions`: one table per type: `gamma`, `X`, `annihilation`,
  `beta-`, `beta+`, `ce` (conversion electrons), `auger`, `alpha`,
  `alpha_recoil`, `fission_fragment`, `neutron`.
- `spectra`: `beta-`, `beta+`, and `beta` (beta- and beta+ together:
  ICRP 107 for the nuclides with both, e.g. Cu-64).

### Tables

A table has `columns` and `data` (one row per line). The first four
columns are always `energy_keV`, `energy_unc_keV`, `intensity`,
`intensity_unc`. Some types add columns:

| type | extra columns |
| --- | --- |
| gamma | `level_start_keV`, `level_end_keV`, `multipolarity`, `conversion_coeff`, `conversion_coeff_unc` (total) |
| X, ce, auger | `shell` (e.g. `K`, `L`, `KL1L2`) |
| beta-, beta+ | `max_energy_keV`, `level_end_keV`, `log_ft`, `log_ft_unc` (energy_keV is the mean energy) |
| alpha | `level_end_keV` |

The extra columns depend on the source (a source that does not give
them omits them). The files are written with one row per line, so that a
new evaluation gives a readable diff:

```json
"gamma": {
  "columns": ["energy_keV", "energy_unc_keV", "intensity", "intensity_unc", "level_start_keV", "level_end_keV", "multipolarity"],
  "data": [
    [112.9498, 0.0004, 0.0623, 0.0004, 112.9498, 0, "M1+E2"],
    [208.3662, 0.0004, 0.1041, 0.0004, 321.3162, 112.9498, "E1+M2"]
  ]
}
```

### Spectra

`binning` is `points` for both ENSDF and ICRP 107: `dn_de[i]` is the
density at `energy_keV[i]`, on a non-uniform grid (ENSDF: steps of 0.5
to 2 keV, first point 0, last point the endpoint; ICRP 107: about 100
points). `edges` (histogram, `dn_de[i]` over `[energy_keV[i],
energy_keV[i+1]]`) is kept for other sources.

`dn_de` is in 1/keV per decay of the parent (ICRP 107 gives 1/MeV:
converted). `normalisation` is its integral (trapezoid), the number of
betas per decay: Bi-212 (64 % beta-) gives 0.641 in both sources.
