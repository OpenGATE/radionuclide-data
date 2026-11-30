# readme 005: python API

The package `radionuclide_data` reads the files `data/<source>/<name>.json`
(readme 004). It needs numpy. It is not a pip package yet: add the repo
folder to `PYTHONPATH`.

```python
import radionuclide_data as rd

g = rd.lines("Lu177", "gamma", "ddep")
g["energy_keV"], g["intensity"]       # numpy arrays, intensity per decay
s = rd.spectrum_histogram("Lu177", "beta-", "ensdf")
s["edges_keV"], s["weights"]          # n+1 edges, n weights (betas per decay)
```

## Functions

| function | returns |
| --- | --- |
| `lines(name, type, database, columns=False)` | discrete emissions: `energy_keV`, `intensity`; with `columns=True`, every column of the table (uncertainties, levels, multipolarity...) |
| `spectrum(name, type, database)` | beta spectrum as stored: `energy_keV`, `dn_de` (1/keV per decay), `binning`, `normalisation` |
| `spectrum_histogram(name, type, database)` | the same as a histogram: `edges_keV`, `weights` (betas per decay in each bin, trapezoid between two points) |
| `half_life(name, database)` | half-life in s |
| `info(name, database)` | nuclide (Z, A, level, half-life), source, decay modes |
| `load(name, database)` | the whole JSON content (cached: do not modify it) |
| `nuclides(database)` | the names of the nuclides of a database |
| `nuclide_name(name)` | the canonical name: `Lu177`, `lu-177`, `177Lu` give `Lu-177`; `Tc99m` gives `Tc-99m` |

Every result also gives `database` (the one used) and `name` (canonical).
Units are those of the files: keV, per decay of the parent, s.

## Types

- Lines: `gamma`, `X`, `annihilation`, `beta-`, `beta+` (mean energies),
  `ce`, `auger`, `alpha`, `alpha_recoil`, `fission_fragment`, `neutron`.
  Also accepted: `e-`, `e+`, `IE` (= `ce`), `alpha recoil`, `fission`.
- Spectra: `beta-`, `beta+`, `beta`. ICRP 107 gives one spectrum per
  nuclide: for a nuclide with both beta- and beta+ (Cu-64) it is `beta`,
  and asking for `beta-` raises an error that says so.

## Missing data

- `database` is a name or a list, tried in order: `["ddep", "ensdf"]`
  gives the DDEP lines when DDEP has the nuclide and the type, else ENSDF.
- Nothing found always raises `NotInDatabase` (a `KeyError`), never
  empty arrays. Its message gives the reason for each database tried:
  - the nuclide is not in the database;
  - the database does not give this type at all (not in `provides`,
    readme 004: e.g. electrons in DDEP);
  - the nuclide has no line (or no spectrum) of this type;
  - the lines have no intensity: ENSDF evaluations without absolute
    normalisation (179 nuclides, e.g. Ba-129m, Tb-154, In-108).
- With a list of databases, each of these reasons moves on to the next
  one: `spectrum("Cu64", "beta-", ["icrp107", "ensdf"])` gives ENSDF,
  since ICRP 107 has only the summed `beta` spectrum for Cu-64.
- Lines with an unknown energy or intensity are left out of the arrays
  (they are kept with `columns=True`).

## Tests

`python -m pytest tests` (from the repo folder).
