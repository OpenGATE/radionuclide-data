# radionuclide-data

Decay data of radionuclides (gamma and X-ray lines, electrons, beta spectra) from
several evaluations, with their provenance, for Monte Carlo simulations
(opengate). It will replace `icrp107-database`.

How the three sources compare (gamma lines, beta spectra, half-lives), and
which one to use: the opengate deep dive
[Radionuclide decay data: ICRP 107, ENSDF and DDEP compared](https://opengate-python.readthedocs.io/en/master/deep_dives/dd_002_radionuclide_data.html).

Sources:

| source | what | readme |
| --- | --- | --- |
| ICRP 107 (2008) | 1252 nuclides, all emissions | [readme 003](docs/readme_003_icrp107.md) |
| ENSDF (IAEA LiveChart API) | lines and binned beta spectra | [readme 001](docs/readme_001_ensdf.md) |
| DDEP (LNHB, Laraweb) | lines | [readme 002](docs/readme_002_ddep.md) |

For each source: the raw downloads (`raw/<source>/`, gzipped), the scripts that
download and convert them (`scripts/`), and the database (`data/<source>/`).

Python (`pip install radionuclide-data`, or `pip install -e .` in this folder):

```python
import radionuclide_data as rd
g = rd.lines("Lu177", "gamma", ["ddep", "ensdf"])  # DDEP, else ENSDF
```

See [readme 005](docs/readme_005_api.md).

Documentation: [docs/readme_000_overview.md](docs/readme_000_overview.md).

## License

The code is under the LGPL-3.0 (`LICENSE.md`), like opengate. The data keep
the terms of their source: ENSDF and DDEP are public; ICRP 107 may be used
and distributed for educational, research and not-for-profit purposes, with
`raw/icrp107/LICENSE.TXT` (readme 003).
