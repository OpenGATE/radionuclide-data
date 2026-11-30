# readme 006: comparison of the sources

`scripts/compare.py --out <folder>` writes csv tables that compare the
three sources, and prints a summary (about 10 s):

| file | content |
| --- | --- |
| `sources.csv` | per source: nuclides, ground states, isomers, with gamma lines, with beta spectra, years of the evaluations (first, median, last), extraction date |
| `overlap.csv` | nuclides in each combination of sources |
| `totals.csv` | per nuclide, type and source: number of lines, yield (sum of the intensities) and energy per decay (sum of E x I, keV) |
| `gamma_lines.csv` | gamma lines matched by energy, for the nuclides in two sources or more |
| `half_life.csv` | half-life in each source |
| `beta_spectra.csv` | per spectrum: integral, mean energy, endpoint, and the sum of the beta lines |

## Matching of the gamma lines

Two lines match when their energies differ by less than 0.3 keV + 0.2 %
of the energy; the closest pairs are matched first, each line once. The
reference energies are those of ENSDF, then the lines of DDEP and ICRP
107 that match nothing. In `gamma_lines.csv`, an intensity is empty when
the source gives no gamma line with an intensity for this nuclide
(readme 005), and 0 when it gives other lines but not this one. `dE_<source>` is the energy of the source minus the
reference energy.

A line missing in one source is often not a missing line:

- ICRP 107 gives the lines of a short-lived daughter isomer with the
  daughter, ENSDF with the parent: the 662 keV line is in Cs-137 for
  ENSDF and in Ba-137m only for ICRP 107 (same for Sn-113 and In-113m).
- The energy changed by more than the tolerance (Sn-110: 280.5 keV in
  ENSDF, 283.0 keV in ICRP 107).
- ICRP 107 gives the prompt and delayed fission gammas (Cf-254).
