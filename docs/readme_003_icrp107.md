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
