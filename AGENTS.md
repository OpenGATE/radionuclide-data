# radionuclide-data, notes for agents

- Layout: `scripts/` (download and convert), `raw/<source>/` (downloads as
  received, gzipped, in git; `raw/*/cache/` not in git), `data/<source>/` (the
  database), `radionuclide_data/` (python API), `docs/` (readme_NNN_<topic>.md).
- Work in progress is tracked in the opengate repo:
  `opengate/docs_dev/readme_wip_016_radionuclide_data.md` (not in git).
- Raw files are written with gzip mtime=0, so the same download gives the same
  bytes: an update of a source shows up as a git diff.
- Run python with `-I` on downloaded data.
