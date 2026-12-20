# Changelog

All notable changes to lab-data-parser. The version follows
[Semantic Versioning](https://semver.org): while the major number is 0, a
**minor** step (0.3 to 0.4) may change the public API and says how, a
**patch** step (0.3.0 to 0.3.1) fixes a bug or reads a new variant of a
file without changing what existing code gets back.

The version is written once, in `pyproject.toml`, and read at run time as
`lab_data_parser.__version__`. Every processing history entry and every
provenance file of `PhD_execute` records it, so a processed file says which
parser read it.

## [0.3.0] - 2026-12-20

First numbered release. Everything up to here carried the version 0.2.0
without being tagged, so a provenance file saying 0.2.0 means "some state of
the main branch before 2026-12-20"; its commit hash is the reliable pointer.

### Added
- `lab_data_parser.__version__`.
- TriStar: the "Alpha-S Method" and "f-Ratio Method" blocks of exports
  written by the TriStar II 3020 software 3.02 (December 2026) are recognised
  as the analysis groups `alpha_s` and `f_ratio`. Before, each was skipped with
  a "Could not identify a known section title" warning. Isotherm, BET, t-plot
  and BJH were read correctly either way.
- Test fixture `tests/physisorption/tristar/2026-N-457.XLS` (Fuji Silysia
  CARiACT Q-3, TriStar software 3.02).
