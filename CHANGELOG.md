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

## [0.4.1] - 2026-12-21

### Fixed
- Quadstar `.asc` exports (`massspec.quadstar.parse_data_lines`) and the LabVIEW log of b67 box 5
  (`processdata.labview.b67box5`) read the US-style timestamps their PCs write since 2026-11 (month first,
  12 h clock, "11/10/2026 9:19:59:00 AM") as well as the old day-first ones. Before, Quadstar rows came back
  as NaT and box 5 logs did not load. Quadstar warns when rows match neither format and raises when none
  does; box 5 raises when a file matches neither.
- The physisorption analysis tests are renamed to `test_physisorption_analysis.py`, so they no longer clash
  with `tests/xrd/test_analysis.py` when the whole suite runs.

## [0.4.0] - 2026-12-20

### Added
- `lab_data_parser.physisorption.analysis`: BET as a line over any range with the two criteria and two
  checks of Rouquerol et al. (`fit_bet`, `scan_bet_ranges` for every range that passes all four), and the
  BJH pore size distribution computed from the isotherm (`bjh`, Barrett, Joyner and Halenda Eq. 8, each
  class tracked by itself, the step numbers of every class kept). Constants as a TriStar report states
  them. Needed because the TriStar's own BJH tables start near p/p° = 0.90 whatever width range is set,
  and the report does not test its BET range. On MCM-41 (`2026-N-353`) the BJH volume agrees with the
  report's within 5 % where both have classes.
- `single_point_bet`: the single-point BET area at the measured point nearest a given p/p° (default
  0.30), as supplier certificates quote it (Fuji Silysia's CARiACT CoAs, by their mail of 2026-12-21).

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
