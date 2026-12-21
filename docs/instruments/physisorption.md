# Physisorption (N₂ physisorption, BET): `PhysisorptionData`

`PhysisorptionData` is the container for a single isotherm *branch*: relative pressure versus quantity adsorbed (cm³ g⁻¹ STP), wrapped like a single spectrum. A reading that produces both branches returns two instances. The BET fit is modelled directly alongside the curve it was derived from; everything else an instrument reports (t-Plot, BJH, sample log) is preserved verbatim under `.report`.

- **Constructors**: `from_tristar_xls` (Micromeritics TriStar II 3020 multi-report `.XLS`; returns a dict with `"adsorption"` / `"desorption"`), `from_arrays`, `from_netcdf`
- **Accessors**: `relative_pressure`, `values`, `n_points`, `bet`, `surface_area_bet` (m² g⁻¹), `report`, `header`, `sample_name`, `sample_mass_g`; `get_quantity_adsorbed(target_relative_pressure, method, tolerance)`
- **Export**: `to_netcdf`

```python
branches = ldp.PhysisorptionData.from_tristar_xls(xls_file)
adsorption = branches["adsorption"]
adsorption.surface_area_bet                     # BET surface area in m^2 g^-1
adsorption.report["analyses"]["t_plot"]         # everything else MicroActive reported
```

**TriStar II 3020** (`lab_data_parser.physisorption.tristar.read_export`): parses a MicroActive "print selected reports to Excel" export, where every report is its own block of columns separated by a `"|"` divider, with a generic state machine for `key: value` rows, notes and one data table per block. The report labels change capitalisation between exports ("BET Surface Area" in 2026-07, "BET surface area" earlier), so every lookup goes through `tristar.scalar`, which ignores case.

**Own analyses** (`lab_data_parser.physisorption.analysis`): `fit_bet(x, n, low, high)` fits the BET line over a range and tests it against the criteria of Rouquerol et al. (`result.rouquerol.all_pass`); `scan_bet_ranges(x, n)` lists every range of measured points that passes all four. `bjh(x, n, meniscus=...)` computes the BJH distribution from the points of one branch (for desorption, put the highest point of the measurement first), with the step numbers of each class (`liquid_released_cm3_g`, `film_thinning_cm3_g`). Use it where the instrument's BJH table stops: a TriStar report starts its BJH near p/p° = 0.90, about 20 nm, whatever width range it states.

Which reports an export holds depends on what was selected in MicroActive, so `report["analyses"]` only carries the groups that are actually there. Recognised: `isotherm`, `bet`, `langmuir`, `freundlich`, `temkin`, `t_plot`, `alpha_s`, `f_ratio`, `bjh_adsorption`, `bjh_desorption`, each a `{"report", "plots"}` pair. `alpha_s` and `f_ratio` only appear in exports of the TriStar II 3020 software (3.02), not of MicroActive (3.00); without a reference isotherm on the instrument they hold only the instrument's message. A block whose title is not in `tristar.SECTION_TITLES` is skipped with a warning and its data is lost, so when a new export logs "Could not identify a known section title", add the title (and its analysis group) rather than ignoring it.

One trap in the BJH tables: the printed `Pore Width Range` is rounded to 0.1 nm, which collapses to a zero-width class (`2.8 - 2.8`) wherever the series is finer than that. Use the full-precision `Average Width` column and rebuild the class edges from it when forming a dV/dlog(w) distribution.

---

See also: [examples/physisorption.ipynb](../../examples/physisorption.ipynb); the [instruments overview](README.md).
