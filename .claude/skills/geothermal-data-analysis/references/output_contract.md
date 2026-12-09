# Default output contract

**[default] for the whole file.** Use it only when the request and project files do not specify their own layout. If a project supplies a contract (a CLAUDE.md, spec, template or checker), that contract replaces this file. The evidence rules in `SKILL.md` are never replaced by a contract.

Paths below are relative to the project root. `Calibration_Input/` and `Additional_Output/` sit under `Output/`. Write nothing loose in `Output/`. When unsure, use `Additional_Output/`.

## Ground rules
- Inputs are read-only. Never edit, move, rename or write inside the input area.
- Scope is the natural state only. Production, injection and forecast data are out of scope, except to test whether surveys represent the natural state.
- Start from the inputs. Do not restore or reuse earlier results (git history, other branches, old outputs) as inputs.
- Scripts go in `Scripts/`. One script, `Scripts/natural_state_analysis.py`, creates both output folders and regenerates every output, including the report, the inventory and every figure, when run from the project root.

## `Output/Calibration_Input/`: what the calibrator needs
Only these files, so the folder can be read in one sitting. Required leading columns come first and in this order. Extra columns may follow.

| File | Contents and leading columns |
|---|---|
| `NS_data_interpretation.md` | The report (structure in `reporting_and_verification.md`), written by the script. It must stand on its own and may link to `../Additional_Output/` for evidence |
| `NS_calibration_targets.csv` | `well, x, y, elevation_mRL, T_degC, P_bar, Tsat_degC, boiling_margin_degC, column, layer, block, in_feedzone, behind_casing, above_model_surface, ns_confidence, weight, weight_reason, weight_P` |
| `feedzones.csv` | `well, feedzone, top_mRL, bottom_mRL, mid_mRL, quality, T_degC, P_bar, Tsat_degC, boiling_margin_degC, block, ns_confidence, weight_T, weight_P`. Feed-zone order within each well |
| `T_P_at_layer_centres.csv` | `well, layer, layer_centre_mRL, block, T_degC, P_bar, Tsat_degC, boiling_margin_degC`. Interpolated only, no extrapolation |
| `well_summary.csv` | `well, Tmax_degC, Tmax_elev_mRL, T_at_TD_degC, TD_mRL, inversion_degC, inversion_top_mRL, inversion_base_mRL, shallow_gradient_degC_per_km, deep_gradient_degC_per_km, z_100C_mRL, z_200C_mRL, min_boiling_margin_degC, min_boiling_margin_elev_mRL, water_level_mRL, pivot_elev_mRL, pivot_P_bar, regime, ns_verdict, ns_confidence` |
| `figures_index.csv` | `figure_id, file, shows, wells, elevation_or_line, data_sources, claim_type`. One row per standard figure file; `claim_type` is `obs`, `interp` or `mixed` |
| `figures/` | The standard figures F1–F7 and nothing else |

`weight` is the temperature weight (location weight times confidence factor). `weight_P` is non-zero only at feed zones. In `feedzones.csv`, `weight_T` is the feed zone's location weight times the confidence factor. The weight tables are in `interpretation_for_calibration.md`.

## `Output/Additional_Output/`: supporting information
| File | Contents and leading columns |
|---|---|
| `input_inventory.csv` | `role, path, note`. `path` is relative to the project root, and a directory row covers everything inside it. Every input file must be covered. Use `out_of_scope` for anything not read |
| `pressure_consistency_check.csv` | One row per well, blank gauge fields where there is no gauge: `well, gauge_elev_mRL, survey_P_at_gauge_bar, first_gauge_date, first_gauge_P_bar, diff_survey_minus_first_bar, verdict, confidence` |
| `hydrostatic_check.csv` | `well, z_top_mRL, z_bottom_mRL, length_m, band, dP_measured_bar, dP_IF97_bar, ratio_measured_to_IF97, rho_implied_kgm3` |
| `well_geometry_check.csv` | `well, wellhead_mRL, model_surface_mRL, wellhead_minus_surface_m, max_horizontal_deviation_m, nearest_fault, dist_nearest_fault_m, nearest_water_body, dist_nearest_water_body_m`, then one `dist_<feature>_m` column per mapped feature |
| `T_P_at_elevation_bands.csv` | `well, band_top_mRL, band_bottom_mRL, n_points, T_mean_degC, T_field_median_degC, T_minus_field_median_degC, P_mean_bar, P_minus_trend_bar`. Data for the band maps |
| `figures/` | Interpolated companion figures and any extra figures |
| `run_console_log.txt` | Console output of the final run |
| `acceptance_check.txt` | Written by `scripts/check_deliverables.py` |
| `process_log.md` | Hand-written; contents in `reporting_and_verification.md` |
| anything else | Extra tables, diagnostics and intermediate results are welcome here |

## Standard figures
| ID | File(s) in `Calibration_Input/figures/` | Purpose |
|---|---|---|
| F1 | `well_map.png` | Base map and section lines |
| F2 | `profile_<well>.png` per well; `profile_panels_<group>.png` per well group | Each well's data, and wells compared |
| F3 | `maps_temperature_bands.png`, `maps_pressure_bands.png` | Lateral structure at depth, no interpolation |
| F4 | `section_<line>.png` and `section_<line>_P.png`, at least one line through the hottest wells | Vertical structure between wells, within the data |
| F5 | `PT_state.png` | P–T state against the saturation curve |
| F6 | `conceptual_model.png` | Conceptual model on F1 and F4 |
| F7 | `gauge_check.png` | The natural-state test |

Layout and style are in `deliverables_and_figures.md`.

### Interpolated companions (required in this contract)
Written to `Additional_Output/figures/`. Never in `Calibration_Input/`, never in `figures_index.csv`, never a target or the only support for a conclusion.

| File | Content |
|---|---|
| `section_<line>_interpolated.png` | Temperature on each F4 line |
| `section_<line>_P_interpolated.png` | Deviation from the hydrostatic trend on each F4 line |
| `maps_temperature_interpolated.png`, `maps_pressure_interpolated.png` | Plan views, one panel per F3 band, of `T_minus_field_median_degC` and `P_minus_trend_bar` |

Fixed method:
- **Interpolation:** linear on a Delaunay triangulation of the data. Sections use distance along the line and elevation. Plan views use each well's band value at its track position at mid-band. A panel with fewer than three wells shows symbols only.
- **No extrapolation:** colour only inside the convex hull, hatch the rest light grey labelled "no data", and leave air above the model surface white.
- Same scales, axes, base layer, isotherms and line ends as the matching standard figure.
- Overlay every data point or well symbol, and outline the F4 data envelope with a dashed line.
- Every title starts with "[interpolated, not data]". The legend states the method and that colour outside the dashed envelope is unconstrained.
- In the report, link them from the temperature and pressure sections with captions tagged `[interp]`, and list them in the file index. Quote no values from them.

## File format
UTF-8 with `\n` line endings. Fixed row order: wells in well-list order, then by elevation from the top down. 1-based integers in `feedzone`. ISO dates (`YYYY-MM-DD`). No timestamps except one header line in the report.

## Acceptance check
Run after the final run, from the project root:

`python .claude/skills/geothermal-data-analysis/scripts/check_deliverables.py --rerun`

- It reads geometry and well-block paths from `input_inventory.csv`, so that file must be accurate.
- Do not edit the checker. If it fails, fix the analysis script. Do not finish with any FAIL, and explain every WARN in the process log.
- Its comments cite section numbers of the original project spec. The check IDs (I1, F1–F3, S1–S3, G1–G4, T1–T2, D1, W1–W3, R1–R4, P1) are listed in its docstring.
- It expects the folder names and columns above. If a project supplies different ones, the project's own checker applies instead.
