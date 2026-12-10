# Default output contract

**[default] for the whole file.** Use it only when the request and project files do not specify their own layout. If a project supplies a contract (a CLAUDE.md, spec, template or checker), that contract replaces this file. The evidence rules in `SKILL.md` are never replaced by a contract.

Paths below are relative to the project root. `Calibration_Input/` and `Additional_Output/` sit under `Output/`. Write nothing loose in `Output/`. When unsure, use `Additional_Output/`.

## Ground rules
- Inputs are read-only. Never edit, move, rename or write inside the input area.
- Scope is the production and injection history. The natural state is an input (a prior analysis, if present), not a product. Forecast scenarios are out of scope.
- Start from the inputs. Do not restore or reuse earlier results (git history, other branches, old outputs) as inputs. A prior natural-state analysis is an allowed input only if the project names it, and is listed in the inventory with role `prior_ns_analysis`.
- If `Output/` already holds another stage (for example the natural-state outputs), write to a separate folder and say so in the log. The script and the checker both take `--outdir`.
- Scripts go in `Scripts/`. One script, `Scripts/production_history_analysis.py`, creates both output folders and regenerates every output, including the report, the inventory and every figure, when run from the project root.

## Conventions (stated once, used everywhere)
- **Time.** Calendar dates in ISO (`YYYY-MM-DD`) plus `time_yr`, decimal years since the history start date (state it in the report header), 365.25 days per year.
- **Flow sign.** `mass_flow_kgs` is always non-negative. Direction is in the `type` column (`production` is out of the reservoir, `injection` is into it). Never write a signed flow.
- **Units.** kg/s, kJ/kg, bar (absolute), degC, mRL, MW, Mt. Say so in every table's column names.

## `Output/Calibration_Input/`: what the calibrator needs
Only these files, so the folder can be read in one sitting. Required leading columns come first and in this order. Extra columns may follow.

| File | Contents and leading columns |
|---|---|
| `PH_data_interpretation.md` | The report (structure in `reporting_and_verification.md`), written by the script. It must stand on its own and may link to `../Additional_Output/` for evidence |
| `PH_calibration_targets.csv` | Long format, one row per observation: `well, quantity, date, time_yr, value, unit, sigma, elevation_mRL, feedzone, block, role, period, epoch, confidence, quality_flag, weight, weight_reason, source`. `quantity` is one of `P_transient`, `P_downhole`, `T_downhole`, `h_discharge`, `steam_flow`, `power`. `role` is `target`. `period` is `calibration` or `validation`. `epoch` is `initial`, `history` or `unresolved`. Blank `feedzone` where not at a feed zone |
| `PH_forcing_rates.csv` | `well, type, date, time_yr, mass_flow_kgs, enthalpy_kJkg, temperature_degC, source, quality_flag`. `temperature_degC` is for injection only (IF97 Region 1 at the stated pressure). Producers' enthalpy appears here only if the generator type imposes it, otherwise it is a target |
| `feedzone_allocation.csv` | `well, type, date, feedzone, proportion, top_mRL, bottom_mRL, mid_mRL, quality, block`. Feed-zone order within each well, shallowest first |
| `well_history_summary.csv` | `well, role, first_date, last_date, n_points, longest_gap_days, cum_mass_Mt, mean_flow_kgs, flow_first_year_kgs, flow_last_year_kgs, h_first_kJkg, h_last_kJkg, h_slope_kJkg_per_yr, h_state_first, h_state_last, P_first_bar, P_last_bar, drawdown_bar, rate_first_year_bar_per_yr, rate_last3_bar_per_yr, P_inf_bar, tau_yr, fit_rms_bar, T_inj_degC, survey_epoch, survey_confidence`, then optionally `h_slope_se`. Blank where not applicable |
| `field_balance.csv` | `date, time_yr, prod_mass_kgs, inj_mass_kgs, net_kgs, reinjection_fraction, steam_computed_kgs, steam_reported_kgs, steam_ratio, power_computed_MW, power_reported_MW, power_ratio`. Monthly or the finest common step |
| `series_roles.csv` | `well, quantity, role, reason, n_points, first_date, last_date` |
| `figures_index.csv` | `figure_id, file, shows, wells, period, data_sources, claim_type`. One row per standard figure file. `claim_type` is `obs`, `interp` or `mixed` |
| `figures/` | The standard figures H1 to H7 and nothing else |

`weight` is the combined weight (base times quality times confidence). `sigma` is in the unit of `value`. In `PH_forcing_rates.csv`, `quality_flag` is `ok`, `gap_filled`, `outlier`, `step` or `unresolved`. In the targets table, `quality_flag` has the same codes. A flagged row has weight 0 until the log resolves it.

## `Output/Additional_Output/`: supporting information
| File | Contents and leading columns |
|---|---|
| `input_inventory.csv` | `role, path, note`. `path` is relative to the project root, and a directory row covers everything inside it. Every input file must be covered. Use `out_of_scope` for anything not read |
| `series_qc.csv` | `well, quantity, n_points, first_date, last_date, median_step_days, longest_gap_days, min, max, n_zero, n_negative_source, n_outliers, n_steps, source_sign` |
| `time_reference_check.csv` | `source, reference_date, days_per_year, max_residual_yr, verdict`. One row per distinct plain-column time convention |
| `redundant_copy_check.csv` | `well, quantity, n_json, n_dat, max_abs_value_diff, max_time_diff_yr, sign_json, sign_dat, verdict` |
| `survey_epoch_check.csv` | `well, survey_date_label, gauge_elevation_mRL, survey_P_at_gauge_bar, nearest_transient_date, nearest_transient_P_bar, diff_bar, verdict, confidence`. One row per surveyed well, blank gauge fields where there is no gauge |
| `enthalpy_state.csv` | `well, date, h_kJkg, P_res_bar, hf_kJkg, hg_kJkg, state, T_equiv_degC, x_res`. Liquid-fed rows have `T_equiv_degC` and blank `x_res` |
| `injection_temperature.csv` | `well, enthalpy_kJkg, pressure_bar, temperature_degC, flow_range_kgs` |
| `pressure_decline_fits.csv` | `well, elevation_mRL, P0_bar, P_inf_bar, tau_yr, rms_bar, n_points, form, verdict` |
| `feedzone_allocation_check.csv` | `well, type, n_feedzones_design, n_columns, sum_min, sum_max, n_dates, verdict` |
| `status_table.csv` | `well, status, start_date, end_date`. Status is `producing`, `shut` or `injecting` |
| `figures/` | Companion figures and any extra figures |
| `run_console_log.txt` | Console output of the final run |
| `acceptance_check.txt` | Written by `scripts/check_history_deliverables.py` |
| `process_log.md` | Hand-written. Contents in `reporting_and_verification.md` |
| anything else | Extra tables, diagnostics and intermediate results are welcome here |

## Standard figures
| ID | File(s) in `Calibration_Input/figures/` | Purpose |
|---|---|---|
| H1 | `field_overview.png` | Well map with roles (producer, injector, monitor), feed-zone blocks, mapped features |
| H2 | `rates_<well>.png` per active well; `rates_panels_<group>.png` | Mass flow and enthalpy through time, shut-in and flags marked |
| H3 | `field_balance.png` | Production, injection, net, reinjection fraction; steam and power computed against reported |
| H4 | `pressure_history.png` | Transient feed-zone pressure per well with fitted decline; calibration and validation periods shaded |
| H5 | `enthalpy_state.png` | Discharge enthalpy through time per well against `h_f(P)` and `h_g(P)` |
| H6 | `survey_epoch.png` | Survey pressure at gauge against the transient series, with the epoch verdict |
| H7 | `response_model.png` | Reservoir response and interaction model on the plan, solid arrows only where a measurement supports them |

Layout and style are in `deliverables_and_figures.md`.

## File format
UTF-8 with `\n` line endings. Fixed row order: wells in well-list order, then by date. 1-based integers in `feedzone`. ISO dates. No timestamps except one header line in the report.

## Acceptance check
Run after the final run, from the project root:

`python .claude/skills/geothermal-production-history-analysis/scripts/check_history_deliverables.py --rerun`

- It reads input paths from `input_inventory.csv`, so that file must be accurate.
- Do not edit the checker. If it fails, fix the analysis script. Do not finish with any FAIL, and explain every WARN in the process log.
- Check IDs (I1, F1 to F3, S1 to S3, C1 to C6, B1, B2, W1, W2, R1 to R4, P1) are listed in its docstring.
- It expects the folder names and columns above. If a project supplies different ones, the project's own checker applies instead.
