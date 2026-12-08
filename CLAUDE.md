# CLAUDE.md: natural-state data interpretation for geothermal model calibration

This file holds the **project-specific contract**: folders, file roles and formats, deliverable names and columns, and the acceptance check. The **method** (integrity checks, natural-state verdict rubric, wellbore physics, IF97 and hydrostatic checks, per-well definitions, regimes, weights, report structure, figure style) lives in the `geothermal-data-analysis` skill. Use that skill for every natural-state task here. Its **[default]** methods are binding in the standard columns and figures below; extra methods go in extra columns or figures.

Where this file says "§4.x", "§6" or "§8.x", read the matching skill reference: §4.1 `integrity_and_timing`; §4.2–4.3 `wellbore_physics_and_thermo`; §4.4 and §5.5 `interpretation_for_calibration`; §6 `reporting_and_verification`; §8 `deliverables_and_figures`.

## 1. Ground rules

- **Ignore `README.md` and `Logs/`.**
- **`Baseline/` is read-only.** Read all input data from it. Never edit, move, rename or write anything inside it.
- **Where files go.** Scripts go in `Scripts/`. Every output goes in `Output/Calibration_Input/` (only what the calibrator needs: report, target tables, standard figures and their index) or `Output/Additional_Output/` (everything else). Write nothing loose in `Output/`. When unsure, use `Additional_Output/`.
- **Scope is the natural state only.** Production, injection and future scenarios are out of scope, except to test whether surveys represent the natural state.
- **Previous runs.** Earlier results may exist in git history or other branches. Do not restore or reuse them as inputs. Start from `Baseline/`.
- **No dataset knowledge is assumed.** Inventory `Baseline/` first and write `Output/Additional_Output/input_inventory.csv` (`role, path, note`). Every file must be covered by a row; the acceptance check reads geometry and well-block paths from it.
- **Process log.** Write `Output/Additional_Output/process_log.md` by hand. It holds the user's prompt verbatim, the rules as applied, every step including errors and fixes, the full acceptance output with each WARN explained, and any departure from these instructions.
- **Report hygiene.** Tag every claim with exactly one of `[obs]`, `[interp]`, `[assumption]`, `[reference model]`. Every number in the report comes from a script-written table.

## 2. Inputs

### 2.1 Inventory first
Before any analysis, list everything under `Baseline/` and assign every file or directory one of the roles below. Write the result to `Output/Additional_Output/input_inventory.csv`, with columns `role, path, note`:
- `path` is relative to the repository root. A directory row covers everything inside it.
- Every file under `Baseline/` must be covered by some row. Use `out_of_scope` for anything you will not read, such as production or forecast models.
- Record any role you cannot fill, and any file whose role is unclear, in the process log.

The acceptance check (§7) reads the model geometry and well-block paths from this file.

### 2.2 Roles: what counts as data and what counts as reference

| Role (`role` value) | What it is | How to use it |
|---|---|---|
| `well_data_json` | Per-well data files: track, casing/liner design, feed zones, downhole T and P surveys, transient pressures, flow records | **Data** (factual) |
| `well_data_dat` | Plain-column copies of the well data | **Data, cross-check only.** Compare with `well_data_json`; do not use as a primary source |
| `mapping` | Polylines of faults, rivers, lakes and other surface features | **Data** |
| `well_groups` | The list of wells and their groupings | **Data** |
| `geometry_dat` | The model grid file | **Geometry only:** the vertex, grid, layer, surface and well-track sections |
| `well_blocks_json` | Well-to-model-block intersections | **Geometry only.** This is **the authority for block assignment** |
| `reference_rock` | Rock types and permeabilities of the reference model | **Reference only, never evidence** |
| `reference_bc` | Boundary conditions of the reference model (heat flux, upflows, rain, surface water) | **Reference only, never evidence** |
| `reference_results` | Model results and initial conditions | **Reference only, never evidence** |
| `reference_other` | Model set-up and configuration files, parameter sets, plotting files (these may hold hard-coded paths from another machine) | **Reference only, never evidence** |
| `out_of_scope` | Production, injection and forecast models, and anything else not needed | Do not read |

- **Model properties are not evidence.** Never present a property of the reference model, such as permeability, heat flux, upflow location or rock conductivity, as if the data showed it.
- **Describing the starting model is allowed.** You may describe the reference model so the engineer can see how far the data are from it. Label that content clearly as "[reference model]".
- **State any assumption you need.** If you need a parameter that is not in the data, for example rock thermal conductivity to turn a gradient into a heat flux, state the assumed value and where it came from, tagged `[assumption]`.
- **Report provenance.** Read every source, comment and quality field in the data files and report what they say, including any labels that bear on how far the data can be trusted.

## 3. Input file formats

These describe how the information is stored. They are not findings, and they do not replace the integrity checks in §4.1. Confirm each one against the files, and record in the process log any that does not hold.

- **Model grid file (`geometry_dat`).** The file is in MULgraph format.
  - **Layer section:** each line is `index  bottom_elevation  centre_elevation` (mRL). Line 0 gives the top surface. Layer *i* runs from the bottom of layer *i*−1 down to its own bottom, so the layers tile the grid with no gaps.
  - **Surface section:** gives the ground-surface elevation of each column. `model_surface_mRL` is the column's value in this section. It is **not** the top of a layer or of the block that contains the wellhead. If a column has no entry, use the top of the grid (layer line 0) and say so.
  - Parse the sections by whitespace, not by fixed width.
  - Block names are the column name followed by the layer number.
- **Well-to-block file (`well_blocks_json`).** For each well it holds:
  - the blocks along the track, each with an elevation interval;
  - the block or blocks of each feed zone, in feed-zone order;
  - interpolation weights.

  Survey-point and feed-zone blocks must match it (§7, checks G1 and G2). If your own point-in-polygon search disagrees with it, find out why before you use either.
- **Well data files (`well_data_json`).**
  - Some list entries are stored as strings, for example `"[top, bottom, 'QUALITY']"`. Parse them with a literal evaluator, not by hand.
  - Feed-zone top and bottom may be labelled "m", but they are elevations in mRL.
  - Survey dictionaries are keyed by date, then by elevation stored as a string.
- **Plain-column files (`well_data_dat`).**
  - Survey files are two columns, `value elevation_mRL`.
  - Transient files are two columns, time in years since a reference date and value. Establish the reference date by matching the series against the JSON, and record it.
  - File names do not always follow one pattern; match files to wells by content and name. Report any irregular names.
- **Mapping file (`mapping`).** River and shoreline entries may be lists of separate segments (ragged arrays). Fault entries are single polylines. Use the feature names as given in the file.


## 5. Standard deliverables

Use these exact file names, folders and column names, with the listed columns **first and in this order**. Extra columns may follow.

### 5.1 `Output/Calibration_Input/`: what the calibrator needs

Put only these files here, so that the folder stays short enough to read in one sitting. Supporting detail goes in `Additional_Output/`.

| File | Contents and required leading columns |
|---|---|
| `NS_data_interpretation.md` | The main report (structure in §6), written by the script. It must stand on its own: it may link to `../Additional_Output/` for evidence, but must not need it to be understood |
| `NS_calibration_targets.csv` | One row per survey point: `well, x, y, elevation_mRL, T_degC, P_bar, Tsat_degC, boiling_margin_degC, column, layer, block, in_feedzone, behind_casing, above_model_surface, ns_confidence, weight, weight_reason, weight_P` |
| `feedzones.csv` | `well, feedzone, top_mRL, bottom_mRL, mid_mRL, quality, T_degC, P_bar, Tsat_degC, boiling_margin_degC, block, ns_confidence, weight_T, weight_P`. Rows within each well are in feed-zone order |
| `T_P_at_layer_centres.csv` | `well, layer, layer_centre_mRL, block, T_degC, P_bar, Tsat_degC, boiling_margin_degC`. No extrapolation |
| `well_summary.csv` | `well, Tmax_degC, Tmax_elev_mRL, T_at_TD_degC, TD_mRL, inversion_degC, inversion_top_mRL, inversion_base_mRL, shallow_gradient_degC_per_km, deep_gradient_degC_per_km, z_100C_mRL, z_200C_mRL, min_boiling_margin_degC, min_boiling_margin_elev_mRL, water_level_mRL, pivot_elev_mRL, pivot_P_bar, regime, ns_verdict, ns_confidence` |
| `figures_index.csv` | `figure_id, file, shows, wells, elevation_or_line, data_sources, claim_type`. One row per standard figure file. `figure_id` is F1–F7 from §8; `file` is the path relative to the repository root; `claim_type` is `obs`, `interp` or `mixed` |
| `figures/` | The standard figures F1–F7 (§8), and nothing else |

### 5.2 `Output/Additional_Output/`: supporting and excess information

| File | Contents and required leading columns |
|---|---|
| `input_inventory.csv` | `role, path, note` (§2.1) |
| `pressure_consistency_check.csv` | One row per well (blank gauge fields where a well has no gauge): `well, gauge_elev_mRL, survey_P_at_gauge_bar, first_gauge_date, first_gauge_P_bar, diff_survey_minus_first_bar, verdict, confidence` |
| `hydrostatic_check.csv` | `well, z_top_mRL, z_bottom_mRL, length_m, band, dP_measured_bar, dP_IF97_bar, ratio_measured_to_IF97, rho_implied_kgm3` |
| `well_geometry_check.csv` | `well, wellhead_mRL, model_surface_mRL, wellhead_minus_surface_m, max_horizontal_deviation_m, nearest_fault, dist_nearest_fault_m, nearest_water_body, dist_nearest_water_body_m`. Add one `dist_<feature>_m` column per mapped feature after these |
| `T_P_at_elevation_bands.csv` | `well, band_top_mRL, band_bottom_mRL, n_points, T_mean_degC, T_field_median_degC, T_minus_field_median_degC, P_mean_bar, P_minus_trend_bar`. Data for figure F3; one row per well per band in which the well has survey points |
| `figures/` | The interpolated companion figures (§8.4, required), plus any extra figures, including the optional reference-model companion (§8.3) |
| `run_console_log.txt` | Console output from the final run |
| `acceptance_check.txt` | Written by `Scripts/check_deliverables.py` |
| `process_log.md` | Prompt, steps and acceptance-check output (§1) |
| any other file | Additional tables, diagnostics and intermediate results are welcome here |

### 5.3 Scripts

| File | Contents |
|---|---|
| `Scripts/natural_state_analysis.py` | One script that creates both output folders and regenerates every output, **including the report, the input inventory and every figure**, when run from the repository root with `python Scripts/natural_state_analysis.py` |
| `Scripts/check_deliverables.py` | The acceptance check (§7). It is provided; do not edit it |

### 5.4 File format
Write every text output as UTF-8 with `\n` line endings, in a fixed row order (wells in `well_groups` order, then by elevation from the top down). Use 1-based integers in `feedzone` and ISO dates (`YYYY-MM-DD`). Put no timestamps anywhere except one header line in the report.

### 5.5 Weighting
- `weight` is the temperature weight: the location weight multiplied by the natural-state confidence factor.
- `weight_P` is the pressure weight. **It is non-zero only at feed zones**, where it equals the feed-zone quality factor multiplied by the confidence factor.
- In `feedzones.csv`, `weight_T` is the feed zone's location weight from the table below (normally 1.0) multiplied by the confidence factor, and `weight_P` is as above.
- Justify any departure from the defaults below in the report.

Apply the first row that matches, in this order:

| Location of the point | Temperature weight |
|---|---|
| Above the model surface | 0 |
| Within 30 m of the wellhead, or in the top block of its column | 0.3 |
| Feed zone | 1.0 |
| Behind casing | 0.5 |
| Open hole within an isothermal section (§4.2; possible internal flow) | 0.5 |
| Open hole | 0.8 |

| Natural-state confidence | Factor |
|---|---|
| high | 1.0 |
| medium | 0.75 |
| low | 0.5 |

| Feed-zone quality tag | Factor for `weight_P` |
|---|---|
| highest tag in the dataset | 1.0 |
| intermediate tag | 0.8 |
| lowest tag, or any tag that is not a quality grade | 0.5 |

State in the report which tags were found and how each was mapped.

## 6. Report structure (`Calibration_Input/NS_data_interpretation.md`)

1. **Key conclusions for calibration.** Numbered. Each one names the observation that supports it and ends with a line starting `**Action:**`.
2. **The data.** What exists (from the input inventory), how it was checked, and its provenance labels. Includes the natural-state timing verdict for each well and figure F7.
3. **Temperature structure.** Includes a well-by-well table and figures F2, F3 and F4.
4. **Pressure structure.** Includes a table at common elevations, the hydrostatic results by band, and the pressure versions of F3 and F4.
5. **Conceptual model.** Figure F6, plus a numbered table that gives, for each element in the figure, the supporting observation and its claim type.
6. **Recommended calibration set-up.** Targets and weights. Where heat and mass need to enter and leave. The permeability structure the data imply. Boundary requirements.
7. **Data quality issues and open questions.** Rank them by how much they affect calibration.
8. **Output file index.** Two lists, one per output folder.

**Report hygiene.**
- Tag every claim with exactly one of `[obs]`, `[interp]`, `[assumption]` or `[reference model]`. Do not use other spellings.
- Embed every standard figure with a relative link (`figures/<file>.png`) and a caption that states what it shows, the elevation or section line, and its claim type.
- The report must contain no unfilled template text, such as `{name}` or `nan`.
- A value stated in the text must match the table it comes from, including categorical values such as the regime.


## 7. Quality bar and acceptance check

- **Run the acceptance check after the final run:** `python Scripts/check_deliverables.py --rerun`. It checks:
  - the input inventory (I1);
  - required files in their folders, required figures, and the figure index (F1, F2, F3);
  - required columns and table structure (S1, S2) and file formats (S3);
  - survey-point and feed-zone blocks against the well-to-block file (G1, G2);
  - layer centres against the grid file's layer section, and that no value is extrapolated (G3);
  - `model_surface_mRL` against the grid file's surface section (G4);
  - Tsat against an independent IF97 Region 4, and the boiling margins (T1, T2);
  - the §4.4 definitions, recomputed from the targets table (D1);
  - the weight rules, and that natural-state confidence agrees across files (W1, W2, W3);
  - that the numbers in the report appear in the output tables, that the script writes the report, and that no template text remains (R1, R2, R4);
  - that a clean re-run reproduces every table and the report (R3);
  - the process log (P1).

  **Do not finish with any FAIL.** Fix the cause in the analysis script, not in the check. Explain every WARN in the process log.
- **Every number in the report comes from an output file** written by the script. Check the report against those tables before finishing.
- **Look at every figure** after it is generated, against its checklist in §8. Confirm that it renders and is readable, and that the labels sit on their wells.
- **Use plain units consistently** throughout: mRL, bar, °C, kJ/kg, kg/s.
- **Label the strength of each claim** with the tags in §6. Distinguish observations ("well X reaches T °C at z mRL") from interpretations ("lateral outflow").
- **Never present an anomaly as fact before checking it.** If something looks physically impossible, such as a gradient steeper than a column of water, first check for a datum, unit or wellbore explanation, and report what you found. **This applies equally to anomalies in the model geometry:** if your result disagrees with the well-to-block file or the layer section, assume your own code is wrong until you have shown otherwise.
- **Geometry self-check.** Before finishing, compare each geometric value with its source and record the result in the process log:
  - model surface against the surface section;
  - blocks against the well-to-block file;
  - layer centres against the layer section;
  - wellhead elevation against the first track point.
- **Independent review before finishing.** Re-read each key conclusion and each data-quality issue against the tables, and try to disprove it. Record in the process log what you changed as a result.


## 8. Standard figures (file contract)

Layout, style and per-figure checklists follow the skill's defaults (`deliverables_and_figures`).

### 8.2 The seven standard figures

| ID | File(s) in `Calibration_Input/figures/` | Purpose |
|---|---|---|
| F1 | `well_map.png` | Base map: where everything is, and where the sections run |
| F2 | `profile_<well>.png` (one per well) and `profile_panels_<group>.png` (one per well group) | What each well measured, and how wells compare |
| F3 | `maps_temperature_bands.png`, `maps_pressure_bands.png` | Lateral structure at depth without interpolation |
| F4 | `section_<line>.png` and `section_<line>_P.png` (at least one line, through the hottest wells) | Vertical structure between wells, within the data |
| F5 | `PT_state.png` | P–T state against the saturation curve |
| F6 | `conceptual_model.png` | The conceptual model, drawn on F1 and F4 |
| F7 | `gauge_check.png` | The natural-state test of §4.1 |

### 8.4 Interpolated companion figures (required)

The standard figures colour only the data envelope. To give the engineer a whole-field picture as well, every run also produces an interpolated companion set in `Output/Additional_Output/figures/`. It is never placed in `Calibration_Input/`, never listed in `figures_index.csv`, and never used as a target or as the only support for a conclusion.

| File | Content |
|---|---|
| `section_<line>_interpolated.png` | One per F4 line: temperature on that line |
| `section_<line>_P_interpolated.png` | One per F4 line: deviation from the hydrostatic trend on that line |
| `maps_temperature_interpolated.png`, `maps_pressure_interpolated.png` | Plan views, one panel per F3 elevation band, of the F3 quantities `T_minus_field_median_degC` and `P_minus_trend_bar` |

Fixed method, so that runs can be compared:
- **Interpolation:** linear, on a Delaunay triangulation of the data. In sections, triangulate every survey point by its distance along the line and its elevation. In plan views, triangulate the wells' band values at their track positions at mid-band (as in F3). A band panel with fewer than three wells shows symbols only.
- **No extrapolation:** colour only inside the convex hull of the data. Hatch everything outside it light grey and label it "no data". Leave the air above the model surface white.
- **Same scales and layout** as the matching standard figure: the same colour scales, elevation axis, base layer, isotherms (on the temperature sections), labels and section-line ends.
- **Show the data:** overlay every survey point (sections) or well symbol (plan views) as markers, and outline the F4 data envelope with a dashed line, so that interpolation across long gaps is visible.
- **Label it as interpolation:** each title starts with "[interpolated, not data]". The legend states the method and that colours outside the dashed envelope are not constrained by neighbouring wells.

In the report, show these figures in sections 3 and 4 as links to `../Additional_Output/figures/`, with a caption tagged `[interp]`, and list them in the output file index. Do not quote any value read from them.
*Check:*
- nothing is coloured outside the convex hull of the data;
- the F4 envelope is outlined and the data are shown;
- every title starts with "[interpolated, not data]".
