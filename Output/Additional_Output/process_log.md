# Process log: natural-state data interpretation

## 1. Prompt (verbatim)

> Analyse the data

## 2. Rules as applied

- `CLAUDE.md` (project contract) and the `geothermal-data-analysis` skill were followed. `README.md` and `Logs/` were ignored. `Baseline/` was only read.
- Scope: natural state only. Production and injection records were read only to test whether the surveys represent the natural state (first-flow dates, injectate enthalpy).
- Scripts: `Scripts/natural_state_analysis.py` regenerates every output (inventory, tables, figures, report, console log). `Scripts/check_deliverables.py` was not edited.
- Outputs only in `Output/Calibration_Input/` and `Output/Additional_Output/`.
- Reference-model files (rock types, boundary conditions, natural-state generators) were read only to describe the starting model, tagged `[reference model]` in the report. None was used as evidence.
- Weights: the section 5.5 defaults, unchanged. Quality tags found: HIGH 1.0, MEDIUM 0.8, LOW 0.5, 'Synthetic' (non-grade) 0.5.
- Verdict rubric: skill defaults. Gauge precision 0.2 bar (assumption: twice the 0.1 bar reading resolution); feed-zone tolerance max(3 bar, 2 x RMS) = 3.0 bar.

## 3. Steps

1. Read the skill references, `CLAUDE.md` and the checker's specification.
2. Inventoried `Baseline/` (one dataset, `Teaching_Model_3D`, 75 files). Wrote `input_inventory.csv` (18 rows; directory rows cover Data_json, Data_dat, Plotting, Production, FutureScenarios, Parameters).
3. Confirmed formats against the files (details in section 5 below).
4. Parsed the grid, block file, well JSON, mapping. Cross-checked all 38 plain-column files against the JSON.
5. Gauge test, injectate temperature, feed-zone trend test, verdicts and confidences.
6. Targets, feed zones, layer centres, summary, hydrostatic windows, elevation bands, geometry and integrity checks.
7. Figures F1 to F7, interpolated companions, report.
8. Ran the acceptance check, fixed causes in the script, re-ran until 0 FAIL and 0 WARN, with `--rerun`.

## 4. Errors found and fixed during the work

- **Hydrostatic sign.** First version gave negative measured-to-IF97 ratios because dP was taken top minus bottom. Fixed (bottom minus top).
- **Pressure trend.** A linear and then a quadratic fit through all survey points of the verified wells gave poor residuals (RMS about 3 to 4 bar) because the shallow gradients of hot wells are steeper than the deep ones. Replaced with a reference profile equal to the mean survey pressure of the gauge-verified wells at each elevation (no extrapolation). This matches the skill's wording "pressure trend of gauge-verified wells at the same elevations".
- **Plain-column cross-check.** First version reported mismatches of up to 285. Cause: production flows in the `.dat` files are stored as negative numbers (sign convention), and several injection series are identical between wells, so content matching was ambiguous. Fixed by comparing absolute values and preferring the name-based well when series are identical. Final maximum difference 0.0.
- **Casing-liner overlap** sign in `well_integrity_checks.csv` was reversed; fixed.
- **Section figures.** A well outside the section-line ends (WELL-9, on line A) extended the coloured envelope beyond the last well. Wells whose projection lies outside the line are now excluded. The upflow arrow in F6 pointed down; fixed. Fault labels in the plan views fell outside the zoomed panels; fixed.
- **Report.** Early text said "Three wells" for two high-confidence wells, printed integers as floats, and called the hydrostatic check "consistent" although the cased-band ratios are anomalous. All corrected; the anomaly is now conclusion 6 and data issue 1.
- **Checker quirk (R1).** Numbers after an integer in a CSV row (for example `16,1.019`) were parsed as one token, so the report values looked unmatched. Reordered columns and wrote elevations as floats in two tables. No check or acceptance logic was changed.

## 5. Format confirmations and mismatches (CLAUDE.md section 3)

- Grid vertex lines have no whitespace between the name and the coordinates (`aab2812872.706327567.88`), so they were parsed with a regular expression; every other section was parsed by whitespace. **Departure from "parse by whitespace"**, forced by the file. All 398 columns and 69 layers parsed; layers tile with no gaps; surface section has 398 entries.
- Feed-zone top and bottom are labelled "m" but are elevations (they lie inside the track elevation range). Confirmed.
- Survey dictionaries: one date per well (29/07/2015) for both T and P, same elevations in T and P.
- `.dat` surveys: two columns `value elevation`; match JSON exactly. Transient files: time in years since the first JSON date of the series (reference 2014-01-01 for WELL-2, 3, 9; 2020-01-01 for WELL-10; 2019-12-01 for the WELL-10 production series). Recorded in `transient_time_reference.csv`.
- **Irregular names:** five files for WELL-10 are named `Wel10_...` instead of `Well10_...`. Matched by content.
- `.dat` production flows are stored with a negative sign.
- Mapping: faults are single polylines; Tarawera River and river are ragged lists of segments; Lake Tarawera is a single polyline.
- Block file: feed-zone intervals match the well data for every well.

## 6. Geometry self-check (CLAUDE.md section 7)

- Model surface against the surface section: all 10 wells match (checker G4). Wellheads lie below the model surface in 8 wells (up to 105 m), see data issue 3 in the report; this is a property of the data, not of the code.
- Blocks against the block file: all 266 survey points and 18 feed zones match (G1, G2). The script's own point-in-polygon search agreed with the block file at all points (0 differences), so no tie-break was needed beyond boundary elevations.
- Layer centres against the layer section: all match (G3); no extrapolation.
- Wellhead elevation against the first track point: equal for all wells (`well_integrity_checks.csv`).

## 7. Independent review: attempts to disprove the conclusions

- **Hot core (conclusion 1).** The three hottest wells are close together, but WELL-10 stops at -350 mRL, so its classification as "upflow" rests on a short profile; the report states that a single upflow cannot be distinguished from several, and that a deeper survey would decide. Kept as interpretation.
- **Outflow (conclusion 2).** Checked that the inversions are real and not a casing effect: all inversion tops lie in open hole below the shoes and they appear in six wells at similar elevations. WELL-5 is also an injector with an isothermal section, so its inversion is the least certain; its confidence is low.
- **Recharge (conclusion 3).** WELL-8 has Tmax 93.1 degC at TD, still rising with depth, and an inversion of only 4.5 degC. "Recharge/downflow" follows the rule (Tmax below 100 degC) but the data could equally show a low-gradient conductive column. Kept, tagged as interpretation.
- **Pressure connection (conclusion 5).** The tolerance is only 3.0 bar and WELL-1's feed-zone residual (-2.92 bar) is close to it. A slightly different trend would make WELL-1 "possibly disturbed" (low). Reported as an open question in the data issues.
- **Hydrostatic anomaly.** The first draft called pressure gradients consistent. Disproved: cased-band ratios reach 1.551 and implied densities 1340.9 kg/m3. Checks: datum cannot change a gradient; units or gravity would also affect open hole, which gives about 1.02; two-phase would lower the density; rounding is under 0.01. Cause unresolved; reported as the top data issue.
- **Date label.** Surveys are dated after first production, but two gauge matches within 0.1 bar to the 2014 readings show they represent the pre-production state, so the gauge decides.

Changes made as a result: conclusion 6 and data issue 1 were rewritten; data issues 3 to 7 added; WELL-1 sensitivity noted.

## 8. Roles not filled and unclear files

- No role was missing. `Data/Area_data.json` (field-total production) was assigned `out_of_scope` and not read. `Models/TE14515/gTE14515.auxjson` (9 MB) was assigned `reference_other` and not read. `.incon` was assigned `reference_results` and not read. `Data/Plotting/*.json` are plot configurations with hard-coded paths from another machine, `reference_other`.

## 9. Departures from the instructions

- Grid vertices parsed with a regular expression rather than by whitespace (the file has no whitespace there).
- The pressure reference for `P_minus_trend_bar` is the mean profile of the gauge-verified wells, not an ordinary least-squares line (a line fitted the data poorly). Verdict thresholds still follow the skill defaults.
- Standard figure F4 data envelope: colour is drawn between adjacent wells (gap up to 2500 m) where both have data at an elevation; the instructions do not fix this definition. The interpolated companions use the mandated Delaunay method and outline this envelope.
- Extra tables and columns were added only in `Additional_Output/` or after the required columns.

## 10. Acceptance check output (final run, `python Scripts/check_deliverables.py --rerun`)

All 38 items passed, with no WARN to explain (the R1 note from an earlier run was fixed, see section 4).

```
PASS  I1   18 inventory rows, all roles valid and paths present
PASS  I1   every Baseline file is covered by the inventory
PASS  F1   all 14 required files present in their folders
PASS  F1   all standard figure types present
PASS  F2   figure index lists 21 files covering ['F1', 'F2', 'F3', 'F4', 'F5', 'F6', 'F7']
PASS  F2   every Calibration_Input figure is indexed
PASS  F3   no standard file is misplaced
PASS  F3   Calibration_Input holds only standard files
PASS  S1   input_inventory.csv: columns OK
PASS  S1   NS_calibration_targets.csv: columns OK
PASS  S1   feedzones.csv: columns OK
PASS  S1   T_P_at_layer_centres.csv: columns OK
PASS  S1   well_summary.csv: columns OK
PASS  S1   pressure_consistency_check.csv: columns OK
PASS  S1   hydrostatic_check.csv: columns OK
PASS  S1   well_geometry_check.csv: columns OK
PASS  S1   T_P_at_elevation_bands.csv: columns OK
PASS  S1   figures_index.csv: columns OK
PASS  S2   one pressure-consistency row per well
PASS  S2   hydrostatic band labels OK
PASS  S3   UTF-8, integer feed zones, ISO dates
PASS  S3   LF line endings
PASS  T1   Tsat agrees with an independent IF97 Region 4 within 0.1 K at every point
PASS  T2   boiling margins consistent
PASS  D1   all 160 well_summary values match the §4.4 definitions
PASS  W1   weights valid
PASS  W2   ns_confidence takes 3 values across wells
PASS  W3   weights follow §5.5; verdict and confidence agree across files
PASS  R1   0/379 report numbers (0%) not found in any output table; first: []
PASS  R2   analysis script writes the report
PASS  R4   no unfilled template text in the report
PASS  P1   process log has prompt, departures and acceptance check
PASS  G1   all 266 survey-point blocks match the well-to-block file
PASS  G2   all 18 feed-zone blocks match
PASS  G3   all 30 layer centres match the grid file
PASS  G3   no layer-centre row lies outside its well's survey range
PASS  G4   model_surface_mRL matches the surface section for all 10 wells
PASS  R3   re-run reproduces every CSV and the report

0 FAIL, 0 WARN, 38 PASS
```
