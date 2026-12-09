# Process log

## Request (prompt, verbatim)
> Analyse the data

No project `CLAUDE.md` exists, so the default output contract of the `geothermal-data-analysis` skill was adopted (recorded here as the contract in use).

## Rules applied
Skill method and defaults: inputs read-only; natural state only; one script (`Scripts/natural_state_analysis.py`) regenerates every output; weights = location factor x confidence factor; verdict rubric, trend, hydrostatic windows, injectate test and well characteristics as in the skill's references. Reference-model, production and forecast files were identified by name and not used as evidence.

## Steps
1. Read the skill, README data standard and the checker; inventoried `Baseline/` (every file given a role).
2. Parsed JSON wells (literal-evaluated string lists), the grid file (vertices, columns, layers, surface section), the well-to-block file, the mapping file and 38 `.dat` copies.
3. Validated IF97 (own Region 4 and `iapws` Region 1 against published verification values; the script fails if they are missed).
4. Integrity checks, dat-versus-JSON cross-check, geometry checks, own column search versus the well-to-block file.
5. Gauge test, pressure trend from verified feed zones, injector test, verdicts, weights, well summary, hydrostatic windows, elevation bands, layer centres.
6. Figures F1-F7 plus interpolated companions; every figure was opened and inspected; report generated from tables.
7. Checker run with `--rerun`; clean re-run reproduced every CSV and the report.

## Errors found and fixed
- My casing/liner overlap test was inverted (it flagged every well); corrected to liner top >= casing shoe.
- First section line B projected WELL-2 (607 m off the line) onto WELL-10, overlapping their profiles; B tolerance reduced to 300 m and a third line C (WELL-2 to WELL-6, includes the three hottest wells) added.
- Fault labels fell outside the map view, axis offset text, cramped gauge titles and overlapping crossing labels were corrected after viewing the figures.
- First run lacked `run_console_log.txt`; the script now writes it.

## Format hypotheses checked against the files
Grid layer section, surface section, block naming, well-to-block file and plain-column conventions matched `known_formats.md`. Mismatches: none in format. Noted: flow `.dat` files use the opposite sign for production flow; `Wel10_*` file names are irregular; gauge elevation is in the transient file name; the transient time reference is 2014-01-01 (recovered, +/- 1 day because of the 365.25-day year).

## Independent review (try to disprove)
- WELL-2/WELL-3 "match" sits exactly at the combined rounding limit (0.1 bar = two readings rounded to 0.1). A stricter tolerance would drop both to medium; recorded as an assumption in `parameters.csv`.
- The trend rests on two wells; medium verdicts for seven wells depend on it. Stated in the report (section 7).
- "Upflow near WELL-10" is inferred from one well that is not surveyed deeper than -350 mRL; WELL-2 is offered as the alternative.
- Cased/open band for windows spanning the casing shoe uses the majority of length; `spans_shoe` column records which windows are affected.

## Departures from instructions
- None from the skill defaults except: (a) the gauge match tolerance is 0.1 bar (rounding of two 1-decimal readings), and the first gauge reading of each series is treated as the pre-production reading `[assumption]`; (b) three section lines are used; (c) windows spanning the shoe take the band holding most of their length; (d) no linear pressure trend fits within 0.1 bar, so the best (quadratic) fit is used, as the skill allows.
- Unclear roles: none left unassigned. Files identified but not read: reference-model, production and forecast files.

## Acceptance check output
```
PASS  I1   25 inventory rows, all roles valid and paths present
PASS  I1   every Baseline file is covered by the inventory
PASS  F1   all 14 required files present in their folders
PASS  F1   all standard figure types present
PASS  F2   figure index lists 23 files covering ['F1', 'F2', 'F3', 'F4', 'F5', 'F6', 'F7']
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
PASS  R1   6/420 report numbers (1%) not found in any output table; first: ['6771', '4865', '15066.2', '1966.1', '13100.1', '266']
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
