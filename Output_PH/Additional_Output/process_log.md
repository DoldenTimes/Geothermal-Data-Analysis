# Process log: production-history analysis

## Prompts (verbatim, in order)
1. "What alterations would need to be made to convert the skill into a production history data analysis skill for model calibration?"
2. "Using the full skill, the suggested changes, and the production history data present in Baseline as a reference, draft the new skill"
3. "Write the script"

Prompt 3 is the request this run answers. The skill it implements is `.claude/skills/geothermal-production-history-analysis/` (default contract in `references/output_contract.md`).

## Rules as applied
- Inputs read-only. Everything under `Baseline/` is inventoried by content, with one row per file. Nothing is written there.
- Scope is the 2014 to 2025 production and injection history. The reference model (rock types, boundary conditions, natural-state files) is context only and unused as evidence. No prior natural-state analysis was supplied (`--prior-ns` not used).
- One script, `Scripts/production_history_analysis.py`, regenerates every output. Only this log is hand-written.
- Every series has a role (forcing, target or context). Forcing and target are disjoint (checker C3).
- Flows are non-negative; direction is in `type`. Time is decimal years since 2014-01-01 at 365.25 days per year.

## Steps
1. Discovered inputs: 10 wells (4 producers, 3 injectors, 3 monitors), 38 `.dat` files, JSON, three workbooks, run set-up, grid and well-to-block files.
2. Validated IF97 (99.974 degC at 1.01325 bar, 311.0 degC at 100 bar, h_f and h_g at 5.5 bar) before use.
3. Normalised signs (production negative in `.dat`, positive in JSON), recovered the time reference (2014-01-01, residual 0.0041 yr at most) and compared every series between the two copies: no value differences.
4. Parsed the allocation workbooks (own reader, since no spreadsheet library is installed), checked shares against feed-zone counts, took blocks from the well-to-block file.
5. Closed the field steam balance at the 5.5 bar separator pressure from the run set-up: ratio 0.984 to 1.019, power at 2.3 kg/s per MW.
6. Tested each downhole survey against the transient series and, for ungauged wells, against a trend of the initial-state gauge pressures.
7. Built forcing, targets (sigma, weight, period), summary, roles, enthalpy state, decline fits, 13 figures and the report.
8. Looked at the pressure-history and survey-epoch figures, and read the report against the tables.

## Errors found and fixed
- Validation cut-off was one year late (2023-01-01) because of an off-by-one in the script. Fixed. It is now 2022-01-01 (three years, the 20 % hold-out rounded up).
- The first report said enthalpy was "stable" without the two-standard-error test the skill requires. WELL-2 falls and WELL-9 rises beyond two standard errors; WELL-3 and WELL-10 show no significant trend. Report text now follows the test, and `h_slope_se` was added to the summary.
- The time-reference check picked 365.2425 days per year when the difference was negligible. It now keeps 365.25 unless another is clearly better, so the check agrees with every other table.
- The report presented ungauged-well survey verdicts as gauged matches, and presented reinjection support for the pressure stabilisation as established. Both reworded and tagged.
- Skill text said the epoch match tolerance was 0.5 bar; the script uses 2.5 bar (medium) and 0.5 bar (high). The skill text now matches the script.

## Acceptance output
```
I1  PASS  every input file is covered by the inventory
F1  PASS  all required files exist
F2  PASS  13 figures indexed
F3  PASS  placement ok
S1  PASS  columns ok
S2  PASS  UTF-8, LF, ISO dates
S3  PASS  row order ok
C1  PASS  flows non-negative, types valid
C2  PASS  targets table valid
C3  PASS  forcing and targets disjoint
C4  PASS  single reference date 2013-12-31 (spread 0 d)
C5  PASS  78 calibration, 44 validation rows, split in time
C6  PASS  IF97 verified; enthalpy states reproduced
B1  PASS  steam ratio 0.984-1.019
B2  PASS  mass terms consistent
W1  PASS  weights valid
W2  PASS  epochs consistent and weights vary
R4  PASS  no template text
R1  PASS  6/122 report numbers not found in any table (5%)
R2  PASS  script writes the report
R3  PASS  clean re-run reproduces all outputs
P1  PASS  process log complete
SUMMARY: 0 FAIL, 0 WARN, 22 PASS
```
Command: `python .claude/skills/geothermal-production-history-analysis/scripts/check_history_deliverables.py --outdir Output_PH --inputs Baseline --rerun`. The P1 line is the result of the final run after this log was written. No WARN was raised. The checker's R1 ratio of 5 % unmatched numbers comes from assumption values quoted in prose (such as tolerances), not from data values.

## Departures from the contract
- **Output folder:** `Output_PH/` instead of `Output/`, because `Output/` already holds the natural-state results and the two stages use different file sets. Both script and checker take `--outdir`. The natural-state outputs were not touched.
- **Checker C4** prints 2013-12-31 as the implied reference date. This is the effect of rounding 365.25 days per year on a 2014-01-01 start, with a spread of 0 days. The reference date used is 2014-01-01.

## Defaults chosen that the user can override
- Roles: mass flow and injection are forcing. Producer discharge enthalpy is a target. Generator types are **not confirmed**, so if the simulator imposes enthalpy, the enthalpy targets must be removed.
- Validation: last three years (2022 to 2024).
- Pressure sigma at least 1 bar, enthalpy sigma at least 3 % (5 % for steam-dominated). Base weights 1.0 pressure and 0.7 enthalpy (0.4 steam-dominated). Quality factors HIGH 1.0, MEDIUM 0.8, LOW and "Synthetic" 0.5.
- Transient gauges outside every feed-zone interval (WELL-3, WELL-9) carry a factor of 0.5.
- Injectate temperature uses the initial-state survey pressure at the first feed zone, since no injector transient exists.

## Unclear roles and open questions
- No file had an unrecognised role. The plotting configs hold absolute paths from another machine and are treated as pointers only.
- Source and Comment fields are empty in every series.
- Unresolved surveys (WELL-1, WELL-5, WELL-6, WELL-8, WELL-10) need the survey date or a gauge to decide their epoch.
