# Reporting and verification

## Report structure **[default]**
1. Key conclusions for calibration: numbered, each naming its supporting observation and ending with an **Action:** line.
2. The data: inventory, how it was checked, provenance labels, per-well natural-state verdict and reasoning.
3. Temperature structure: well-by-well table and figures.
4. Pressure structure: table at common elevations, hydrostatic results by band, pressure figures.
5. Conceptual model: figure plus a numbered table giving each element's supporting observation and claim type.
6. Recommended calibration set-up: targets, weights, where heat and mass enter and leave, permeability structure the data imply, boundary requirements.
7. Data quality issues and open questions, ranked by effect on calibration.
8. Output file index.

## Report hygiene
- Tag every claim with exactly one of `[obs]`, `[interp]`, `[assumption]`, `[reference model]`.
- Embed figures with relative links and captions stating what is shown, the elevation or section line, and the claim type.
- No unfilled template text or `nan`.
- Every number comes from an output table written by the script. A value in the text must match its table, including categorical values like regime.
- State each assumed parameter, its value and its source.

## Verification
- **Checker.** If the project provides an acceptance check, run it after the final run. Do not finish with any FAIL; fix the cause in the analysis script, never in the checker. Explain every WARN in the log.
- **Geometry self-check.** Compare each geometric value with its source and record the result: model surface against the grid surface section, blocks against any well-to-block mapping, layer centres against the layer section, wellhead elevation against the first track point.
- **Look at every figure** against the figure checklists.
- **Independent review.** Re-read each key conclusion and each data issue against the tables and try to disprove it. Record what you changed.
- **Clean re-run** reproduces every table and the report.

## Process log
Hand-written, in the supporting area. Contents:
- the user's prompt, verbatim;
- a summary of the rules as applied;
- every step taken, including errors found and how they were fixed;
- the full acceptance output, with an explanation of each WARN;
- any departure from instructions, with the reason;
- any role you could not fill or file whose role was unclear.
