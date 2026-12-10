# Reporting and verification

## Report structure **[default]**
1. Key conclusions for calibration: numbered, each naming its supporting observation and ending with an **Action:** line.
2. The data: inventory, how it was checked, provenance labels, conventions (time, sign, units), series roles.
3. Forcing: production and injection by well, allocation, status, quality flags, and the forcing data issues that would propagate into every target.
4. Field balance: mass, energy, steam and power closure, reinjection fraction, net withdrawal.
5. Survey epochs: per-survey verdict and reasoning, and how each is used.
6. Reservoir response: pressure decline, enthalpy state and trend, injection effects, interference, by well and for the field.
7. Recommended calibration set-up: targets, sigma, weights, calibration/validation split, which series are forcing, what the model must represent (connections, recharge, steam zone) according to the data.
8. Data quality issues and open questions, ranked by effect on calibration (forcing issues first).
9. Output file index.

## Report hygiene
- Tag every claim with exactly one of `[obs]`, `[interp]`, `[assumption]`, `[reference model]`.
- Embed figures with relative links and captions stating what is shown, the wells and period, and the claim type.
- No unfilled template text or `nan`.
- Every number comes from an output table written by the script. A value in the text must match its table, including categorical values like enthalpy state and survey verdict.
- State each assumed parameter, its value and its source (for example separator pressure, steam-to-power factor, year length, the default forcing/target split).
- Give the conventions once near the top: sign, units, time reference.

## Verification
- **Checker.** If the project provides an acceptance check, run it after the final run. Do not finish with any FAIL. Fix the cause in the analysis script, never in the checker. Explain every WARN in the log.
- **Conventions self-check.** Confirm sign normalisation (no negative flow in any output), the time reference (one date in every table), and unit labels.
- **Forcing and target self-check.** List every series that appears in both the forcing and the target table. There should be none.
- **Reconciliation.** Recompute the field steam from the forcing table alone and compare with `field_balance.csv`.
- **Geometry self-check.** Compare each feed-zone block with the well-to-block file and each feed-zone elevation with the well design.
- **Look at every figure** against the style checklist.
- **Independent review.** Re-read each key conclusion and each data issue against the tables and try to disprove it. Try an alternative explanation for each response interpretation and name the observation that would decide. Record what you changed.
- **Clean re-run** reproduces every table and the report.

## Process log
Hand-written, in the supporting area. Contents:
- the user's prompt, verbatim;
- a summary of the rules as applied;
- every step taken, including errors found and how they were fixed;
- the full acceptance output, with an explanation of each WARN;
- any departure from instructions, with the reason;
- the default choices made (roles, split, weights) and who could override them;
- any role you could not fill or file whose role was unclear.
