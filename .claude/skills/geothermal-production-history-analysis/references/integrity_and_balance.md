# Integrity, time, balance and survey epoch

## Series integrity checks
For every series (well, quantity), compute and report in `series_qc.csv`: first and last date, number of points, median step, longest gap, minimum, maximum, count of zeros and negatives (after sign normalisation), and count of outliers.

- **Time.** Dates strictly increasing; no duplicates; within the declared history period. Report gaps longer than 2 times the median step.
- **Sign.** After normalisation, production flow is positive-out and injection flow is positive-in. Any sign change inside a series is a flag. Record the source sign of each file.
- **Zero versus missing.** A zero flow is shut-in. A missing date is unknown. Never fill gaps with zero or interpolate them silently. A well's status over time (producing, shut, injecting) is a table, derived from flows and written out.
- **Outliers [default].** Flag points more than 5 median absolute deviations from a centred 5-point running median. Flag, never delete. A flagged point is excluded from targets only if the log gives a reason.
- **Steps.** A step in flow or enthalpy larger than 3 times the local scatter is a possible operational change, re-completion, calibration change or logging error. List each with date, size and whether other wells show the same date.
- **Units.** Enthalpy outside 100 to 3300 kJ/kg, mass flow above ten times the well's median, or pressure outside 0.5 to 400 bar suggests a unit error. Check before interpreting.
- **Start and end.** State when each well first and last has data. A well whose record starts well after the field's (a late-start producer) needs its start date stated explicitly as forcing. Do not assume pre-start zero flow unless the record or the operator says so.
- **Redundant copies.** Compare the structured and plain-column copies of every series point by point, after time and sign normalisation, with tolerances: values exact to 0.05 of the last printed digit, time within 0.01 year. Report the maximum difference per series. Any value difference is a finding.
- **Cadence.** Record each series' cadence. Where a balance or derived quantity needs two series at one date, use linear interpolation between neighbours for enthalpy and pressure (slow variables) and hold-previous for flow rates stated as step values. State the rule used.

## Time reference
Recover the reference date and the year-length convention used by plain-column files by matching decimal years to the dated records. Report the best convention (for example 365.25 days per year, or whole months at 1/12 year) and the residual. A residual under 0.01 year (about 4 days) is a convention difference. Larger residuals mean the reference date is wrong. Record the choice in `time_reference_check.csv`. The structured dates are the authority wherever both exist.

## Feed-zone allocation
- Each well's allocation rows sum to 1 within 0.005. The number of columns equals the number of feed zones in the well design (match shallowest first to deepest). Report mismatches.
- Allocation by date: list the dates. A single row means constant allocation, to be stated. Dates later than the history end or earlier than the first flow are flags.
- Feed-zone elevations in the allocation come from the well design. Take the block of each feed zone from the well-to-block file (geometry authority). If your own search disagrees, find out why first and suspect your own code.
- Allocation is forcing detail for the model. Do not use it as a target.

## Field mass and energy balance
Purpose: confirm that field totals follow from per-well records, so that either can be trusted as a target or forcing.

1. **Steam closure [default].** For each date, per producing well: steam fraction `x = (h − h_f(Psep)) / (h_g(Psep) − h_f(Psep))`, clipped to 0 to 1, using IF97 at the separator pressure from the run set-up (state it and its source). Field steam `= Σ m·x`. Compare with the reported total steam flow. Report the ratio per date, with its mean, minimum and maximum, in `field_balance.csv`. Mass `m` is production positive-out. Wells with no enthalpy on a date use the interpolated enthalpy.
2. **Power closure.** If a steam-to-power factor is given, power `= steam / factor`. Compare with the reported power. If none is given, report the implied factor (steam/power) and its variation, and treat it as an assumption.
3. **Tolerance [default].** The ratio must stay within 0.97 to 1.03, a band wide enough for linear interpolation of semi-annual enthalpy. Outside that, report the dates and the wells that move the ratio most (leave-one-out). The balance is a **check**, not a target, unless the project says otherwise. A persistent offset means a missing producer, a wrong separator pressure or a hidden convention.
4. **Net withdrawal.** Production mass, injection mass and net (production minus injection) per year, in Mt, in `field_balance.csv`. Report the reinjection fraction per year and when it changes. Reinjection of condensate or other fluids not in the records is an open question.
5. **Energy.** Report heat withdrawn `Σ m·h` and injected `Σ m·h`, per year, and state the enthalpy datum (IF97 reference state).

## Do the surveys represent the production period?
A downhole survey is a snapshot labelled with a date. Its label is a claim. Decide from the data which state it represents.

1. **Epoch test.** For each well with a transient pressure series, interpolate the survey pressure to the transient gauge elevation. Compare with every transient value. The state is the date whose transient value matches within **[default]** 2.5 bar, with confidence high within 0.5 bar and medium otherwise.
   - Matches the first transient value, **and that value is pre-production** (the series starts on or before the field's first production, and the well's first flow): the survey represents the **initial (pre-production) state**, whatever date it carries. A series that starts after production began (a late-start well) has no pre-production value, so a match to its first value is only an at-date match, and the survey is **unresolved** for the initial state unless another well or the natural-state analysis supports it. Report how far the survey sits from that first value and in which direction (a survey above a later, drawn-down value is consistent with a pre-production state but is not proof).
   - Matches a later value: it represents the state at that date. Check it against the label.
   - Matches nothing: it is **unresolved**, with a data question.
2. **The comparison decides, not the date label.** A survey dated well into production that matches the first transient value is natural-state data carrying a wrong or reused date. Report the conflict as a data question and use the comparison for the verdict.
3. **Report** per well: survey date label, gauge elevation, survey pressure at gauge, the nearest transient date and value, the difference, and the verdict (initial, at-date, unresolved) with confidence. Where no transient series exists (monitor wells, injectors), use feed-zone pressures against the epoch of gauge-verified wells and cap confidence at medium. Note that a systematic offset across wells is evidence about the survey epoch.
4. **Temperature surveys** share the label of their pressure survey. Their epoch is inherited from the pressure verdict, and confidence is capped one level lower. Injectors with cooling signatures (isothermal sections near the injectate temperature) are disturbed whatever the pressure says.
5. **Consequence.** Initial-state surveys are natural-state or initial-condition data, to be cross-checked against the natural-state targets and used for the start of the history. During-production surveys are history targets at their epoch. Never use an unresolved survey as a target.
6. **Mismatch with the natural-state stage.** If a prior natural-state analysis exists, compare its verdict and confidence for the same survey. Differences are findings.

Use one verdict and one confidence per survey everywhere.
