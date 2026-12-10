---
name: geothermal-production-history-analysis
description: Analyse geothermal production and injection history (mass flow, enthalpy, transient and downhole pressure, temperature surveys taken during operation, field steam and power totals, feed-zone allocation, monitor wells) to quality-check the records, separate model forcing from calibration targets, interpret the reservoir response and produce history-match targets, weights, a calibration/validation split, figures and a report. Use for any request to interpret, quality-check or summarise production or injection records, build production-history calibration data, check mass and energy balance, interpret enthalpy or pressure decline, test whether surveys fall before or during production, or prepare data for the history-matching stage of a reservoir model. Works with whatever file layout and formats the project provides. For pre-production natural-state interpretation use geothermal-data-analysis instead.
---

# Geothermal production-history analysis for model calibration

This skill carries the *method* for the history-matching stage: what to check in operating records, how to separate what drives the model from what the model must reproduce, how to read the reservoir's response, and how to report so a reservoir engineer or another agent can act on it. It says nothing fixed about file names, folder layout, column names or formats. Those come from the project and are discovered from the data. It is the sibling of `geothermal-data-analysis` (natural state). It shares that skill's evidence rules and consumes its output.

## Precedence
1. The user's request and project instructions (a CLAUDE.md, a spec, a template, a checker script) decide file locations, names, columns, formats, thresholds and figure layouts. Follow them exactly.
2. Where they are silent, use the defaults in `references/`. Defaults are marked **[default]** so they can be overridden and the override recorded.
3. If project instructions conflict with this skill, follow the project and note the departure in the log.
4. A project contract replaces `references/output_contract.md`, but never the evidence rules in Principles.

## Principles
- **Data versus reference.** Measurements, operating records and well design are evidence. A reference or starting model (rock properties, boundary conditions, simulated or reference results, natural-state initial conditions) is context only and is never evidence. Label it as reference model wherever it appears. Results of an earlier natural-state *analysis* are derived evidence: cite them and keep their confidence.
- **Forcing is not a target.** Every series is assigned exactly one role: `forcing` (imposed on the model, so the model reproduces it by construction), `target` (the model must reproduce it), or `context`. Matching a forcing series proves nothing, and imposing a target hides misfit. Record the role and the reason for each series.
- **Discover, don't assume.** Do not assume which wells, dates, units, signs or files exist. Inventory first and identify files by content as well as by name.
- **Check before interpreting.** A step, spike, sign flip, unit jump or gap is first a possible datum, unit, sign, parsing, time-reference or logging error. Report what you found when you checked.
- **Time is a datum.** Establish the time reference, calendar convention and sampling of every series before combining sources. Dates labelling a survey are claims to test against the data, not facts.
- **The well disturbs what it measures.** Flowing wellhead values are mixtures from all feed zones and are changed by the wellbore. Downhole pressure is formation pressure only at feed zones. Enthalpy at the surface is a mixture, not a feed-zone state.
- **Say how strong each claim is.** Separate observation, interpretation, assumption and reference-model content. Never state an assumed parameter without its value and source.
- **Every claim should end in an action** for the calibrator: a target, a weight, a forcing correction, a structure the model needs, or a data problem to resolve.
- **Reproducible.** Generate every deliverable from one script run from a clean state, and write numbers into reports from the tables, not by hand.
- **Look at what you produce.** Open every figure and check it renders, is readable and has labels on the right objects.

## Workflow
0. **Set the contract.** Establish from the request and project files: where inputs live and which are read-only; where outputs go; required deliverables and schemas; any checker; the audience; the simulator the targets feed and its time conventions; the history period; and scope (history only, with natural state as input). If something that changes the work is unclear, ask. Otherwise choose a sensible default and record it. If no project contract exists, adopt `references/output_contract.md` and record that you did.
1. **Discover and inventory** (`references/discovery_and_inputs.md`). Find every input, assign each a role, flag unclear ones, and confirm that your assumed formats match the files (`references/known_formats.md` lists formats seen before, as hypotheses).
2. **Series integrity, time and balance** (`references/integrity_and_balance.md`). Time reference, signs and units, gaps and outliers, redundant copies, feed-zone allocation, and field mass and energy closure.
3. **Survey epoch** (`references/integrity_and_balance.md`). Decide, per downhole survey, whether it represents pre-production or during-production conditions, by comparing with transient pressure, whatever its date label says.
4. **Physics and thermodynamics** (`references/physics_and_thermo.md`). Flowing-enthalpy state with a validated steam-table implementation, injectate temperature, pressure-decline and drawdown analysis, wellbore versus reservoir effects.
5. **Interpretation** (`references/interpretation_for_calibration.md`). Role assignment, per-well history characteristics, reservoir response and what it implies for the model, targets, uncertainties, weights and the calibration/validation split.
6. **Deliver** (`references/deliverables_and_figures.md`). Tables, figures and a report in whatever structure the contract requires, produced by a script.
7. **Verify and log** (`references/reporting_and_verification.md`). Run the project's checker, or `scripts/check_history_deliverables.py` if the default contract is in use, try to disprove your conclusions, and keep a process log.

## Done means
- Every input accounted for; unclear roles recorded.
- Every series has a role (forcing, target or context) with a reason, used consistently everywhere.
- Every survey has an epoch verdict and confidence.
- Sign, unit and time conventions stated once and applied in every table.
- Field totals reconcile with per-well records, or the gap is explained and quantified.
- Report numbers trace to script-written tables; no template or NaN text.
- Figures inspected; any checker passes, with warnings explained.
- Log records the request, the steps, errors found and fixed, and departures from instructions.
