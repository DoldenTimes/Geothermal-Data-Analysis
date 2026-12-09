---
name: geothermal-data-analysis
description: Analyse geothermal well and field data (temperature and pressure surveys, feed zones, transient gauges, well tracks, model grids, surface mapping) to interpret the natural state and produce calibration targets, weights, figures and a report. Use for any request to interpret, quality-check or summarise geothermal well data, test whether surveys represent pre-production conditions, derive boiling margins or hydrostatic checks, build a conceptual model from data, or prepare data for reservoir model calibration. Works with whatever file layout and formats the project provides.
---

# Geothermal data analysis for model calibration

This skill carries the *method*: what to check, in what order, how to read the physics, and how to report so a reservoir engineer or another agent can act on it. It deliberately says nothing fixed about file names, folder layout, column names or file formats. Those come from the project and are discovered from the data.

## Precedence
1. The user's request and any project instructions (a CLAUDE.md, a spec, a template, a checker script) decide file locations, names, columns, formats, thresholds and figure layouts. Follow them exactly.
2. Where they are silent, use the defaults in `references/`. Defaults are marked **[default]** so they can be overridden and recorded as such.
3. If project instructions conflict with this skill, follow the project and note the departure in the log.
4. A project contract replaces `references/output_contract.md`, but never the evidence rules in Principles.

## Principles
- **Data versus reference.** Measurements, well design and mapped features are evidence. Reference or starting-model content (rock properties, boundary conditions, simulated results) is context only and never evidence. Label it as reference model wherever it appears.
- **Discover, don't assume.** Do not assume which wells, dates, values or files exist. Inventory first, and identify files by content as well as by name.
- **Check before interpreting.** Anything that looks anomalous (steep gradients, impossible pressures, geometry mismatches) is first a possible datum, unit, parsing, wellbore or code error. Report what you found when you checked.
- **The well disturbs what it measures.** Pressure is formation pressure only at feed zones, and open-hole temperature can be distorted by internal flow.
- **Say how strong each claim is.** Separate observation, interpretation, assumption and reference-model content. Never state an assumed parameter without its value and source.
- **Every claim should end in an action** for the calibrator: a target, a weight, a structure the model needs, or a data problem to resolve.
- **Reproducible.** Generate every deliverable from one script run from a clean state, and write numbers into reports from the tables, not by hand.
- **Look at what you produce.** Open every figure and check it renders, is readable and has labels on the right objects.

## Workflow
0. **Set the contract.** Before analysing, establish from the request and project files: where inputs live and which are read-only; where outputs go; required deliverables and schemas; any checker or acceptance test to run; the audience; and scope (natural state only unless told otherwise). If something that changes the work is unclear, ask. Otherwise choose a sensible default and record it. If no project contract exists, adopt `references/output_contract.md` and record that you did.
1. **Discover and inventory** (`references/discovery_and_inputs.md`). Find every input, assign each a role, flag unclear ones, and confirm that your assumed formats match the files (`references/known_formats.md` lists formats seen before, as hypotheses).
2. **Integrity and cross-checks** (`references/integrity_and_timing.md`). Compare redundant sources, check geometry and design consistency.
3. **Natural-state representativeness** (`references/integrity_and_timing.md`). Decide, per well, whether each survey represents pre-production conditions, with a verdict and confidence.
4. **Physics and thermodynamics** (`references/wellbore_physics_and_thermo.md`). Read profiles correctly, use a validated steam-table implementation, test hydrostatics and boiling margins.
5. **Interpretation** (`references/interpretation_for_calibration.md`). Per-well characteristics, lateral structure, regimes, conceptual model, targets and weights.
6. **Deliver** (`references/deliverables_and_figures.md`). Tables, figures and a report in whatever structure the contract requires, produced by a script.
7. **Verify and log** (`references/reporting_and_verification.md`). Run the project's checker, or `scripts/check_deliverables.py` if the default contract is in use, self-check geometry, try to disprove your conclusions, and keep a process log.

## Done means
- Every input accounted for; unclear roles recorded.
- Each well has a verdict and confidence, used consistently everywhere.
- Report numbers trace to script-written tables; no template or NaN text.
- Figures inspected; any checker passes, with warnings explained.
- Log records the request, the steps, errors found and fixed, and departures from instructions.
