# Deliverables and figures

## Structure comes from the contract
Use the folders, file names, column lists and formats the project specifies. If none are specified, propose a simple layout and record it:
- one area for what the calibrator needs (report, targets, forcing, summary tables, standard figures, an index of them);
- one area for everything else (inventory, checks, intermediate tables, extra figures, console log, process log).

If a location is unclear, put the file in the supporting area. Write nothing loose at the top of the output folder.

## Minimum content, whatever the schema
| Deliverable | Must hold |
|---|---|
| Report | Conclusions with actions, data and provenance, the forcing set, the target set, response interpretation, balance, calibration set-up, data issues ranked by impact, file index |
| Targets table | One row per observation: well, quantity, date, value, unit, uncertainty, feed-zone and block, role, period, epoch, confidence, quality flag, weight and its reason |
| Forcing table | Production and injection flow and enthalpy by date and well, with the sign and unit convention stated and quality flags |
| Feed-zone allocation | Share per feed zone by date, with block and elevation |
| Well history summary | The characteristics in `interpretation_for_calibration.md` |
| Field balance | Mass, energy and steam closure by date |
| Roles | Every series with its role and the reason |
| Checks | Series QC, time reference, redundant copies, survey epoch, enthalpy state, injection temperature, pressure-decline fits, allocation |
| Figures | Standard set below, plus an index stating what each shows and its claim type |
| Process log | Request verbatim, rules applied, steps, errors and fixes, acceptance output, departures |

Fixed row order helps comparison between runs: wells in the order of the well list, then by date. Write text outputs as UTF-8 with `\n` line endings. Use ISO dates and 1-based indices. Avoid timestamps except one in the report header.

## One script
A single script run from the project root should recreate every deliverable, including the report, inventory and every figure. The process log is the only hand-written output.

## Standard figure set **[default]**
| Figure | Purpose |
|---|---|
| Field overview | Plan with wells coloured by role, producing and injecting feed-zone blocks, faults and water, section lines if used |
| Rates per well | Two stacked panels, mass flow above, enthalpy below, one shared time axis. Shut-in spans shaded, flagged points circled, the calibration/validation boundary dashed |
| Field balance | Production, injection and net flow in one panel, reinjection fraction in a second, computed against reported steam in a third, with the tolerance band |
| Pressure history | One panel per well or all wells on a shared axis, observations as markers, fitted decline as a line, drawdown annotated, validation period shaded |
| Enthalpy state | Enthalpy against time per well, with the saturated-liquid and saturated-vapour curves at the transient pressure of that well, state regions labelled |
| Survey epoch | Transient series per gauged well, survey pressure at the gauge elevation drawn as a horizontal marker at the label date and a second marker at the matched epoch, with the precision band |
| Response model | Plan of the field with numbered, keyed elements. Observed links solid, inferred links dashed, a legend with the supporting table row |

## House style
- One base layer for plan views: grid extent (dashed), faults (black, named), water (blue), wellheads, tracks. Equal aspect, scale bar, easting and northing.
- One colour per well, in list order, used everywhere. Role is shown by marker (producer filled circle, injector triangle, monitor open square), not by colour.
- One time axis across all time-series figures of one family, from the history start to the history end rounded outward to whole years. Tick every year.
- Fixed units on shared axes. Production and injection are both plotted positive, distinguished by sign of direction in the legend, and never as a signed series.
- Data are markers, derived curves are lines. Never draw a line through data without the points. Gaps stay gaps (break the line).
- Observed and interpretive elements look different (solid against dashed or outlined). Reference-model content appears only in separate figures titled "[reference model]".
- Calibration and validation periods are always marked the same way (validation shaded light grey).
- Legends outside the data area, labels on their wells without overlap, at least 150 dpi, titles stating what, which wells and which period, with units.
- Use a colour-blind-safe palette. If the `dataviz` skill is available, follow it for palettes and accessibility.

## Companion figures
Anything that fills time or space between observations (smoothed rates, interpolated maps) goes in the supporting area only, titled "[interpolated, not data]", with the observations overlaid. It is never a target and never the sole support for a claim.
