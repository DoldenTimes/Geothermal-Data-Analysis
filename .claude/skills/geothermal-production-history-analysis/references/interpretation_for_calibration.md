# Interpretation for calibration

Compute per-well quantities from the final tables so that every output agrees with them. Apply the **[default]** definitions below unless the project defines others. If you prefer another method, add it as an extra column and explain it. Do not replace the default.

## Roles: forcing, target, context
Assign every series exactly one role, with a reason, and write the table (`series_roles.csv`).

**[default] assignment**, to be overridden by the generator types or run set-up in the project:
| Series | Role | Reason |
|---|---|---|
| Production mass flow | forcing | Imposed on the production generators |
| Injection mass flow and enthalpy | forcing | Imposed on the injection generators |
| Feed-zone allocation | forcing | Splits imposed flow between blocks |
| Producer discharge enthalpy | target | The model computes it from feed-zone state. Forcing only if the generator type specifies enthalpy |
| Transient feed-zone pressure | target | Reservoir response |
| Downhole pressure and temperature, during-production epoch | target (snapshot) | Response at that date, feed-zone pressures only |
| Downhole surveys, initial epoch | context for history. Natural-state target or initial-condition check | They describe the start, not the response |
| Downhole survey, unresolved epoch | context | Never a target |
| Field steam flow and power | derived check, target only if the project asks | Follow from forcing and enthalpy (see balance) |
| Wellhead pressure | context | Not reservoir pressure |
| Monitor-well series | target if a time series exists, otherwise context | |

Do not make a target out of a quantity that the model imposes. If the generator types are unknown, say so, apply the default and put the question at the top of the data-issues list. Where a flow series is forcing and its quality is poor (gaps, flags), it is a **forcing data issue** and ranks above target issues, because every target downstream inherits it.

## Per-well history characteristics
For each well (`well_history_summary.csv`):
- Role in the field (producer, injector, monitor), start and end dates, number of points, longest gap, shut-in periods.
- **Cumulative mass** (Mt) and **mean, minimum and maximum flow** (kg/s). Mean flow over the first and last year. Relative change.
- **Enthalpy**: start, end, mean, slope with standard error, state at the start and end (liquid-fed, two-phase, excess enthalpy), equivalent liquid temperature if liquid-fed.
- **Pressure**: first value and date, last value and date, drawdown, first-year rate, last-3-year rate, fitted `P∞` and `τ` with RMS.
- Injectors: injectate enthalpy, temperature and the pressure used, flow range, cumulative mass.
- Survey epoch verdict and confidence.
- Data-quality flag count by type.

## Reservoir response (conceptual, from data alone)
Cover, with each statement tagged `[obs]` or `[interp]` and tied to a table:
- Which producers draw down most and fastest, and whether drawdown scales with production mass, with feed-zone depth, or with distance to injectors.
- Whether pressure is stabilising (recent rate against the first year), and what that implies for connection to recharge or to injection support.
- Enthalpy behaviour per well and what it says about boiling, drying out, cooling or a steam zone.
- Producer–injector interactions that the data can test, and the observation that would decide each.
- How much of the response is common to all wells (a field-wide effect) and how much is local.
- Where the data are silent: wells and quantities with no response data.
Where two explanations fit, say so and name the observation that would decide between them.

## Calibration/validation split **[default]**
Hold out the last 20 % of the history period, rounded to whole years and at least one year (for an 11-year history, hold out 2022 to 2024). Targets are labelled `calibration` or `validation` in a `period` column. Say that the split is a default and how it was chosen. If a snapshot survey is the only constraint at its date, keep it in calibration and note that no independent check exists.

## Uncertainty and weights **[default]**
Provide both a `sigma` (the measurement uncertainty, in the target's unit) and a `weight` in 0 to 1. Calibrators can use whichever suits their tool.

| Target | `sigma` | Base weight |
|---|---|---|
| Transient feed-zone pressure | larger of 1 bar and the RMS of the series about its fitted decline | 1.0 |
| Downhole pressure at a feed zone (during-production epoch) | larger of 1 bar and the survey rounding | 0.8 |
| Downhole pressure elsewhere in the well | not a target | 0 |
| Downhole temperature (during-production epoch) at a feed zone | larger of 5 °C and the survey resolution | 0.5 |
| Downhole temperature elsewhere | not a target | 0 |
| Producer discharge enthalpy, liquid-fed or two-phase | larger of 3 % of the value and the series scatter | 0.7 |
| Producer discharge enthalpy, excess enthalpy or near-dry steam | 5 % of the value | 0.4 |
| Field steam flow or power (if a target) | 3 % | 0.3, because it follows from the per-well targets and would double count |

Multiply the base weight by the **quality factor** and the **confidence factor**:
- **Feed-zone quality** (applies to the feed zone where the measurement sits): highest tag in the dataset 1.0, intermediate 0.8, lowest or non-grade tags 0.5. Report which tags were found and how each was mapped.
- **Confidence** (survey epoch, or series data quality): high 1.0, medium 0.75, low 0.5.
- **Flagged points** (an outlier or a step): weight 0 until resolved, with `weight_reason` saying why.

Justify any departure. Report the sum of weights per quantity and per well, since a well with many points can dominate a fit. If it does, say so and propose the normalised alternative as an extra column.

## Targets table (long format)
One row per target observation. The columns are in `output_contract.md`. The table is the single source for every number quoted in the report.
