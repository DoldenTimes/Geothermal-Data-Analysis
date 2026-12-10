# Production-history data interpretation

History 2014-01-01 to 2025-01-01, time reference 2014-01-01 at 365.25 days per year. Flows are non-negative, with direction in the `type` column. Units: kg/s, kJ/kg, bar, degC, mRL. Source: script-written tables in this output folder.

## 1. Key conclusions for calibration

1. **Field steam closes with the per-well records** [obs]. Computed steam over reported steam ranges 0.984 to 1.019 (mean 1.000) at a separator pressure of 5.5 bar. Power follows steam at 2.3 kg/s per MW. **Action:** use flows and enthalpy as forcing without correction, and keep field steam as a check, not a target.
2. **Pressure has fallen at every producer** [obs]. The largest drawdown is WELL-9 at 19.6 bar, from 89.2 to 69.6 bar. The first-year rate (WELL-9 -11.51, WELL-2 -9.11, WELL-3 -8.21, WELL-10 -1.2 bar/yr) is much larger than the last-3-year rate (WELL-9 -0.6, WELL-2 -0.7, WELL-3 -0.7, WELL-10 -0.5 bar/yr), so pressure is stabilising [interp]. **Action:** the model must reproduce a fast early decline and a slow late one. Weight the first records of each series fully.
3. **Discharge enthalpy trends** [obs]: WELL-2 falling 1.5 kJ/kg per year (beyond two standard errors of 0.2); WELL-3 no significant trend (-0.9 +/- 0.6 kJ/kg per year); WELL-9 rising 1.5 kJ/kg per year (beyond two standard errors of 0.2); WELL-10 no significant trend (-8.7 +/- 10.9 kJ/kg per year). States at the start of history: WELL-2 liquid, WELL-3 liquid, WELL-9 liquid, WELL-10 two_phase. **Action:** target the enthalpy level per well and, where a trend is significant, its direction. A well with two-phase or excess enthalpy needs a steam-bearing feed in the model, and the cause of any trend (boiling, cooling) is not decided by this data [interp].
4. **The downhole surveys describe the initial state despite their 2015 date label** [obs]. Gauged wells WELL-2, WELL-3, WELL-9 match their first transient pressure, not the pressure of their label date. Wells WELL-4, WELL-7 lie on the trend of those initial pressures (medium confidence). Unresolved: WELL-1, WELL-5, WELL-6, WELL-8, WELL-10. **Action:** use the surveys as natural-state checks, not history targets, and have the survey date confirmed with the data owner.
5. **Reinjection returns 0.747 to 0.750 of produced mass** [obs], with net withdrawal 89.5 to 105.0 kg/s. Reinjection probably supports the late stabilisation of pressure [interp]. **Action:** impose reinjection at the stated enthalpy. Condensate reinjection is not recorded, so state it as zero or obtain it.
6. **Targets are split in time** at 2022-01-01 [assumption], leaving 44 validation rows and 78 calibration rows. **Action:** calibrate on the earlier period and report skill on the later one.

## 2. The data

Inventory: `../Additional_Output/input_inventory.csv`. Roles by content; 0 files had no recognised role. Wells: producers WELL-2, WELL-3, WELL-9, WELL-10; injectors WELL-4, WELL-5, WELL-8; monitors WELL-1, WELL-6, WELL-7 (monitor list in the workbook agrees with the wells that have no flow records).

**Conventions found** [obs]: the plain-column files give production flow as negative and the structured files as positive. Injection is positive in both. After sign normalisation the redundant-copy check (18 series) reports: ok, ok (sign normalised). Plain-column time is decimal years since 2014-01-01; residual to the dated records is at most 0.0041 yr (convention difference).

**Provenance** [obs]: every Source and Comment field in the structured data is empty. The only trust labels are the feed-zone quality tags HIGH, LOW, MEDIUM, Synthetic. Mapped to quality factors HIGH=1.0, LOW=0.5, MEDIUM=0.8, Synthetic=0.5; tags that are not HIGH, MEDIUM or LOW count as the lowest grade [assumption].

**Series roles** [assumption]: production and injection flows, injection enthalpy and feed-zone allocation are forcing. Transient pressure and producer discharge enthalpy are targets. The generator types of the model were not confirmed, so this is the default split. See `series_roles.csv`.

Series quality: `../Additional_Output/series_qc.csv` lists 11 outlier flags across 18 series. A flagged target has weight 0 until resolved. Steps are counted but never flagged, because the first-year pressure step is the production response.

## 3. Forcing

| Well | Role | First | Last | Mean flow kg/s | Cum. mass Mt | First-year flow | Last-year flow | Injectate T degC |
|---|---|---|---|---|---|---|---|---|
| WELL-2 | producer | 2014-01-01 | 2024-12-31 | 80.21 | 27.825 | 83.03 | 79.07 |  |
| WELL-3 | producer | 2014-01-01 | 2024-12-31 | 115.61 | 40.085 | 131.22 | 111.68 |  |
| WELL-4 | injector | 2014-01-01 | 2024-12-31 | 95.91 | 33.25 | 102.31 | 94.4 | 78.3 |
| WELL-5 | injector | 2014-01-01 | 2024-12-31 | 95.76 | 33.224 | 100.77 | 94.4 | 77.2 |
| WELL-8 | injector | 2014-01-01 | 2024-12-31 | 95.76 | 33.224 | 100.77 | 94.4 | 77.5 |
| WELL-9 | producer | 2014-01-01 | 2024-12-31 | 184.21 | 63.887 | 191.15 | 180.66 |  |
| WELL-10 | producer | 2019-12-01 | 2024-12-31 | 7.02 | 1.145 | 5.9 | 6.23 |  |

[obs] Table from `well_history_summary.csv`.

Feed-zone allocation comes from the workbooks and is constant in time (one row per well at the start date) [obs]. Check result: no allocation (monitor), ok. Allocation is forcing detail for the model, not a target.

- WELL-4: enthalpy 335.0 kJ/kg at 91.7 bar gives 78.3 degC (flow 89.6-110.0 kg/s) [interp]. Pressure is the initial-state survey at the first feed zone, since no injector transient exists [assumption].
- WELL-5: enthalpy 335.0 kJ/kg at 148.1 bar gives 77.2 degC (flow 89.6-104.2 kg/s) [interp]. Pressure is the initial-state survey at the first feed zone, since no injector transient exists [assumption].
- WELL-8: enthalpy 335.0 kJ/kg at 132.0 bar gives 77.5 degC (flow 89.6-104.2 kg/s) [interp]. Pressure is the initial-state survey at the first feed zone, since no injector transient exists [assumption].

- WELL-10 starts producing on 2019-12-01, after the rest of the field, with 7.02 kg/s mean flow. Its start date is forcing and must be imposed [obs].

## 4. Field balance

Computed steam is the sum of mass flow times steam fraction between h_f = 655.9 and h_g = 2752.3 kJ/kg at 5.5 bar [obs, IF97], with enthalpy interpolated linearly. Steam ratio 0.984 to 1.019; power ratio 0.983 to 1.018. The warning band is 0.97 to 1.03. Leave-one-out mean ratios in `balance_leave_one_out.csv` range 0.6744 to 0.9608, which shows that every producer is needed for closure [obs].

![H3 field balance](figures/field_balance.png)

*Figure H3: production, injection, reinjection fraction and steam closure, whole history [obs and derived].*

## 5. Survey epochs

| Well | Label | Gauge elev mRL | Survey P bar | Nearest transient date | Transient P bar | Diff bar | Verdict | Confidence |
|---|---|---|---|---|---|---|---|---|
| WELL-1 | 2015-07-29 |  |  |  |  |  | unresolved | low |
| WELL-2 | 2015-07-29 | -750.0 | 98.2 | 2014-01-01 | 98.3 | -0.1 | initial | high |
| WELL-3 | 2015-07-29 | -550.0 | 80.7 | 2014-01-01 | 80.8 | -0.1 | initial | high |
| WELL-4 | 2015-07-29 | -655.0 | 91.7 |  | 89.15 | 2.55 | initial | medium |
| WELL-5 | 2015-07-29 |  |  |  |  |  | unresolved | low |
| WELL-6 | 2015-07-29 |  |  |  |  |  | unresolved | low |
| WELL-7 | 2015-07-29 | -630.0 | 86.0 |  | 87.01 | -1.01 | initial | medium |
| WELL-8 | 2015-07-29 |  |  |  |  |  | unresolved | low |
| WELL-9 | 2015-07-29 | -675.0 | 91.25 | 2014-01-01 | 89.2 | 2.05 | initial | medium |
| WELL-10 | 2015-07-29 | -250.0 | 56.7 | 2020-01-01 | 48.7 | 8.0 | unresolved | low |

[obs] Pressure at the gauge elevation matches the first transient value within 2.5 bar for the gauged wells that began producing with the field, so those surveys describe the initial state whatever their label. Ungauged wells are tested against a trend through those initial pressures, with confidence capped at medium, and only inside the elevation range of the trend points [obs]. A late-start well has no pre-production transient, so its survey stays unresolved [interp].

![H6 survey epoch](figures/survey_epoch.png)

*Figure H6: survey pressure against each gauged well's transient series [obs].*

## 6. Reservoir response

| Well | Gauge elev mRL | At feed zone | P first bar | P last bar | Drawdown bar | First-year rate | Last-3-yr rate | P_inf bar | tau yr | RMS bar | h first | h last | State first | State last |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| WELL-2 | -750.0 | yes | 98.3 | 80.6 | 17.7 | -9.11 | -0.7 | 82.07 | 1.86 | 1.0 | 1301.6 | 1286.6 | liquid | liquid |
| WELL-3 | -550.0 | no | 80.8 | 63.9 | 16.9 | -8.21 | -0.7 | 65.27 | 2.07 | 0.95 | 1087.9 | 1065.9 | liquid | liquid |
| WELL-9 | -675.0 | no | 89.2 | 69.6 | 19.6 | -11.51 | -0.6 | 71.26 | 1.36 | 1.09 | 929.6 | 938.0 | liquid | liquid |
| WELL-10 | -250.0 | yes | 48.7 | 44.8 | 3.9 | -1.2 | -0.5 | 43.25 | 4.08 | 0.05 | 2680.9 | 2643.6 | two_phase | two_phase |

[obs] values; the exponential fit is [interp].

![H4 pressure history](figures/pressure_history.png)

*Figure H4: transient pressure with fitted decline; validation period shaded [obs and interp].*

![H5 enthalpy state](figures/enthalpy_state.png)

*Figure H5: discharge enthalpy against saturation enthalpies at reservoir pressure [obs, IF97].*

[obs] The transient gauge of WELL-3, WELL-9 sits outside every feed-zone interval (more than 10.0 m). Pressure there is not strictly formation pressure, so those targets carry a factor of 0.5 [assumption]. See section 8.

[interp] A common early decline followed by stabilisation in every producer points to a connected reservoir with a field-wide pressure response, supported by reinjection. Interference between specific wells cannot be tested, because each well's gauge records only annual values and no rate-change test is available. Candidate explanations for the stabilisation are recharge from outside the field and reinjection support. A tracer or chemistry record would separate them.

![H7 response model](figures/response_model.png)

*Figure H7: drawdown by producer; dashed arrows are inferred and untested [interp].*

## 7. Recommended calibration set-up

- **Forcing:** `PH_forcing_rates.csv` (flow, injectate enthalpy and temperature) and `feedzone_allocation.csv` (constant shares).
- **Targets:** `PH_calibration_targets.csv` (transient pressure and producer discharge enthalpy) with `sigma` and `weight`. Weights are base times feed-zone quality times confidence; rules are in `parameters.csv` and in each row's `weight_reason`.
- **Split:** calibration before 2022-01-01, validation from then on [assumption].
- **Not targets:** field steam and power (they follow from forcing and enthalpy), surveys (initial state or unresolved), wellhead pressure (not provided).
- **Weight totals:** P_transient 24.0, h_discharge 42.8.

## 8. Data quality issues and open questions, ranked by effect on calibration

1. **Generator types and forcing/target split unconfirmed.** The default role table assumes mass flow and injection are imposed and producer enthalpy is computed. If the production generators impose enthalpy, producer enthalpy is forcing and its targets must be dropped.
2. **Gauge elevation outside feed zones** at WELL-3, WELL-9. Ask whether the transient series is a computed feed-zone value or a true gauge, and at which datum.
3. **Survey date labels** all read the same date but match initial-state pressure. Confirm the survey dates with the data owner. Unresolved: WELL-1, WELL-5, WELL-6, WELL-8, WELL-10.
4. **Constant allocation.** Only the start-date allocation is given. If allocation changed during production, the targets inherit the error.
5. **No chemistry, tracer or wellhead pressure data.** Injection breakthrough and wellbore effects cannot be tested.
6. **Empty Source and Comment fields** in every series. Provenance is unknown beyond the file origin.

## 9. Output file index

- `PH_calibration_targets.csv`
- `PH_forcing_rates.csv`
- `feedzone_allocation.csv`
- `well_history_summary.csv`
- `field_balance.csv`
- `series_roles.csv`
- `figures_index.csv`
- `figures/field_overview.png`: Well positions by role with mapped features [obs]
- `figures/rates_WELL-2.png`: WELL-2 mass flow and enthalpy through time [obs]
- `figures/rates_WELL-3.png`: WELL-3 mass flow and enthalpy through time [obs]
- `figures/rates_WELL-9.png`: WELL-9 mass flow and enthalpy through time [obs]
- `figures/rates_WELL-10.png`: WELL-10 mass flow and enthalpy through time [obs]
- `figures/rates_WELL-4.png`: WELL-4 mass flow and enthalpy through time [obs]
- `figures/rates_WELL-5.png`: WELL-5 mass flow and enthalpy through time [obs]
- `figures/rates_WELL-8.png`: WELL-8 mass flow and enthalpy through time [obs]
- `figures/field_balance.png`: Production, injection, net, reinjection fraction, steam closure [mixed]
- `figures/pressure_history.png`: Transient pressure by producer with fitted decline [mixed]
- `figures/enthalpy_state.png`: Discharge enthalpy against saturation enthalpies [mixed]
- `figures/survey_epoch.png`: Survey epoch test per gauged well [obs]
- `figures/response_model.png`: Drawdown by producer and untested injector links [interp]
- Supporting tables in `../Additional_Output/`: input inventory, series QC, time reference, redundant copies, survey epochs, enthalpy state, injection temperature, decline fits, allocation check, status table, leave-one-out, parameters.
