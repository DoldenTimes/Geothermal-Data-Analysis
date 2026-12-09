# Integrity and natural-state timing

## Integrity checks
- Every survey point and feed zone lies within the well track.
- Every feed zone lies within the slotted or open interval.
- Casing and liner design is consistent with the track.
- Wellhead elevation agrees with the first track point.
- Block assignments from your own geometry search agree with any provided well-to-block mapping. If they disagree, find out why before using either, and treat your own code as suspect first.
- Redundant data copies agree (see discovery).

## Do the surveys represent the natural state?
Surveys are only usable as natural-state targets if taken before the reservoir was disturbed.

1. **Gauge test.** For each well with a pressure gauge, interpolate the survey pressure to the gauge elevation and compare with the first transient value. Note when each gauge series starts relative to the well's own first production or injection and relative to first production anywhere in the field.
2. **The gauge comparison decides, not the date label.** If a survey matches a pre-production gauge reading within the reading precision, it represents the natural state whatever date it carries. A conflicting date label is a data question to report, not a reason to downgrade.
3. **Injectors.** Injection shows as warming, or as an isothermal section near the injectate temperature, where injectate enters the formation.
   - **Injectate temperature.** For each injector, take the injectate enthalpy from its flow record. Convert it to temperature with IF97 Region 1 at the pressure of the injection zone, and report each well's temperature with the enthalpy and pressure used. Do not use one field-wide value unless the wells' values agree within the conversion uncertainty, and say so if you do.
   - **Test level [default].** Apply the test at the injector's feed zones. If injectate may enter elsewhere (a long open interval, a feed-zone record that is incomplete), widen the test to the open interval and state why. Report the temperature used at each tested interval.
   - **Classification.** Compare formation temperature with injectate temperature at the test level.
     - *Colder, with no isothermal section near the injectate temperature:* no injection signature. This argues for natural state.
     - *Hotter:* cooling could be hidden, so confidence is low.
     - *Indistinguishable within the combined uncertainty (state it):* indeterminate, so confidence is low.
   - **Uncertainty [default].** Use 2 °C as the combined uncertainty unless the data give a better value. The reason is that it covers the enthalpy-to-temperature conversion plus survey temperature resolution. State the value used and why.
   - Record the test level, the formation and injectate temperatures, and the class in the verdict table.
4. **Wells without a gauge.** Compare feed-zone pressures with the pressure trend of gauge-verified wells at the same elevations.

**Pressure trend.** Build one trend and reuse it for every well.
- **Data.** Use feed-zone pressures of gauge-verified wells. Do not use other wellbore survey points to build it.
- **Form.** Fit pressure against elevation with the simplest form (linear, then quadratic) that leaves residuals within the pressure reading precision. State the form, the points used and the RMS residual, since the RMS sets the tolerance below. If no form fits within precision, use the best fit and say so.
- **Range.** Evaluate the trend only within the elevation range of the fitted points. Outside it, report "no trend" rather than an extrapolated residual.
- **Too few points.** If there are fewer than two verified feed-zone points, no trend exists. Say so, and ungauged wells cannot reach confidence medium by the trend route.
- **Residuals.** Verdicts use feed-zone residuals only, taken at each feed zone's mid-elevation. Residuals at other points may be shown for context. They never enter a verdict.

### Verdict rubric **[default]** (first matching row wins)
| Evidence | Verdict | Confidence |
|---|---|---|
| Survey matches a pre-production gauge reading within precision | natural state | high |
| Injector whose formation is hotter than injectate | probably natural state at best | low |
| Gauge misses by more than precision, but feed-zone pressures lie on the verified trend within tolerance | probably natural state | medium (log the miss as a data question) |
| No pre-production gauge reading, and feed-zone pressures lie on the verified trend within tolerance | probably natural state | medium |
| Feed-zone pressures off trend beyond tolerance, or a signature of injection or production | possibly disturbed | low |

**Tolerance [default]:** 3 bar, or twice the RMS residual of the gauge-verified feed zones about their trend, whichever is larger. State the value used and the reason for each well's verdict.

Use one verdict and one confidence per well everywhere. Carry confidence into weights. If every well has the same confidence, the factor changes no relative weight, and you must say so and justify it.
