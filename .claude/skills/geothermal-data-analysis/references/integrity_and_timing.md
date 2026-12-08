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
3. **Injectors.** An injection-affected survey often shows an isothermal section near the injectate temperature; derive that temperature from the injectate enthalpy and say how. A profile colder than the injectate, with no such section, argues against injection effects. If the formation is hotter than the injectate, cooling could be hidden, so reduce confidence.
4. **Wells without a gauge.** Compare feed-zone pressures with the pressure trend of gauge-verified wells at the same elevations.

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
