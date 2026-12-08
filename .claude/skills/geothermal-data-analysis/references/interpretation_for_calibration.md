# Interpretation for calibration

Compute per-well quantities from the final targets table so that every output agrees with it. Apply the **[default]** definitions below unless the project defines others. If you prefer another method, add it as an extra column and explain it; do not replace the default.

## Shared definitions **[default]**
- **Liquid-filled point:** P at least 1.5 bar and boiling margin at least 0. Points above critical pressure count as liquid-filled.
- **Fits:** ordinary least squares of T (or P) against elevation. Gradients are positive when temperature rises with depth.
- **Isotherm crossing:** first top-down pair of consecutive points with T above < X ≤ T below, interpolated linearly. Blank if none.

## Per-well characteristics
- Maximum temperature and its elevation (shallowest if tied); temperature and elevation at total depth.
- **Inversion:** track the running maximum going down. The inversion is the largest drop below it, if at least 3 °C. Record its top (running-maximum elevation), base (largest-drop point) and size.
- **Shallow gradient:** shallowest liquid-filled point plus all liquid-filled points within 300 m below it; needs at least 3 points.
- **Deep gradient:** points at or below the deeper of the inversion base and deepest feed-zone bottom (all points if neither); needs at least 3 points spanning at least 300 m.
- 100 °C and 200 °C isotherm elevations.
- **Minimum boiling margin** over liquid-filled points, with elevation.
- **Water level:** fit P against elevation through the three shallowest liquid-filled points; the level is where it reaches 1.01325 bar. Report how far that extrapolates above the top point.
- **Pivot:** dominant feed zone mid-elevation and survey pressure there.
- **Regime**, first matching rule: two-phase (a liquid-filled point with margin ≤ 1 °C); recharge/downflow (Tmax < 100 °C); outflow (inversion ≥ 10 °C); upflow (Tmax ≥ 200 °C, no inversion); otherwise conductive. Disagreement with a rule goes in a note, not in the regime value. Track near-boiling (margin < 5 °C) as a separate flag.
- Natural-state verdict and confidence.

## Lateral structure
Show T and P at common elevations and at model layer centres using interpolation only, never extrapolation. Prefer representations that do not invent values between sparse wells (symbol maps by elevation band) alongside any interpolated views.

## Feed zones
For each: survey T, P and boiling margin, model block, and quality tag. Elevations of feed zones may be labelled as depths; confirm they are elevations.

## Conceptual model, from data alone
Cover: upflow location; outflow paths, depths and directions; recharge and downflow areas; cap extent and thickness; two-phase zones; how deep pressures connect across the field. Relate each feature to mapped faults and surface water, state which observation supports it, and tag it observation or interpretation. Where two explanations fit, say so and name the observation that would decide between them. Draw an arrow solid only where a measurement directly supports it, dashed where inferred.

## Weights **[default]**
Temperature weight: first matching row.
| Location | Weight |
|---|---|
| Above model surface | 0 |
| Within 30 m of wellhead, or in the column's top block | 0.3 |
| Feed zone | 1.0 |
| Behind casing | 0.5 |
| Open hole inside an isothermal section | 0.5 |
| Open hole | 0.8 |

Multiply by a confidence factor: high 1.0, medium 0.75, low 0.5.

Pressure weight is non-zero only at feed zones: quality factor times confidence factor. Quality factor: highest tag in the dataset 1.0, intermediate 0.8, lowest or non-grade tags 0.5. Report which tags were found and how each was mapped. Justify any departure from these defaults.
