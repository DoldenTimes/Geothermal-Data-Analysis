# Physics and thermodynamics for history data

## Thermodynamics
- Use IAPWS-IF97: Region 4 for saturation, Region 1 for liquid, Region 2 for steam, and the Region 4 saturation properties `h_f(P)`, `h_g(P)`. A library implementation is fine if validated.
- **Validate the implementation** before use against published verification values and known points: about 99.97 °C at 1.01325 bar, 311.0 °C at 100 bar, and saturated enthalpies at the separator pressure (about 656 kJ/kg liquid and 2752 kJ/kg vapour at 5.5 bar). Make the analysis fail loudly if any error exceeds **[default]** 0.1 K in temperature or 0.5 kJ/kg in enthalpy.
- Above the critical pressure (220.64 bar) there is no saturation. Leave saturation quantities blank.
- Convert enthalpy and temperature only with the pressure that applies, and state it.

## Reading flowing (surface) data
- **Mass flow** at the wellhead is the sum over feed zones. Allocation by feed zone is not measured, it is a model input.
- **Enthalpy** at the surface is the **discharge enthalpy**, a flow-weighted mixture. It is not a feed-zone state and is not changed by flashing in the wellbore (the energy is conserved). It is affected by heat loss, gain or loss of steam relative to liquid (phase segregation) and the mixing of feed zones.
- **Steam fraction at the separator** `x_sep(h, Psep)` is a derived quantity. It depends on the separator pressure, so a change in separator pressure changes x_sep without changing h.
- **Wellhead or flowing pressure** reflects the wellbore and the surface system and is **not** reservoir pressure. Use downhole or transient feed-zone pressure as reservoir pressure.

## Enthalpy state at the feed zone
Compare discharge enthalpy `h` with the saturated-liquid and saturated-vapour enthalpies at the reservoir pressure `P_res` (the transient feed-zone pressure at that date).

| Condition | State | Meaning |
|---|---|---|
| `h < h_f(P_res)` | Liquid-fed | Feed-zone water is single-phase liquid. Flashing occurs in the wellbore. `h` maps to a feed-zone temperature `T(h, P_res)` through Region 1 |
| `h_f ≤ h ≤ h_g` | Two-phase | The feed zone supplies a mixture, or boiling occurs in the formation. `x_res = (h − h_f)/(h_g − h_f)` |
| `h > h_g(P_res)` | Excess enthalpy | More heat than saturated steam, so steam-dominated supply or heat from the rock matrix. A physical flag and a modelling challenge |

Report the state per well and date, the equivalent liquid temperature for liquid-fed wells, and the state at the **start** and **end** of each record. A producer with very high enthalpy and small flow (for example near-dry steam) is a steam-zone well, to be treated differently from liquid-fed wells in targets and weights.

Compare the start-of-history enthalpy-equivalent temperature with the natural-state feed-zone temperature (from the prior analysis, if any). A mismatch beyond **[default]** 20 °C is a finding. It may mean mixing across feed zones, a different dominant zone, or a natural-state error.

## Enthalpy trend interpretation
Fit a straight line to enthalpy against time per well, with the slope in kJ/kg per year and its standard error. Interpret only slopes that exceed twice their standard error.
- **Rising** (for a liquid-fed well): boiling in the reservoir, steam-zone growth or drying out.
- **Falling**: cooling, by cold recharge or injection breakthrough, or growing liquid contribution.
- **Flat**: no evidence of change, and little to constrain.
Each reading is `[interp]` and must name the observation that would decide between candidates (for example chloride, injection tracer, temperature survey, pressure decline).

## Pressure decline and reservoir response
Use transient feed-zone pressure `P(t)`, one series per well and elevation.
- **Drawdown** `ΔP = P(t0) − P(t)` with `t0` the first value. State `P(t0)`, its date, and that the first record may already include the start of production.
- **Rate** over the first year and over the last 3 years, in bar per year.
- **Form [default]:** fit `P(t) = P∞ + (P0 − P∞)·exp(−t/τ)` by least squares. Report `P∞`, `τ` in years and the RMS. If the fit is worse than 1.5 times the pressure rounding, report the best fit and say it is not exponential. A recent rate near zero (relative to the first year) means pressure is stabilising under constant net withdrawal.
- **Interference.** Compare the drawdown of different wells at the same dates. Similar timing in distant wells implies a connected reservoir. A well whose pressure falls or recovers when another well changes rate points to a hydraulic link. Test it against the dates of rate changes, and never infer it from a trend alone.
- **Producer–injector.** If net withdrawal is constant but pressure stabilises, say whether the reinjection fraction explains it, and by how much.
- **Pressure at different feed zones** of one well should be compared at one datum. If more than one elevation exists, convert to a common datum with a hydrostatic gradient from the survey, and say so.

## Injection
- **Injectate temperature.** Convert each injector's enthalpy to temperature with IF97 Region 1 at the injection-zone pressure and report each well's temperature with the enthalpy and pressure used (for 335 kJ/kg at about 50 to 100 bar this is near 79 °C). Do not apply one field-wide value unless the wells agree within the conversion uncertainty, and say so.
- **Rate and temperature variation.** Report the range and trend of flow. State whether injectate enthalpy varies in time.
- **Injection effect on nearby producers.** Test for enthalpy decline or temperature decline in producers after injection starts, and note distance (use the geometry stage's tables). No chemistry or tracer data means breakthrough cannot be confirmed, so list that as a data gap.
- **Injector pressure.** Injection raises pressure near the injector. Without a downhole transient at the injector, do not state its pressure response.

## Temperature surveys during operation
Temperature profiles taken during production show the combined effect of formation, cooling by injection and wellbore flow. Compare each with the natural-state profile of the same well (from the prior analysis, if any). Report a change only where it exceeds survey resolution and the epoch verdict allows it.

## Before calling any change real
Check whether it can be a unit, datum, sign, time-reference, separator-pressure, status (shut-in) or logging artefact. Check whether it coincides with a rate change in the same or another well. Check the redundant copies.
