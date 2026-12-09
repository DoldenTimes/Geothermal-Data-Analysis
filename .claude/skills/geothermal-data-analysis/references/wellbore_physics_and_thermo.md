# Wellbore physics and thermodynamics

## Reading profiles
- **Pressure.** Measured pressure represents the formation only at feed zones. Elsewhere it follows the fluid column in the well, which pivots at the dominant feed zone. Use feed-zone pressures as formation targets, and never treat the shallow wellbore column (for example about 1 bar at the wellhead) as reservoir pressure.
- **Temperature.** In open hole between feed zones, internal flow can distort temperature, for example by creating isothermal sections. Behind casing, temperature is usually closer to conductive formation temperature. Before attributing a feature to the reservoir, ask whether the well could have caused it.
- **Inversions, isothermal sections, boiling-point-for-depth sections.** Interpret them physically (lateral outflow, cold downflow, two-phase conditions) and locate each against the casing shoe and feed zones.
- **Isothermal section [default]:** consecutive survey points spanning at least 300 m with temperatures within 5 °C of each other, open hole only.
- **Dominant feed zone:** highest quality tag; ties broken by thickness, then depth.

## Thermodynamics
- Use IAPWS-IF97: Region 4 for saturation, Region 1 for liquid density and enthalpy.
- Do not use fits valid only at low temperature (for example below 150 °C) at reservoir conditions.
- Above the critical pressure (220.64 bar) there is no saturation temperature. Leave boiling margin blank and never plot a clamped curve.
- **Validate the implementation** against published IF97 verification values and known points (about 99.97 °C at 1.01325 bar and 311.0 °C at 100 bar). Make the analysis fail loudly if error exceeds a tolerance **[default]** of 0.1 K.
- Boiling margin = Tsat(P) minus T at each point. Flag intervals below about 5 °C.

## Hydrostatic checks
Purpose: test whether measured pressure gradients are consistent with the water column implied by the temperature profile.

**[default] method.**
- Test only single-phase liquid intervals: boiling margin at least 10 °C and P at least 1.5 bar throughout.
- Within each eligible interval build non-overlapping windows from the top down. Close a window at the first feed zone or casing shoe once it is at least 300 m long, otherwise keep extending. A final remnant shorter than 300 m joins the window above.
- Compare measured pressure change with that integrated through IF97 liquid density over the measured temperature profile (g = 9.80665 m/s²). Report the ratio, the implied density and the rounding uncertainty.
- Report by band (cased versus open relative to the production casing shoe) per well and overall.
- A cold well (Tmax below 100 °C) gives a field-wide component: report its median ratio per band as a possible datum or convention issue, not as physical overpressure, then each well's excess above it.

**Before calling any gradient physically impossible, check:**
- Datum offset (it cannot change a gradient).
- Gravity or unit convention (it would act at every depth).
- Two-phase fluid (it makes the column lighter, not heavier).
- Rounding.


**Unexplained super-hydrostatic intervals.** Apply this when an interval's ratio exceeds 1 beyond the rounding uncertainty, or its implied density exceeds that of cold water, and the checks above do not explain it. Treat it as unresolved and do not present any explanation as fact.
1. **Report the pattern.** State which wells and bands are affected, the ratio range, and how it relates to well temperature and to the casing shoe.
2. **List at least two candidate causes.** Tag each `[interp]` and say what additional data would distinguish them. Do not rely on a single explanation. Examples, as illustrations only: a measurement or wellbore effect, or a real pressure excess in the formation.
3. **Bound the datum and unit error.** Report the open-hole ratio range as the limit on any datum or convention error. Do not set a threshold for "close enough" without stating its reason.
4. **No structural conclusion from the anomaly alone.** You may say what the data are compatible with. Do not specify permeability or an upflow location from it.
5. **Calibration treatment is separate from cause.** Pressure targets exist only at feed zones, so intervals in the affected band get no pressure weight whichever cause is correct. List the anomaly as a data-quality issue and rank it by its effect on shallow pressure.
