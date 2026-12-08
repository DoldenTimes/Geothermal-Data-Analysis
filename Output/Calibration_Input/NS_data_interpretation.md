# Natural-state data interpretation for geothermal model calibration

Report generated: 2026-12-08 14:08 (single timestamp; all tables are script-written and deterministic). Every claim carries exactly one tag: `[obs]` observation, `[interp]` interpretation, `[assumption]` assumed value, `[reference model]` starting-model content. Units: mRL, bar, degC, kJ/kg, kg/s.

## 1. Key conclusions for calibration

1. **A hot core lies beneath the wells WELL-10, WELL-2, WELL-3.** These three wells have the highest maximum temperatures (268.7, 266.9, 261.4 degC; table in section 3) and the field maximum is 268.7 degC. [obs] The hot core is where the model needs its main deep upflow (heat and mass). [interp]  
   **Action:** place the main hot upflow of the model beneath the area of these wells and require the simulated temperature there to reach about the observed maxima at the elevations listed in `well_summary.csv`.

2. **Lateral outflow at intermediate elevation.** 6 wells (WELL-2, WELL-3, WELL-5, WELL-6, WELL-7, WELL-9) show a temperature inversion of at least 13.3 degC, with the temperature maximum between -450.0 and -750.0 mRL (median -600.0 mRL). [obs] Hot water is flowing out sideways in a layer near these elevations and the temperature falls again below it. [interp]  
   **Action:** give the model a permeable lateral pathway at these elevations connecting the hot core to the outflow wells, and weight the inversion points as targets (they carry the outflow signature).

3. **Cold downflow or recharge in the WELL-4, WELL-8 area.** These wells have a maximum temperature below 100 degC (29.0, 93.1 degC). [obs] They sit in cold recharge/downflow areas, so the model needs cold, permeable pathways there that do not carry deep heat. [interp]  
   **Action:** keep heat and mass inputs away from these wells' columns and match their cold profiles as targets.

4. **All surveys are used as natural-state targets, with different confidence.** 2 wells (WELL-2, WELL-3) are verified by a pre-production gauge (survey pressure matches the first gauge reading within 0.2 bar) and get confidence high. [obs] The survey date label (2015-07-29) falls after production began (2014-01-01), so the label disagrees with the gauge test, but the gauge comparison decides and the date is reported as a data question. [obs] 7 wells (WELL-1, WELL-4, WELL-6, WELL-7, WELL-8, WELL-9, WELL-10) are medium and 1 wells (WELL-5) are low. [interp]  
   **Action:** use `ns_confidence` and the weights in `NS_calibration_targets.csv` as given; ask the data owner to confirm the survey date.

5. **Deep pressure is one hydrostatic column across the field.** Feed-zone pressures of all wells lie within the tolerance of 3.0 bar about the trend of the gauge-verified wells (maximum residuals in `feedzones.csv`, column `P_minus_trend_bar`). [obs] Deep pressures are therefore well connected across the field and no strong lateral pressure barrier is required. [interp]  
   **Action:** use feed-zone pressures (`weight_P`) as the pressure targets and do not use the shallow wellbore pressures as targets.

6. **Open-hole pressure gradients are consistent with the water column, but cased-interval gradients are not.** In open hole the measured-to-IF97 ratios run from 0.997 to 1.118 (median 1.019); in the cased band they run from 1.020 to 1.551 (median 1.175), with implied densities up to 1340.9 kg/m3 (`hydrostatic_check.csv`). [obs] A density above that of cold water cannot be explained by datum, units, gravity, two-phase fluid or rounding (section 4), so the shallow cased-band pressures of the hot wells are unreliable as formation pressure. [interp]  
   **Action:** do not use pressures above the casing shoes as targets (they carry weight zero in `weight_P`); use feed-zone pressures only.

7. **The data are labelled synthetic.** The well design source field reads 'Synthetic data' and the single feed zone of WELL-10 carries the tag 'Synthetic'. [obs] The data should therefore be treated as a synthetic teaching dataset, not field measurements. [interp]  
   **Action:** state the synthetic origin when reporting calibration results.

## 2. The data

**Inventory.** `input_inventory.csv` assigns a role to every file under `Baseline/` (10 wells, one grid, one well-to-block file, one mapping file). Reference-model and production files were not used as evidence. [obs]

**Formats confirmed.** The model grid has 398 columns and 69 layers; the layer section tiles without gaps, and the vertex lines have no spaces between name and coordinates, so they were parsed with a regular expression. [obs] Survey dictionaries are keyed by date then elevation; feed-zone top and bottom are labelled 'm' but are elevations in mRL (they lie inside the track elevation range). [obs] Plain-column copies: 38 files compared with the JSON, maximum absolute difference 0.0; 5 file has an irregular name ('Wel10_...') and was matched by content. [obs]

**Provenance labels** (from the files; the full table is `provenance_labels.csv`):

- Survey `Source` and `Comment` fields are empty in every well; `StableFlag` is True for all surveys. [obs]
- Well design `Source` reads 'Synthetic data'. [obs]
- Feed-zone quality tags found: HIGH (factor 1.0), LOW (factor 0.5), MEDIUM (factor 0.8), Synthetic (factor 0.5). The highest grade HIGH maps to 1.0, MEDIUM to 0.8, and LOW and the non-grade tag Synthetic to 0.5. [assumption]
- All surveys carry the date label 2015-07-29. [obs]

**Natural-state timing verdict per well** (`pressure_consistency_check.csv`):

| well | gauge_elev_mRL | survey_P_at_gauge_bar | first_gauge_date | first_gauge_P_bar | diff_survey_minus_first_bar | verdict | confidence |
|---|---|---|---|---|---|---|---|
| WELL-1 |  |  |  |  |  | probably natural state | medium |
| WELL-2 | -750.0 | 98.2 | 2014-01-01 | 98.3 | -0.1 | natural state | high |
| WELL-3 | -550.0 | 80.7 | 2014-01-01 | 80.8 | -0.1 | natural state | high |
| WELL-4 |  |  |  |  |  | probably natural state | medium |
| WELL-5 |  |  |  |  |  | probably natural state | low |
| WELL-6 |  |  |  |  |  | probably natural state | medium |
| WELL-7 |  |  |  |  |  | probably natural state | medium |
| WELL-8 |  |  |  |  |  | probably natural state | medium |
| WELL-9 | -675.0 | 91.2 | 2014-01-01 | 89.2 | 2.0 | probably natural state | medium |
| WELL-10 | -250.0 | 56.7 | 2020-01-01 | 48.7 | 8.0 | probably natural state | medium |

Method [assumption]: the gauge test uses a precision of 0.2 bar (twice the 0.1 bar reading resolution). Wells without a gauge are compared with the feed-zone trend of the gauge-verified wells (WELL-2, WELL-3); the tolerance is the larger of 3.0 bar and twice the RMS residual (0.29 bar), giving 3.0 bar.

- WELL-1: probably natural state, confidence medium. no gauge, no flow record; feed-zone pressures lie on the verified trend. [interp]
- WELL-2: natural state, confidence high. survey P at the gauge elevation matches the first gauge reading (2014-01-01, before or at first field production) within 0.2 bar. [interp]
- WELL-3: natural state, confidence high. survey P at the gauge elevation matches the first gauge reading (2014-01-01, before or at first field production) within 0.2 bar. [interp]
- WELL-4: probably natural state, confidence medium. injector: feed-zone temperature is below the injectate temperature 78.3 degC (from enthalpy 335.0 kJ/kg), so injection would show as warming and none is seen; no gauge; feed-zone pressures lie on the verified trend. [interp]
- WELL-5: probably natural state, confidence low. injector: feed-zone temperature exceeds the injectate temperature 77.0 degC (from enthalpy 335.0 kJ/kg), so cooling could be hidden. [interp]
- WELL-6: probably natural state, confidence medium. no gauge, no flow record; feed-zone pressures lie on the verified trend. [interp]
- WELL-7: probably natural state, confidence medium. no gauge, no flow record; feed-zone pressures lie on the verified trend. [interp]
- WELL-8: probably natural state, confidence medium. injector: feed-zone temperature is below the injectate temperature 77.5 degC (from enthalpy 335.0 kJ/kg), so injection would show as warming and none is seen; no gauge; feed-zone pressures lie on the verified trend. [interp]
- WELL-9: probably natural state, confidence medium. gauge misses by more than the precision but feed-zone pressures lie on the verified trend. [interp]
- WELL-10: probably natural state, confidence medium. gauge starts 2020-01-01, after field production began (2014-01-01), so it is not a pre-production reading; feed-zone pressures lie on the verified trend. [interp]

All confidences are not equal (2 high, 7 medium, 1 low), so the confidence factor changes relative weights. [obs]

![Figure F7. Transient gauge pressure versus survey pressure at the gauge elevation with the precision band, the survey date label and first-flow dates (gauge elevations; claim type obs).](figures/gauge_check.png)

*Figure F7. Transient gauge pressure versus survey pressure at the gauge elevation with the precision band, the survey date label and first-flow dates (gauge elevations; claim type obs).*

## 3. Temperature structure

Well-by-well table (`well_summary.csv`): [obs]

| well | Tmax_degC | Tmax_elev_mRL | T_at_TD_degC | TD_mRL | inversion_degC | inversion_top_mRL | inversion_base_mRL | shallow_gradient_degC_per_km | deep_gradient_degC_per_km | z_100C_mRL | z_200C_mRL | regime |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| WELL-1 | 118.6 | -1672.0 | 118.6 | -1672.0 |  |  |  | 73.2 |  | -945.9 |  | conductive |
| WELL-2 | 266.9 | -550.0 | 253.7 | -2348.0 | 30.9 | -550.0 | -1500.0 | 622.2 |  | 128.2 | -81.0 | outflow |
| WELL-3 | 261.4 | -450.0 | 188.2 | -2887.0 | 86.9 | -450.0 | -1700.0 | 680.4 | 12.1 | 104.5 | -13.7 | outflow |
| WELL-4 | 29.0 | -750.0 | 29.0 | -750.0 |  |  |  | 13.9 |  |  |  | recharge/downflow |
| WELL-5 | 158.0 | -650.0 | 154.7 | -2595.0 | 13.3 | -650.0 | -1700.0 | 295.2 | 10.9 | -159.9 |  | outflow |
| WELL-6 | 220.5 | -550.0 | 126.1 | -2359.0 | 98.1 | -550.0 | -1900.0 | 489.8 | 7.1 | 13.0 | -328.5 | outflow |
| WELL-7 | 176.7 | -650.0 | 144.7 | -2762.0 | 46.0 | -650.0 | -1700.0 | 292.8 | 14.1 | -113.7 |  | outflow |
| WELL-8 | 93.1 | -2716.1 | 93.1 | -2716.1 | 4.5 | -850.0 | -1300.0 | 84.6 | 21.4 |  |  | recharge/downflow |
| WELL-9 | 217.7 | -750.0 | 161.6 | -2427.1 | 57.7 | -750.0 | -2250.0 | 336.1 |  | -84.1 | -496.1 | outflow |
| WELL-10 | 268.7 | -250.0 | 268.5 | -350.0 |  |  |  | 691.7 |  | 164.7 | 45.6 | upflow |

Regimes follow the default rules: two-phase, then recharge/downflow (Tmax below 100 degC), outflow (inversion of at least 10 degC), upflow (Tmax of at least 200 degC without inversion), otherwise conductive. [assumption]

- The wells WELL-10 are classed upflow, WELL-2, WELL-3, WELL-5, WELL-6, WELL-7, WELL-9 outflow, WELL-4, WELL-8 recharge/downflow and WELL-1 conductive. [obs]
- Minimum boiling margins over liquid-filled points are given in `well_summary.csv` (column `min_boiling_margin_degC`); no well is two-phase at survey time. [obs]

![Figure F3 (temperature). Plan views per 500 m elevation band of well band-mean temperature minus the field median, without interpolation (500 m bands; claim type obs).](figures/maps_temperature_bands.png)

*Figure F3 (temperature). Plan views per 500 m elevation band of well band-mean temperature minus the field median, without interpolation (500 m bands; claim type obs).*

![Figure F4. Section A-A' temperature inside the data envelope with isotherms (line A-A' through the hottest wells; claim type mixed).](figures/section_A.png)

*Figure F4. Section A-A' temperature inside the data envelope with isotherms (line A-A' through the hottest wells; claim type mixed).*

![Figure F4. Section B-B' temperature inside the data envelope with isotherms (line B-B' through the remaining wells; claim type mixed).](figures/section_B.png)

*Figure F4. Section B-B' temperature inside the data envelope with isotherms (line B-B' through the remaining wells; claim type mixed).*

![Figure F1. Base map with faults, water, wellheads, tracks and section lines (plan view; claim type obs).](figures/well_map.png)

*Figure F1. Base map with faults, water, wellheads, tracks and section lines (plan view; claim type obs).*

![Figure F5. Pressure against temperature of all survey points with the IF97 saturation curve; stars are feed zones (all elevations; claim type obs).](figures/PT_state.png)

*Figure F5. Pressure against temperature of all survey points with the IF97 saturation curve; stars are feed zones (all elevations; claim type obs).*

Profiles of every well (F2), with shoe, feed zones, Tsat and isotherm crossings:

![Figure F2. WELL-1 temperature and pressure profile (elevation axis fixed across wells; claim type obs).](figures/profile_WELL_1.png)

*Figure F2. WELL-1 temperature and pressure profile (elevation axis fixed across wells; claim type obs).*

![Figure F2. WELL-2 temperature and pressure profile (elevation axis fixed across wells; claim type obs).](figures/profile_WELL_2.png)

*Figure F2. WELL-2 temperature and pressure profile (elevation axis fixed across wells; claim type obs).*

![Figure F2. WELL-3 temperature and pressure profile (elevation axis fixed across wells; claim type obs).](figures/profile_WELL_3.png)

*Figure F2. WELL-3 temperature and pressure profile (elevation axis fixed across wells; claim type obs).*

![Figure F2. WELL-4 temperature and pressure profile (elevation axis fixed across wells; claim type obs).](figures/profile_WELL_4.png)

*Figure F2. WELL-4 temperature and pressure profile (elevation axis fixed across wells; claim type obs).*

![Figure F2. WELL-5 temperature and pressure profile (elevation axis fixed across wells; claim type obs).](figures/profile_WELL_5.png)

*Figure F2. WELL-5 temperature and pressure profile (elevation axis fixed across wells; claim type obs).*

![Figure F2. WELL-6 temperature and pressure profile (elevation axis fixed across wells; claim type obs).](figures/profile_WELL_6.png)

*Figure F2. WELL-6 temperature and pressure profile (elevation axis fixed across wells; claim type obs).*

![Figure F2. WELL-7 temperature and pressure profile (elevation axis fixed across wells; claim type obs).](figures/profile_WELL_7.png)

*Figure F2. WELL-7 temperature and pressure profile (elevation axis fixed across wells; claim type obs).*

![Figure F2. WELL-8 temperature and pressure profile (elevation axis fixed across wells; claim type obs).](figures/profile_WELL_8.png)

*Figure F2. WELL-8 temperature and pressure profile (elevation axis fixed across wells; claim type obs).*

![Figure F2. WELL-9 temperature and pressure profile (elevation axis fixed across wells; claim type obs).](figures/profile_WELL_9.png)

*Figure F2. WELL-9 temperature and pressure profile (elevation axis fixed across wells; claim type obs).*

![Figure F2. WELL-10 temperature and pressure profile (elevation axis fixed across wells; claim type obs).](figures/profile_WELL_10.png)

*Figure F2. WELL-10 temperature and pressure profile (elevation axis fixed across wells; claim type obs).*

![Figure F2. Group All small multiples of temperature profiles (common elevation axis; claim type obs).](figures/profile_panels_All.png)

*Figure F2. Group All small multiples of temperature profiles (common elevation axis; claim type obs).*

Interpolated companions (not data; no value is quoted from them) [interp]:

- [section_A_interpolated.png](../Additional_Output/figures/section_A_interpolated.png) — temperature on line A [interp]
- [section_B_interpolated.png](../Additional_Output/figures/section_B_interpolated.png) — temperature on line B [interp]
- [maps_temperature_interpolated.png](../Additional_Output/figures/maps_temperature_interpolated.png) — plan views of temperature minus field median [interp]

## 4. Pressure structure

Pressure at common elevations (`T_P_at_elevation_bands.csv`, band means per well) [obs]:

| well | 500 to 0 | 0 to -500 | -500 to -1000 | -1000 to -1500 | -1500 to -2000 | -2000 to -2500 | -2500 to -3000 |
|---|---|---|---|---|---|---|---|
| WELL-1 | 11.0 | 34.8 | 89.0 | 143.2 | 170.1 |  |  |
| WELL-2 | 10.6 | 50.6 | 98.3 | 137.8 | 186.8 | 234.8 |  |
| WELL-3 | 8.8 | 50.4 | 98.9 | 136.9 | 182.1 | 231.9 | 282.7 |
| WELL-4 | 12.1 | 47.3 | 91.2 |  |  |  |  |
| WELL-5 | 9.0 | 40.6 | 95.3 | 140.5 | 178.2 | 232.6 | 264.1 |
| WELL-6 | 9.0 | 49.3 | 97.1 | 135.1 | 183.6 | 239.8 |  |
| WELL-7 | 7.9 | 47.0 | 94.8 | 141.0 | 183.3 | 234.2 | 281.0 |
| WELL-8 | 9.4 | 42.4 | 95.8 | 137.0 | 188.9 | 242.9 | 288.6 |
| WELL-9 | 8.1 | 44.8 | 96.0 | 137.0 | 182.1 | 240.4 |  |
| WELL-10 | 11.7 | 48.6 |  |  |  |  |  |

The reference pressure profile is the mean survey pressure of the gauge-verified wells (confidence high) at each elevation, without extrapolation (`hydrostatic_trend.csv` lists it at selected elevations); it is the reference for every `P_minus_trend_bar` value. [obs]

| elevation_mRL | trend_P_bar |
|---|---|
| 200.0 | 2.1 |
| 0.0 | 22.1 |
| -500.0 | 77.0 |
| -1000.0 | 119.6 |
| -1500.0 | 164.2 |
| -2000.0 | 209.0 |
| -2500.0 | 254.2 |


Hydrostatic windows by band (`hydrostatic_by_band.csv`; windows follow the default method, liquid single-phase intervals only) [obs]:

| group | band | median_ratio | min_ratio | max_ratio | n_windows |
|---|---|---|---|---|---|
| all wells | cased | 1.175 | 1.02 | 1.551 | 9 |
| cold wells (Tmax<100) | cased | 1.034 | 1.02 | 1.048 | 2 |
| all wells | open | 1.019 | 0.997 | 1.118 | 16 |
| cold wells (Tmax<100) | open | 1.01 | 0.998 | 1.021 | 2 |

Window details are in `hydrostatic_check.csv`. A ratio close to one means the measured gradient equals that of the IF97 water column integrated over the measured temperatures. [interp]

Anomaly check, cased band: 4 windows in the hot wells give ratios of 1.206 to 1.551 and implied densities up to 1340.9 kg/m3, above that of cold water, while the cold wells give a cased median of 1.034. [obs]
- A datum offset cannot change a gradient. [interp]
- A gravity or unit error would act at every depth, but the open-hole windows of the same wells give ratios near one. [interp]
- Two-phase fluid makes a column lighter, not heavier, and every window is single-phase liquid by construction. [interp]
- Rounding contributes at most the `ratio_rounding_unc` column of the table. [obs]
- No explanation within the wellbore physics was found; the cause is unresolved (see section 7), and the effect is confined to the shallow cased pressures. [interp]

Feed-zone pressures relative to the trend (`feedzones.csv`) [obs]:

| well | feedzone | mid_mRL | quality | T_degC | P_bar | boiling_margin_degC | P_minus_trend_bar |
|---|---|---|---|---|---|---|---|
| WELL-1 | 1 | -1337.5 | MEDIUM | 113.2 | 146.7 | 227.18 | -2.92 |
| WELL-1 | 2 | -1465.0 | MEDIUM | 115.5 | 158.7 | 231.2 | -2.36 |
| WELL-2 | 1 | -260.0 | LOW | 239.7 | 55.9 | 31.31 | -0.01 |
| WELL-2 | 2 | -745.0 | HIGH | 258.0 | 97.8 | 51.37 | 0.41 |
| WELL-2 | 3 | -1910.0 | MEDIUM | 240.3 | 200.7 | 125.74 | -0.3 |
| WELL-3 | 1 | -335.0 | HIGH | 259.1 | 62.8 | 19.48 | -0.13 |
| WELL-3 | 2 | -845.0 | MEDIUM | 229.8 | 105.6 | 85.23 | -0.39 |
| WELL-4 | 1 | -655.0 | MEDIUM | 27.3 | 91.7 | 277.39 | 1.93 |
| WELL-5 | 1 | -1325.0 | MEDIUM | 147.3 | 148.1 | 193.84 | -0.39 |
| WELL-5 | 2 | -1525.0 | MEDIUM | 144.8 | 166.3 | 205.7 | -0.14 |
| WELL-6 | 1 | -475.0 | HIGH | 218.0 | 73.5 | 71.15 | -1.49 |
| WELL-6 | 2 | -1125.0 | HIGH | 139.8 | 130.5 | 191.36 | -0.18 |
| WELL-7 | 1 | -630.0 | HIGH | 175.1 | 86.0 | 125.0 | -1.7 |
| WELL-7 | 2 | -1325.0 | HIGH | 131.3 | 148.7 | 210.16 | 0.21 |
| WELL-8 | 1 | -1125.0 | HIGH | 63.9 | 132.0 | 268.15 | 1.32 |
| WELL-9 | 1 | -535.0 | LOW | 205.4 | 78.9 | 88.64 | -0.98 |
| WELL-9 | 2 | -837.5 | MEDIUM | 211.6 | 105.2 | 103.15 | -0.14 |
| WELL-10 | 1 | -262.5 | Synthetic | 268.7 | 57.7 | 4.35 | 1.56 |

Water levels from the three shallowest liquid-filled points are in `well_summary.csv` (column `water_level_mRL`); they extrapolate above the top survey point by the amounts in `water_level_above_top_point_m` and are indicative only. [obs]

![Figure F3 (pressure). Plan views per 500 m elevation band of band-mean pressure minus the hydrostatic trend, without interpolation (500 m bands; claim type obs).](figures/maps_pressure_bands.png)

*Figure F3 (pressure). Plan views per 500 m elevation band of band-mean pressure minus the hydrostatic trend, without interpolation (500 m bands; claim type obs).*

![Figure F4 (pressure). Section A-A' pressure deviation from the hydrostatic trend inside the data envelope (line A-A'; claim type mixed).](figures/section_A_P.png)

*Figure F4 (pressure). Section A-A' pressure deviation from the hydrostatic trend inside the data envelope (line A-A'; claim type mixed).*

![Figure F4 (pressure). Section B-B' pressure deviation from the hydrostatic trend inside the data envelope (line B-B'; claim type mixed).](figures/section_B_P.png)

*Figure F4 (pressure). Section B-B' pressure deviation from the hydrostatic trend inside the data envelope (line B-B'; claim type mixed).*

Interpolated companions (not data) [interp]:

- [section_A_P_interpolated.png](../Additional_Output/figures/section_A_P_interpolated.png) — pressure deviation on line A [interp]
- [section_B_P_interpolated.png](../Additional_Output/figures/section_B_P_interpolated.png) — pressure deviation on line B [interp]
- [maps_pressure_interpolated.png](../Additional_Output/figures/maps_pressure_interpolated.png) — plan views of pressure deviation [interp]

## 5. Conceptual model

![Figure F6. Conceptual model drawn on the F1 plan and on section A-A' (F4); solid = observed, dashed = inferred (plan view and line A-A'; claim type interp).](figures/conceptual_model.png)

*Figure F6. Conceptual model drawn on the F1 plan and on section A-A' (F4); solid = observed, dashed = inferred (plan view and line A-A'; claim type interp).*

| # | Element in Figure F6 | Supporting observation | Claim type |
|---|---|---|---|
| 1 | Hot upflow core near WELL-10, WELL-2, WELL-3 | Highest Tmax of the field (268.7, 266.9, 261.4 degC) in these wells; temperature rises again toward TD below the inversion in WELL-2, WELL-3, WELL-5, WELL-7, WELL-8 | interp |
| 2 | Lateral outflow layer to WELL-2, WELL-3, WELL-5, WELL-6, WELL-7, WELL-9 | Inversions of 13.3 to 98.1 degC with the maximum at -750.0 to -450.0 mRL | interp |
| 3 | Cold downflow / recharge near WELL-4, WELL-8 | Tmax below 100 degC in these wells | interp |
| 4 | Conductive cap above the 100 degC isotherm | Observed 100 degC crossings between -945.9 and 164.7 mRL (`z_100C_mRL`) | obs |
| 5 | Mapped faults | Faults in `Mapping.json`; hot-core wells lie close to them: WELL-10 (226 m from Fault 3), WELL-2 (125 m from Fault 3), WELL-3 (378 m from Fault 1) | obs |
| 6 | Fault and water control of the flow paths | Spatial association only; no data resolve fault permeability | interp |
| 7 | Common deep pressure column | Feed-zone pressures of all wells on one hydrostatic trend within tolerance | interp |

The hot core could be a single upflow near the hot wells or several; the hot wells are less than a kilometre apart and have very different TD, so the two explanations cannot be separated with the present surveys. A deeper survey in the shallowest hot well would decide. [interp]

[reference model] The starting model applies a default background heat flux of 0.1 W/m2, fixed-temperature surface water, and 398 HEAT generators in layer 69 totalling 15.6 MW, with 398 MASS generators of enthalpy 104.8 kJ/kg at the top (`reference_model_summary.csv`); none of this is used as evidence.

## 6. Recommended calibration set-up

**Targets and weights.** `NS_calibration_targets.csv` holds 266 survey points with `weight` (temperature) and `weight_P` (pressure, feed zones only); `feedzones.csv` holds 18 feed zones. [obs]

- Temperature weight is the location factor (above surface 0; within 30 m of the wellhead or in the top block 0.3; feed zone 1.0; behind casing 0.5; open-hole isothermal section 0.5; open hole 0.8) times the confidence factor (high 1.0, medium 0.75, low 0.5). [assumption]
- Pressure weight is the feed-zone quality factor times the confidence factor. [assumption]
- No departure from these defaults was needed. [obs]

**Where heat and mass enter and leave.** [interp]
- Heat and mass should enter at depth beneath the hot wells (WELL-10, WELL-2, WELL-3); the surface heat-flux in the cap follows from the shallow gradients in `well_summary.csv`. The rock thermal conductivity is not in the data, so no heat flux is quoted from the gradients. [assumption]
- Outflow leaves the core laterally near -600.0 mRL toward WELL-2, WELL-3, WELL-5, WELL-6, WELL-7, WELL-9. [interp]
- Cold recharge/downflow is needed near WELL-4, WELL-8. [interp]

**Permeability structure implied.** [interp]
- A low-permeability cap over the hot core, shown by the steep shallow gradients and the 100 degC crossings near the surface.
- High-permeability lateral pathways at the outflow elevations, and a vertically permeable conduit at the hot core.
- Good deep lateral connection, from the common hydrostatic pressure trend.

**Boundary requirements.** [interp]
- Surface: atmospheric pressure and the near-surface temperatures of the shallow survey points; the model surface values are in `well_geometry_check.csv`.
- Sides: allow cold inflow near the recharge wells; keep the lateral boundaries far from the outflow wells.

## 7. Data quality issues and open questions

Ranked by their effect on calibration:

1. **Cased-interval pressure gradients exceed the density of cold water.** Ratios up to 1.551 and implied densities up to 1340.9 kg/m3 in the hot wells (section 4). [obs] The cause is unresolved. [interp] **Action:** ask the data owner how the shallow pressures were measured; use feed-zone pressures only.
2. **Survey date label conflicts with the gauge test.** All surveys are dated 2015-07-29, after production began on 2014-01-01, yet the surveys match the first gauge readings. [obs] The date label may be wrong, or the surveys were compiled from earlier data. [interp] **Action:** confirm with the data owner; until then trust the gauge test.
3. **Wellheads lie below the model surface.** The wellhead is up to 105.0 m below the model surface of its column (`well_geometry_check.csv`), so the top blocks of the column lie above the real ground. [obs] **Action:** keep the 0.3 weight for points near the wellhead and in the top block; do not target the uppermost blocks.
4. **Injection-affected wells.** WELL-4, WELL-5 and WELL-8 received injection from 2014-01-01; WELL-5 has confidence low because its feed-zone temperature exceeds the injectate temperature, so cooling could be hidden. [obs] **Action:** accept the lower weight, or replace the targets with pre-injection surveys.
5. **WELL-10 and WELL-9 gauges miss the survey.** The WELL-10 gauge starts years after the field began producing, and the WELL-9 survey differs from its first reading by the amount in `pressure_consistency_check.csv`. [obs] **Action:** treat both wells at confidence medium.
6. **Several wells have no pressure gauge or flow record** (confidence medium); their verdict rests on the feed-zone trend alone, and WELL-1 lies close to the tolerance (see `feedzones.csv`). [obs] **Action:** obtain any early gauge data.
7. **Near-boiling point.** WELL-10 has a minimum boiling margin of 2.65 degC (`well_summary.csv`). [obs] **Action:** check that the model does not boil there at natural-state conditions.
8. **Wells with shallow total depth** (WELL-10, WELL-4) do not reach the deep structure, so the inferred upflow depth and extent are not constrained. [obs] **Action:** do not use these wells to constrain the deep conduit.
9. **Water levels are extrapolations** above the top survey points. [obs] **Action:** do not use them as targets.
10. **Source and comment fields are empty and the data are synthetic.** [obs] **Action:** quote this origin in the calibration report.

## 8. Output file index

**`Output/Calibration_Input/`**

- `NS_data_interpretation.md` — this report
- `NS_calibration_targets.csv` — survey-point targets and weights
- `feedzones.csv` — feed-zone table
- `T_P_at_layer_centres.csv` — T and P at layer centres
- `well_summary.csv` — per-well characteristics
- `figures_index.csv` — index of the standard figures
- `figures/` — standard figures F1 to F7

**`Output/Additional_Output/`**

- `input_inventory.csv` — role of every input file
- `pressure_consistency_check.csv` — gauge test and verdicts
- `hydrostatic_check.csv` — hydrostatic windows
- `hydrostatic_by_band.csv` — hydrostatic ratios by band
- `well_geometry_check.csv` — wellhead, surface, deviation and distances to mapped features
- `well_integrity_checks.csv` — track, casing, feed-zone integrity checks
- `T_P_at_elevation_bands.csv` — data of figure F3
- `provenance_labels.csv` — source and quality labels
- `dat_json_crosscheck.csv` — plain-column copy comparison
- `transient_time_reference.csv` — time reference of transient files
- `reference_model_summary.csv` — reference-model summary (context only)
- `report_facts.csv` — derived numbers quoted in the report
- `figures/` — interpolated companion figures
- `run_console_log.txt` — console output
- `acceptance_check.txt` — acceptance-check output
- `process_log.md` — prompt, steps and acceptance output

