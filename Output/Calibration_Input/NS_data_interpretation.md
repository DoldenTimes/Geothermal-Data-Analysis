# Natural-state data interpretation for model calibration

Generated 2026-12-10 by `Scripts/natural_state_analysis.py`. Claim tags: `[obs]` observation, `[interp]` interpretation, `[assumption]` assumed parameter, `[reference model]` reference-model content (none used as evidence).

## 1. Key conclusions for calibration

1. **The hottest water is in the west-northwest cluster of WELL-10, WELL-2 and WELL-3.** WELL-10 reaches 268.7 degC at -250.0 mRL and is still 268.5 degC at its total depth of -350.0 mRL with no inversion. Its minimum boiling margin is 2.65 degC at -150.0 mRL. WELL-2 peaks at 266.9 degC and WELL-3 at 261.4 degC `[obs]`. **Action:** place the deep heat input of the model under or immediately beside WELL-10, and calibrate temperatures near WELL-10 with the near-boiling condition respected (do not let the model exceed the boiling curve there).
2. **Temperature falls with distance from that cluster, and the temperature maximum deepens away from it.** The maxima lie at -250.0 mRL (WELL-10), -450.0 mRL (WELL-3), -650.0 mRL (WELL-5) and -650.0 mRL (WELL-7). Inversions below the maximum of 30.9 degC (WELL-2), 86.9 degC (WELL-3), 98.1 degC (WELL-6), 46.0 degC (WELL-7) and 57.7 degC (WELL-9) show hot lateral flow above cooler water `[obs]`; the direction and extent are `[interp]`. **Action:** the model needs a permeable lateral outflow layer between about -250.0 and -750.0 mRL running away from the WELL-10 area, and the temperature targets in that layer carry most of the calibration weight.
3. **Two wells show cold downflow, not reservoir heat.** WELL-4 has Tmax 29.0 degC over its whole surveyed length, and WELL-8 has Tmax 93.1 degC at its total depth with an almost isothermal open-hole section near 64-68 degC from about -650 to -1500 mRL `[obs]`. **Action:** the model needs cold recharge or downflow at these two locations; do not tune permeability there to match a hot outflow.
4. **Nine of ten wells pass the natural-state test at medium or high confidence; one (WELL-5) is low.** WELL-2 and WELL-3 match their first gauge reading to 0.1 bar (the rounding limit) `[obs]` and are high confidence. WELL-5 is low confidence because it is an injector hotter than its injectate. **Action:** use the weights in `NS_calibration_targets.csv`; do not treat the survey date label (2015-07-29) as evidence of disturbance, because the gauge comparison decides (section 2).
5. **Deep feed-zone pressures lie on one common curve across the field.** All 18 feed-zone pressures fall within 2.46 bar of a quadratic trend fitted to the feed zones of WELL-2 and WELL-3 (RMS 0.323 bar, tolerance 3.0 bar) `[obs]`. This is compatible with one connected deep pressure system `[interp]`. **Action:** apply pressure targets at the 18 feed zones only (`feedzones.csv`, `weight_P`), and give the model a single hydrostatic-like deep pressure state; the trend rests on only two verified wells, both hot.
6. **Measured pressure gradients in cased hole are far above what the measured temperatures can support, and this is unresolved.** In cased intervals the measured-to-IF97 pressure-change ratio ranges from 1.02 to 1.551 (median 1.175), with implied densities up to 1340.927 kg/m3, which exceeds the density of cold water `[obs]`. Open-hole ratios are 0.994 to 1.161. **Action:** give no pressure weight to non-feed-zone points (already applied), and ask the data owner to re-check the shallow pressure surveys before any shallow pressure behaviour is calibrated (section 7).
7. **Several wells sit tens of metres below the model ground surface.** W1 -105.0 m, W5 -47.0 m, W7 -50.0 m, W8 -84.0 m, W9 -46.0 m (wellhead minus model surface). WELL-1 is the extreme and also records 112.87 mRL as its extrapolated water level `[obs]`. **Action:** use `block` and `layer` from the targets table (taken from the well-to-block file), and ask for the wellhead elevations to be confirmed against the model surface.

## 2. The data

### 2.1 Inventory and checks

All files under `Baseline/` are listed with a role in `../Additional_Output/input_inventory.csv`. Roles: structured well data (10 JSON files, primary), plain-column copies (38 `.dat` files, cross-check only), mapping (3 faults, one lake polygon, two river features), well list (one group of ten wells), model grid and well-to-block file (geometry only), and reference-model, production and forecast files (context only or out of scope; not used as evidence). Reference-model content is `[reference model]` and appears nowhere in the targets.

- Plain-column copies agree with the JSON at every point for 38 of 38 files (`dat_vs_json_crosscheck.csv`) `[obs]`. Flow files carry the opposite sign for production flow (dat = -json). Transient files use years since 2014-01-01 (to a day or two). Five `Wel10_*` files have an irregular name prefix, and gauge elevations are embedded in the transient file names.
- Integrity checks (`integrity_checks.csv`): 126 checks, 3 flags. The flags are: surveys of WELL-4 and WELL-10 start below the wellhead (partial surveys), and WELL-4's liner bottom (-3251 mRL) lies far below its track end (-750 mRL), a design/track mismatch. Every feed zone lies inside the track and the slotted liner; my own point-in-polygon column search agrees with the well-to-block file at every survey point; blocks contain the survey elevations.
- Survey provenance: every well has one temperature and one pressure survey dated 2015-07-29, flagged stable (`StableFlag` true), with blank source and comment fields. Well design source: `Synthetic data`. No other quality labels exist. Feed-zone quality tags found: HIGH, LOW, MEDIUM, Synthetic. Mapping to quality factors: HIGH 1.0, MEDIUM 0.8, LOW 0.5, and the non-grade tag Synthetic (WELL-10) 0.5 `[assumption]`.
- Production and injection began on 2014-01-01 (first record of every flow series except WELL-10, which starts on 2019-12-01), 18 months before the survey date. That date conflict is a data question, not a downgrade: the gauge comparison decides.

### 2.2 Natural-state test, per well

| well | gauge_elev_mRL | survey_P_at_gauge_bar | first_gauge_date | first_gauge_P_bar | diff_survey_minus_first_bar |
|---|---|---|---|---|---|
| WELL-2 | -750 | 98.2 | 2014-01-01 | 98.3 | -0.1 |
| WELL-3 | -550 | 80.7 | 2014-01-01 | 80.8 | -0.1 |
| WELL-9 | -675 | 91.25 | 2014-01-01 | 89.2 | 2.05 |
| WELL-10 | -250 | 56.7 | 2020-01-01 | 48.7 | 8 |

*Figure: `figures/gauge_check.png` (F7), gauge pressure against survey pressure at the gauge elevation, `[obs]`.* ![gauge check](figures/gauge_check.png)

- WELL-2 and WELL-3 match the first reading (2014-01-01) within 0.1 bar `[obs]`, even though their gauge series falls by several bar by the date the survey carries. The first gauge reading is taken as the pre-production reading `[assumption]`. The surveys therefore represent pre-production pressure, so the label 2015-07-29 is a date-label question only.
- WELL-9 misses its first reading by 2.05 bar (survey higher). The gauge elevation (-675 mRL) lies between survey points and in open hole between feed zones. Its feed-zone pressures lie on the trend, so it is medium confidence and the miss is logged as a data question.
- WELL-10's gauge starts on 2020-01-01, after the field had produced for six years, and reads 48.7 bar against a survey value of 56.7 bar. A fall in gauge pressure after the survey is the expected direction `[interp]`, but it cannot verify the survey, so the trend route applies (medium).

**Pressure trend.** Built from the 5 feed-zone pressures of the gauge-verified wells (WELL-2 WELL-3); form quadratic (no linear fit stays within 0.1 bar, so the best fit is used and this is said here); elevation range -1910.0 to -260.0 mRL; RMS residual 0.323 bar; tolerance 3.0 bar (the 3 bar floor exceeds twice the RMS). Outside the range there is no trend, and no residual is reported. Residuals are taken at feed-zone mid-elevations only (`feedzone_pressure_trend_residuals.csv`).

**Injectors** (`injector_test.csv`). Injectate enthalpy from each flow record converted to temperature with IF97 Region 1 at the feed-zone pressure, tested at the feed zones; the combined uncertainty used is 2 degC `[assumption]` (default for the enthalpy conversion and survey resolution).

| well | test_level | P_bar | injectate_enthalpy_kJkg | injectate_T_degC | formation_T_degC | class |
|---|---|---|---|---|---|---|
| WELL-4 | feed zone 1 | 91.7 | 335 | 78.27 | 27.3 | colder |
| WELL-5 | feed zone 1 | 148.1 | 335 | 77.19 | 147.3 | hotter |
| WELL-5 | feed zone 2 | 166.3 | 335 | 76.84 | 144.8 | hotter |
| WELL-8 | feed zone 1 | 132 | 335 | 77.5 | 63.9 | colder |

WELL-4 and WELL-8 are colder than the injectate with no isothermal open-hole section near the injectate temperature, so there is no injection signature `[obs]`. WELL-5 is hotter than the injectate at both feed zones, so cooling could be hidden and the confidence is low `[interp]`. Injection started on 2014-01-01.

**Verdicts** (one verdict and one confidence per well, used in every file):

| well | ns_verdict | ns_confidence | fz_max_abs_resid_bar | reason |
|---|---|---|---|---|
| WELL-1 | probably natural state | medium | 2.46 | no gauge; feed-zone pressures on trend (max residual 2.46 bar <= 3.00) |
| WELL-2 | natural state | high | 0.4 | survey matches the first gauge reading (diff -0.10 bar, within +/-0.1 bar rounding) |
| WELL-3 | natural state | high | 0.42 | survey matches the first gauge reading (diff -0.10 bar, within +/-0.1 bar rounding) |
| WELL-4 | probably natural state | medium | 2.03 | no gauge; feed-zone pressures on trend (max residual 2.03 bar <= 3.00); injector with formation colder than injectate at the feed zone, no injection signature |
| WELL-5 | probably natural state | low | 0.43 | injector: formation not colder than injectate at the feed zone(s) (hotter, hotter), so cooling by injection could be hidden |
| WELL-6 | probably natural state | medium | 0.83 | no gauge; feed-zone pressures on trend (max residual 0.83 bar <= 3.00) |
| WELL-7 | probably natural state | medium | 1.53 | no gauge; feed-zone pressures on trend (max residual 1.53 bar <= 3.00) |
| WELL-8 | probably natural state | medium | 1.58 | no gauge; feed-zone pressures on trend (max residual 1.58 bar <= 3.00); injector with formation colder than injectate at the feed zone, no injection signature |
| WELL-9 | probably natural state | medium | 0.53 | gauge misses by +2.05 bar (> rounding) but feed-zone pressures lie on the trend (max residual 0.53 bar <= 3.00) |
| WELL-10 | probably natural state | medium | 1.29 | no pre-production gauge reading (first gauge 2020-01-01 postdates field production); feed-zone pressures on trend (max residual 1.29 bar <= 3.00) |

Confidence takes three values across wells (2 high, 7 medium, 1 low), so the confidence factor does change relative weights.

## 3. Temperature structure

| well | Tmax_degC | Tmax_elev_mRL | T_at_TD_degC | TD_mRL | inversion_degC | inversion_base_mRL | shallow_gradient_degC_per_km | deep_gradient_degC_per_km | z_100C_mRL | z_200C_mRL | min_boiling_margin_degC | regime |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| WELL-1 | 118.6 | -1672 | 118.6 | -1672 |  |  | 73.2 |  | -945.9 |  | 150.4 | conductive |
| WELL-2 | 266.9 | -550 | 253.7 | -2348 | 30.9 | -1500 | 622.2 |  | 128.2 | -81 | 23.8 | outflow |
| WELL-3 | 261.4 | -450 | 188.2 | -2887 | 86.9 | -1700 | 680.4 | 12.1 | 104.5 | -13.7 | 12.2 | outflow |
| WELL-4 | 29 | -750 | 29 | -750 |  |  | 13.9 |  |  |  | 113.8 | recharge/downflow |
| WELL-5 | 158 | -650 | 154.7 | -2595 | 13.3 | -1700 | 295.2 | 10.9 | -159.8 |  | 123.6 | outflow |
| WELL-6 | 220.5 | -550 | 126.1 | -2359 | 98.1 | -1900 | 489.8 | 7.1 | 13 | -328.5 | 70 | outflow |
| WELL-7 | 176.7 | -650 | 144.7 | -2762 | 46 | -1700 | 292.8 | 14.1 | -113.7 |  | 97.1 | outflow |
| WELL-8 | 93.1 | -2716.1 | 93.1 | -2716.1 | 4.5 | -1300 | 84.6 | 21.4 |  |  | 104.1 | recharge/downflow |
| WELL-9 | 217.7 | -750 | 161.6 | -2427.1 | 57.7 | -2250 | 336.1 |  | -84.1 | -496.1 | 87.8 | outflow |
| WELL-10 | 268.7 | -250 | 268.5 | -350 |  |  | 691.7 |  | 164.7 | 45.6 | 2.6 | upflow |

All values `[obs]` computed from the targets table with the default definitions; regimes follow the first-match rule and are `[interp]`. Near-boiling flag (margin below 5 degC): WELL-10.

Figures: ![well map](figures/well_map.png) *F1, base map and section lines, `[obs]`.*

![profile panels](figures/profile_panels_All.png) *F2, all wells on common axes, `[obs]`. Individual profiles: `figures/profile_<well>.png`.*

![temperature bands](figures/maps_temperature_bands.png) *F3, temperature deviation from the field median per 500 m band, symbols only, `[obs]`.* An interpolated companion exists (`../Additional_Output/figures/maps_temperature_interpolated.png`, `[interp]`); no value in this report is taken from it.

![section C](figures/section_C.png) *F4, temperature on line C through WELL-2, WELL-10, WELL-3 and WELL-6, colour only between neighbouring wells, `[obs]` with interpolation inside the dashed envelope `[interp]`.* Sections A and B are `figures/section_A.png` and `figures/section_B.png`; interpolated companions are in `../Additional_Output/figures/` (`[interp]`).

![P-T state](figures/PT_state.png) *F5, all points against the saturation curve, `[obs]`.*

Findings: the shallow temperature gradients are steep in the hot cluster (W10 691.69 degC/km, W2 622.2 degC/km, W3 680.41 degC/km) `[obs]`, which is the signature of a conductive cap `[interp]`. The 200 degC isotherm is at 45.56 mRL in WELL-10, -80.97 mRL in WELL-2, -13.72 mRL in WELL-3 `[obs]`. Deep gradients are low where defined (12.11 in W3, 10.89 in W5, 7.14 in W6, 14.06 in W7, 21.37 in W8 degC/km) `[obs]`, which is the thermal state below the outflow `[interp]`. WELL-1 has no inversion, Tmax of 118.6 degC at its total depth, and a conductive regime `[obs]`.

## 4. Pressure structure

Pressure minus the feed-zone trend by 500 m band (`T_P_at_elevation_bands.csv`, bands inside the trend's elevation range; wellbore pressure away from feed zones, context only):

| well | band_top_mRL | band_bottom_mRL | n_points | P_mean_bar | P_minus_trend_bar |
|---|---|---|---|---|---|
| WELL-1 | -500 | -1000 | 5 | 89 | -8.91 |
| WELL-1 | -1000 | -1500 | 4 | 143.2 | -2.73 |
| WELL-1 | -1500 | -2000 | 2 | 170.1 | -1.26 |
| WELL-2 | -500 | -1000 | 6 | 98.3 | 0.47 |
| WELL-2 | -1000 | -1500 | 2 | 137.8 | 0.77 |
| WELL-2 | -1500 | -2000 | 4 | 186.8 | 0.37 |
| WELL-3 | -500 | -1000 | 6 | 98.9 | -0.33 |
| WELL-3 | -1000 | -1500 | 2 | 136.9 | -0.13 |
| WELL-3 | -1500 | -2000 | 3 | 182.1 | 0.46 |
| WELL-4 | -500 | -1000 | 4 | 91.2 | 1.84 |
| WELL-5 | -500 | -1000 | 5 | 95.3 | -2.55 |
| WELL-5 | -1000 | -1500 | 3 | 140.5 | -0.17 |
| WELL-5 | -1500 | -2000 | 4 | 178.2 | 0.53 |
| WELL-6 | -500 | -1000 | 5 | 97.1 | -0.73 |
| WELL-6 | -1000 | -1500 | 3 | 135.1 | 0.27 |
| WELL-6 | -1500 | -2000 | 3 | 183.6 | 1.93 |
| WELL-7 | -500 | -1000 | 6 | 94.8 | -1.35 |
| WELL-7 | -1000 | -1500 | 3 | 141 | 0.33 |
| WELL-7 | -1500 | -2000 | 3 | 183.3 | 1.63 |
| WELL-8 | -500 | -1000 | 5 | 95.8 | -2.09 |
| WELL-8 | -1000 | -1500 | 3 | 137 | 2.14 |
| WELL-8 | -1500 | -2000 | 3 | 188.9 | 7.23 |
| WELL-9 | -500 | -1000 | 7 | 96 | -0.27 |
| WELL-9 | -1000 | -1500 | 2 | 137.1 | 0.02 |
| WELL-9 | -1500 | -2000 | 3 | 182.1 | 0.43 |

![pressure bands](figures/maps_pressure_bands.png) *F3, pressure deviation from the trend per band, `[obs]` relative to a fitted `[interp]` trend.* Section figures `figures/section_<line>_P.png` show the same quantity (`[obs]`/`[interp]`).

**Hydrostatic windows** (`hydrostatic_check.csv`, `hydrostatic_summary.csv`): single-phase liquid intervals with boiling margin at least 10 degC, windows of at least 300 m closed at feed zones or the casing shoe, measured pressure change compared with IF97 liquid density integrated over the measured temperatures.

| band | group | n_windows | total_length_m | ratio_min | ratio_median | ratio_max | rho_implied_min | rho_implied_max |
|---|---|---|---|---|---|---|---|---|
| cased | all wells | 9 | 6771 | 1.02 | 1.175 | 1.551 | 1020.757 | 1340.927 |
| cased | cold wells (Tmax<100 C) | 2 | 1906 | 1.02 | 1.033 | 1.046 | 1020.757 | 1036.234 |
| cased | hot wells | 7 | 4865 | 1.061 | 1.207 | 1.551 | 1037.093 | 1340.927 |
| open | all wells | 16 | 15066.2 | 0.994 | 1.02 | 1.161 | 867.187 | 1003.879 |
| open | cold wells (Tmax<100 C) | 2 | 1966.1 | 0.994 | 1.007 | 1.02 | 978.928 | 1003.879 |
| open | hot wells | 14 | 13100.1 | 0.998 | 1.021 | 1.161 | 867.187 | 962.669 |

- Open hole: ratios 0.994 to 1.161, median 1.02, implied densities 867.187 to 1003.879 kg/m3 `[obs]`. The rounding uncertainty of each ratio is about 0.003 or less (column `ratio_rounding_unc`).
- Cased hole: ratios 1.02 to 1.551, implied density up to 1340.927 kg/m3 `[obs]`. The cold wells (Tmax below 100 degC) give a field-wide component with median ratio 1.033 in cased hole and 1.007 in open hole; this is a possible datum or convention issue, not physical overpressure `[interp]`. Hot wells exceed it in cased hole (median 1.207).

**Unexplained super-hydrostatic intervals** (unresolved; no explanation is stated as fact).

1. *Pattern* `[obs]`: every hot well shows cased-hole ratios above 1 by far more than the rounding; the excess tends to be larger where the cased window spans a larger temperature range; open-hole ratios are mostly near 1 and are highest in the first open windows of WELL-2 and WELL-3 (see `hydrostatic_check.csv`). Windows that span the shoe are assigned to the band holding most of their length (`spans_shoe` column).
2. *Candidate causes* `[interp]`: (a) a measurement or processing effect in the shallow part of the pressure survey (for example depth or elevation scaling, or non-static wellbore conditions during the run). It would be tested by a repeat pressure run with a second tool, a depth check and the shut-in history. (b) A real pressure excess in the formation that the cased well column reflects through its feed zones. It would be tested by feed-zone pressures at several depths against a wellhead pressure record. Neither is established.
3. *Bound on datum and unit error*: the open-hole ratio range 0.994 to 1.161 bounds any datum, gravity or unit error, because such errors would act at every depth. Two-phase fluid would lighten the column, not make it heavier, and no point is two-phase.
4. No structural conclusion (permeability or upflow location) is drawn from this anomaly.
5. *Calibration treatment* (separate from cause): pressure targets exist only at feed zones, so the affected band gets no pressure weight whichever cause is correct.

## 5. Conceptual model

![conceptual model](figures/conceptual_model.png) *F6, plan view and section B. Solid markers are observed; dashed shapes and arrows are inferred. `[interp]`.*

| # | Element | Supporting observation | Claim type |
|---|---|---|---|
| 1 | Upflow near WELL-10 | WELL-10 hottest (268.7 degC), still 268.5 degC at TD, no inversion, min margin 2.65 degC (near-boiling), regime upflow; it lies 226.0 m from Fault 3. Alternative: the upflow is beneath WELL-2 (its Tmax is 266.9 degC at -550.0 mRL). Deciding data: a deep survey of WELL-10 and WELL-2. | interp (supported by obs) |
| 2 | Lateral outflow from the hot cluster toward the south, east and north-east | Inversions of 30.9, 86.9, 98.1, 46.0, 57.7 degC at WELL-2, 3, 6, 7, 9; Tmax falls to 158.0 degC at WELL-5 and 118.6 degC at WELL-1 with the maximum deepening to -750.0 mRL at WELL-9. Direction from the temperature pattern only; no flow measurement. | interp |
| 3 | Cold downflow or recharge at WELL-4 and WELL-8 | WELL-4 Tmax 29.0 degC to -750.0 mRL; WELL-8 Tmax 93.1 degC at TD, regime recharge/downflow. WELL-4 is 50.0 m from Fault 3; WELL-8 is 235.0 m from the Tarawera River. Possible surface-water recharge or fault-guided cold flow; the data cannot choose. | obs (profiles), interp (cause) |
| 4 | Conductive cap over the hot cluster | Shallow gradients 691.69, 622.2, 680.41 degC/km at WELL-10, 2, 3; 200 degC at 45.56, -80.97, -13.72 mRL. | obs (gradients), interp (cap) |
| 5 | Cool eastern margin | WELL-1: Tmax 118.6 degC at TD, no inversion, regime conductive. | obs |
| 6 | Faults close to the hot and cold wells | WELL-2 is 125.0 m, WELL-10 226.0 m and WELL-4 50.0 m from Fault 3; WELL-6 is 113.0 m from Fault 1. Faults as pathways is a possibility; no data show fault permeability. | interp |
| 7 | Deep pressure connected across the field | Feed-zone pressures of all wells within 2.46 bar of one trend over -1910.0 to -260.0 mRL. | obs (residuals), interp (connection) |

## 6. Recommended calibration set-up

- **Targets.** `NS_calibration_targets.csv` has 266 survey points with temperature and pressure, block, layer, flags and weights; `feedzones.csv` has 18 feed zones; `T_P_at_layer_centres.csv` has interpolated values at model layer centres inside each survey range.
- **Weights** (`[assumption]` defaults): temperature weight = location factor x confidence factor. Location: above model surface 0; within 30 m of the wellhead or in the top block 0.3; feed zone 1.0; behind casing 0.5; open hole inside an isothermal section (at least 300 m within 5 degC) 0.5; other open hole 0.8. Confidence factors high 1.0, medium 0.75, low 0.5. Pressure weight is non-zero only at feed zones: quality factor x confidence factor.
- **Heat and mass.** Heat input is needed near WELL-10 (element 1); mass and heat leave the hot cluster laterally in an outflow layer (element 2); cold water must enter near WELL-4 and WELL-8 (element 3). These are `[interp]`.
- **Permeability structure the data imply** `[interp]`: a permeable lateral layer at the elevations of the temperature maxima; low-permeability cap over the hot cluster; no value for any permeability is implied by the data.
- **Boundary requirements**: a deep pressure state consistent with the feed-zone trend; shallow pressures are not constrained by the data (section 4). The water level is extrapolated from three shallow points and is listed per well in `well_summary.csv` (`water_level_mRL`).

## 7. Data quality issues and open questions, ranked by effect on calibration

1. **Super-hydrostatic cased-hole pressure gradients** (section 4): unresolved; affects all shallow pressure behaviour. Request repeat surveys or the survey method.
2. **Pressure trend rests on two verified wells** (WELL-2, WELL-3), both in the hot cluster: the medium-confidence verdicts for seven wells depend on it. A gauge reading before production at another well would test it.
3. **Survey date label (2015-07-29) versus first production (2014-01-01)**: the surveys of WELL-2 and WELL-3 match 2014 readings, so they look pre-production; confirm the true survey date.
4. **WELL-9 gauge misses by 2.05 bar** and **WELL-10's gauge postdates the survey**; the natural-state status of both rests on the trend.
5. **WELL-5 is an injector hotter than its injectate**: confidence low; hidden cooling cannot be excluded.
6. **Wellhead elevations below the model surface** (section 1, item 7), and WELL-1 records pressure above atmospheric at its wellhead.
7. **WELL-4 design versus track** (liner bottom far below track end) and **partial surveys** at WELL-4 and WELL-10; WELL-10 is not surveyed below -350 mRL, so the deep temperature below the hottest well is unknown.
8. **Single survey per well**, blank source and comment fields, and the WELL-10 feed-zone tag `Synthetic` (treated as the lowest quality).
9. WELL-8 and WELL-9 are deviated (horizontal deviation 999.7 m and 867.6 m); positions in the targets table follow the track.

## 8. Output file index

**`Output/Calibration_Input/`**: `NS_data_interpretation.md` (this report); `NS_calibration_targets.csv`; `feedzones.csv`; `T_P_at_layer_centres.csv`; `well_summary.csv`; `figures_index.csv`; `figures/` (F1 well map; F2 profiles per well and `profile_panels_All.png`; F3 band maps; F4 sections A, B, C for T and P; F5 `PT_state.png`; F6 `conceptual_model.png`; F7 `gauge_check.png`).

**`Output/Additional_Output/`**: `input_inventory.csv`; `pressure_consistency_check.csv`; `hydrostatic_check.csv`; `hydrostatic_summary.csv`; `well_geometry_check.csv`; `T_P_at_elevation_bands.csv`; `integrity_checks.csv`; `dat_vs_json_crosscheck.csv`; `injector_test.csv`; `ns_verdicts.csv`; `pressure_trend.csv`; `feedzone_pressure_trend_residuals.csv`; `parameters.csv`; `section_lines.csv`; `figures/` (interpolated companions, `[interp]`); `run_console_log.txt`; `acceptance_check.txt`; `process_log.md`.

