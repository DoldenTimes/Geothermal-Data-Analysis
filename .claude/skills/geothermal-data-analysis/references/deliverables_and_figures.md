# Deliverables and figures

## Structure comes from the contract
Use the folders, file names, column lists and formats the project specifies. If none are specified, propose a simple layout and record it:
- one area for what the calibrator needs (report, targets, summary tables, standard figures, an index of them);
- one area for everything else (inventory, checks, intermediate tables, extra figures, console log, process log).

If a location is unclear, put the file in the supporting area. Write nothing loose at the top of the output folder.

## Minimum content, whatever the schema
| Deliverable | Must hold |
|---|---|
| Report | Conclusions with actions, data and provenance, temperature structure, pressure structure, conceptual model, calibration set-up, data issues ranked by impact, file index |
| Targets table | One row per survey point: position, elevation, T, P, Tsat, boiling margin, model block, feed-zone and casing flags, confidence, weights and their reasons |
| Feed-zone table | Quality tag, survey T, P, boiling margin, block, weights |
| Layer-centre table | T and P at model layer centres, interpolated only |
| Well summary | Characteristics per well (see interpretation) with verdict and confidence |
| Checks | Pressure consistency (gauge test), hydrostatic windows, well geometry versus surface and mapped features |
| Figures | Standard set below, plus an index stating what each shows and its claim type |
| Process log | Request verbatim, rules applied, steps, errors and fixes, acceptance output, departures |

Fixed row order helps comparison between runs: wells in the order of the well list, then top down.

Write text outputs as UTF-8 with `\n` line endings. Use ISO dates and 1-based indices. Avoid timestamps except one in the report header.

## One script
A single script run from the project root should recreate every deliverable, including the report, inventory and every figure. The process log is the only hand-written output.

## Standard figure set **[default]**
| Figure | Purpose |
|---|---|
| Base map | Grid, extent, faults, water, wellheads, tracks, well labels, section lines |
| Well profiles | Per-well T and P panels with shoe, feed zones, surface, Tsat line, isotherm crossings, boiling intervals; plus small multiples per group |
| Elevation-band maps (T and P) | Lateral structure at depth without interpolation: symbols at each well's track position per 500 m band, classed deviation from field median or hydrostatic trend, open circles where no data |
| Data section (T and P) | Section through the hottest wells with the data envelope colour-filled, isotherms inside it, no-data hatched, features crossing the line |
| P-T state | All points against the IF97 saturation curve, stopping at the critical point; feed zones distinguishable |
| Conceptual model | Plan and section with numbered, keyed elements |
| Gauge check | Transient pressure per gauged well versus survey value, precision band, production dates |

## House style
- One base layer for plan views: grid, extent (dashed), faults (black, named), water (blue), wellheads, tracks; equal aspect, scale bar, easting and northing.
- One colour per well, in list order, used everywhere.
- Fixed colour scales: sequential for temperature from 0 to field Tmax rounded up to the next 50 °C; diverging (red hotter, blue colder, centred on zero) for differences.
- One elevation axis across all profile and section panels, from the highest wellhead to the deepest survey point, rounded outward to 100 m.
- Isotherms 50 °C apart, with 100 °C and 200 °C heavier.
- Data are markers, derived curves are lines; never draw a line through data without the points.
- No data, no colour: never colour outside the data envelope. Hatch unconstrained areas light grey labelled "no data", and leave air above the surface white.
- Interpretive elements look different from observed ones (dashed or outlined), and reference-model content appears only in separate figures titled "[reference model]".
- Legends outside the data area, labels on their wells without overlap, at least 150 dpi, titles stating what, where (elevation or line) and units.

## Interpolated companions
If a whole-field picture helps, produce interpolated versions in the supporting area only. Use linear interpolation on a Delaunay triangulation of the data, colour only inside the convex hull, title them "[interpolated, not data]", overlay the data and the standard envelope, and never use them as targets or the sole support for a claim.
