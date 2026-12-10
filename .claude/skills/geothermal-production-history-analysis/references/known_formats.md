# Known formats

**Hypotheses, not facts.** These describe formats seen in the teaching dataset this skill was drafted against (a 10-well synthetic field, history 2014-01-01 to 2024-12-31). Confirm each one against the actual files and record any mismatch in the process log. If a file does not match, trust the file.

## Structured well files (JSON, one per well)
- Keys seen: `Well_Name`, `AUT2_Name`, `Production_Generator_Name`, `Reinjection_Generator_Name`, `Condensate_Reinjection_Generator_Name`, `Feed_Zones`, `Well_Track`, `Well_Design`, `Downhole_Temperature`, `Downhole_Pressure`, and, only where relevant, `Production_Mass_Flow`, `Transient_Enthalpy`, `Transient_Pressure`, `Injection_Mass_Flow`, `Injection_Enthalpy`. Presence of a key defines the well's role (producer, injector, monitor). Test it, do not assume it from the name.
- `Production_Mass_Flow`, `Transient_Enthalpy`, `Injection_*`: `{"Units": {...}, "Source": "", "Comment": "", "Data": {"dd/mm/yyyy": value}}`. Flow is kg/s, enthalpy kJ/kg. Production flow is **positive** here.
- `Transient_Pressure`: keyed by elevation string (mRL) first, then the same `Units/Source/Comment/Data` block. Pressure is bar. Cadence is annual and the elevation sits at a feed zone.
- `Downhole_Pressure`, `Downhole_Temperature`: keyed by survey date, then `Data` keyed by elevation string. Every survey in the sample carries the same date label.
- `Feed_Zones.Data`, `Well_Track.Data`, `Well_Design.Data` hold list entries stored as strings. Parse with a literal evaluator. Feed-zone top and bottom are labelled "m" but are elevations in mRL.
- Feed-zone quality tags seen: LOW, MEDIUM, HIGH, and one non-grade tag ("Synthetic"). Report each tag and how it was mapped.

## Plain-column files (`.dat`)
- Two whitespace-separated columns: time in years since **2014-01-01**, then the value. Time steps of 1/12 year against irregular calendar dates differ by up to about 0.004 year (about 1.5 days) from the JSON dates at 365.25 days per year. This is a convention difference.
- **Production mass flow is negative** in `.dat` (generation-rate convention) and positive in the JSON. Injection flow is positive in both. Enthalpy and pressure are unsigned. Time, values and sign all matched the JSON once the sign was accounted for.
- Naming: `Well<N>_production_mass_flow.dat`, `Well<N>_transient_enthalpy.dat`, `Well<N>_<elevation>_transient_pressure.dat` (elevation in the file name), `Well<N>_injection_mass_flow.dat`, `Well<N>_injection_enthalpy.dat`, `Well<N>_downhole_pressure.dat`, `Well<N>_downhole_temperature.dat`. WELL-10 is irregular: `Wel10_...`. Match by content and well name, and report irregular names.
- Downhole `.dat` files are `value elevation_mRL` pairs, the same layout as natural-state files, with no date.

## Production-history workbooks (`Parameters/ProductionHistory/<run>/`)
- `..._Production_<run>.xlsx`, `..._Reinjection_<run>.xlsx`, `..._Monitor_<run>.xlsx`: one sheet per well, sheet name equals the well name.
- Production and reinjection sheets: `Well Name`; production sheets also `Well Type` (a four-letter simulator code, record verbatim); then a table `Date | Feedzone 1 … | Total` giving the share of flow per feed zone, shallowest first. Dates are Excel serials (41640 = 2014-01-01). Only one allocation row (the start date) was seen, so the allocation is constant in time. State this, since allocation may change in other datasets.
- Monitor sheets: `Well Name`, a note that defined feed zones are included automatically, and an `Elevation` header with no listed elevations. Monitor wells therefore get their feed zones only.

## Field totals (`Area_data.json`)
- `Total.Steam_Mass_Flow` (kg/s) and `Total.Power_Output` (MW), `dd/mm/yyyy`, monthly. No Source or Comment.
- Steam flow closes with per-well mass flow times steam fraction at the separator pressure (see `integrity_and_balance.md`), and power equals steam flow divided by the steam-to-power factor in the run set-up.

## Run set-up (`currentPRSetup.json`)
- `parameters`: `startyear`, `endyear`, time-stepping, `simulator`, `separator_pressure` (Pa, here 550000), `steam_to_MW_kgsMW` (kg/s of steam per MW, here 2.3).
- Treat as the project's stated conventions. Convert Pa to bar.

## Plotting configs (`Data/Plotting/*.json`)
- Lists of series pointing at data files with absolute paths on another machine. They reveal which model generator names pair with which files. They are not data and the paths will not resolve.

## Model and mapping (reference or geometry)
- Grid, `*_wells.json` (well-to-block with intervals and weights), boundary conditions, rock types and natural-state files (`*_NS_*.dat`, `*.incon`) are as in `geothermal-data-analysis`. Grid and well-to-block files are geometry authority. Rock types, boundary conditions and the natural-state state are **reference model, context only**.
- `Mapping.json`: ragged river and shoreline arrays, single-polyline faults.
