# Discovery and inputs

## Inventory first
List everything in the input area and give each file or directory a role. Write the inventory as a table (`role, path, note`) in the supporting-output area, covering every file. A directory row covers everything inside it. Record any role you cannot fill and any file whose role is unclear.

## Generic roles
| Role | Typical content | Use |
|---|---|---|
| Operating records (structured) | Per-well production and injection mass flow, enthalpy, wellhead or flowing pressure, chemistry, status, with dates | Primary data |
| Operating records (plain copies) | Column-format copies of the same, often time in years since a reference date | Cross-check only |
| Transient pressure | Downhole gauge or computed feed-zone pressure over time, one series per well and elevation | Primary data (target) |
| Downhole surveys | Pressure and temperature profiles with a survey date, taken at any time | Primary data, epoch to be tested |
| Feed-zone allocation | Share of each well's flow taken from each feed zone, by date | Primary data (forcing detail) |
| Monitor-well list | Wells with no flow, observed at feed zones or listed elevations | Primary data |
| Field totals | Steam flow, power, total mass, by date | Primary data (balance check and target) |
| Well design and tracks | Track, casing, feed zones | Data |
| Well list / groups, mapping | Wells, groups, faults, water bodies | Data |
| Model geometry, well-to-block mapping | Grid, layers, surface, blocks per well and feed zone | Geometry authority |
| Prior natural-state analysis | Calibration targets, verdicts and confidences from the natural-state stage | Derived evidence, cite and keep confidence |
| Run set-up | History period, separator pressure, steam-to-power factor, time stepping, simulator | Conventions (see below) |
| Reference model | Rock types, boundary conditions, initial conditions, natural-state results, simulated history | Context only, never evidence |
| Plotting configs | Series definitions that point at other files, often with absolute paths from another machine | Pointers only. Use them to learn which files the author paired, never as data |
| Out of scope | Forecast scenarios, anything unneeded | Do not read |

Roles are found from content, not names. Several naming patterns may coexist (for example `Well3_...` and `Wel10_...`), and irregular names should be reported. A set-up file may supply conventions (separator pressure, conversion factors, start year) that the analysis must use or explicitly override. Quote them with their source.

## Parsing cautions
- Values may be stored as strings holding lists or tuples. Parse with a literal evaluator, not `eval`.
- Dated dictionaries are keyed by date string (check the day/month order against the declared format, for example `dd/mm/yyyy`) and may be nested by elevation as a string.
- Spreadsheet dates may be serial numbers. Establish the epoch (for example serial 41640 is 2014-01-01 in the 1900 system) by matching to another source, and record it.
- Plain time columns are often decimal years since an unstated reference. Recover the reference and the year-length convention by matching against dated records, and record both. Month steps of exactly 1/12 year against irregular dated records are a convention difference, not an error (see `integrity_and_balance.md` for tolerance).
- Series of different cadence coexist (monthly flows, semi-annual enthalpy, annual pressure). Never resample silently. State the interpolation or hold rule wherever series are combined.
- Sign conventions differ between sources, commonly mass flow stored negative for production in simulator-style files and positive in structured data. Establish the sign of every source and normalise once (see `output_contract.md`).
- A column called "m" or "depth" may be an elevation. Establish the datum and sign of every vertical coordinate.
- Feed-zone proportions list the shallowest zone first. Confirm the order matches the well's feed-zone list and that each row sums to 1 within rounding.
- A well-type code in a workbook (for example a four-letter generator type) is a simulator instruction. Record it verbatim and do not interpret it unless documented.

## Provenance
Read every source, comment and quality field and report what they say, including labels bearing on trust (data origin such as "synthetic", survey quality, comments). Reproduce them in the report. Do not silently drop them. Empty source and comment fields are themselves a finding, so say so once.

## Confirm formats against the files
Any format description you were given or assumed is a hypothesis. Verify it on real files and record every mismatch in the log.

## Cross-source checks
Where the same quantity exists in two sources, compare every point (after unit, sign and time normalisation) and report differences, even if small.
