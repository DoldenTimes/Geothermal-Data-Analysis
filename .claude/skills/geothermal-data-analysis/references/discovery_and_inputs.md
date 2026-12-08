# Discovery and inputs

## Inventory first
List everything in the input area and give each file or directory a role. Write the inventory as a table (path, role, note) in the supporting-output area, covering every file. Record any role you cannot fill and any file whose role is unclear.

## Generic roles
| Role | Typical content | Use |
|---|---|---|
| Well data (structured) | Track, casing/liner design, feed zones, T and P surveys, transient pressures, flow records | Primary data |
| Well data (plain copies) | Column-format copies of the same | Cross-check only |
| Mapping | Faults, rivers, lakes, coastlines, other surface features | Data |
| Well list / groups | Which wells exist and how they are grouped | Data |
| Model geometry | Grid, layers, ground surface | Geometry only |
| Well-to-block mapping | Which model block each point or feature falls in | Geometry authority |
| Reference model | Rock types, permeabilities, boundary conditions, results, configuration | Context only, never evidence |
| Out of scope | Production, injection and forecast models, anything unneeded | Do not read |

Roles are found from content, not names. Several formats and naming patterns may coexist, and irregular names should be reported. Treat reference-model files as context, and say so whenever you describe them.

## Parsing cautions
- Values may be stored as strings holding lists or tuples; parse with a literal evaluator, not by hand or `eval`.
- Labels can mislead. A field called "m" may be an elevation, and a "depth" may be measured from a different datum. Establish the datum and sign convention for every vertical coordinate before combining sources.
- Dated dictionaries may be keyed by date then by elevation as a string.
- Ragged arrays (lists of separate segments) are common for rivers and coastlines.
- Grid files are parsed by section and whitespace, not fixed width. Confirm how layers, surface elevation and block names are defined by reading the file and any documentation, then validate that layers tile without gaps.
- Transient files may use time since an unstated reference date. Recover it by matching series against structured data and record it.
- Where a model surface is given per column, use that value for ground level; do not substitute the top of the block containing the wellhead.

## Provenance
Read every source, comment and quality field and report what they say, including labels bearing on trust (for example survey quality, measurement conditions, data origin). Reproduce them in the report; do not silently drop them.

## Confirm formats against the files
Any format description you were given or assumed is a hypothesis. Verify it on real files and record every mismatch in the log.

## Cross-source checks
Where the same quantity exists in two sources (structured versus plain-column copies), compare every point and report differences, even if small.
