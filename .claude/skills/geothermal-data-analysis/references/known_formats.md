# Known formats

**Hypotheses, not facts.** These describe formats seen in this family of datasets. Confirm each one against the actual files and record any mismatch in the process log. If a file does not match, trust the file.

## Model grid file (MULgraph-style)
- Sections are read by whitespace, not fixed width. Vertex lines may have no space between name and coordinates, so a regular expression may be needed.
- **Layer section.** Each line is `index  bottom_elevation  centre_elevation` (mRL). Line 0 gives the top surface. Layer *i* runs from the bottom of layer *i*−1 down to its own bottom, so layers tile the grid with no gaps. Verify this.
- **Surface section.** Gives the ground-surface elevation of each column. `model_surface_mRL` is the column's value here. It is not the top of a layer or of the block containing the wellhead. If a column has no entry, use the top of the grid (layer line 0) and say so.
- **Block names** are the column name followed by the layer number.

## Well-to-block file
For each well: the blocks along the track with elevation intervals, the block or blocks of each feed zone in feed-zone order, and interpolation weights. It is the authority for block assignment. If your own point-in-polygon search disagrees, find out why before using either, and suspect your own code first.

## Well data files (JSON)
- Some list entries are stored as strings, for example `"[top, bottom, 'QUALITY']"`. Parse with a literal evaluator.
- Feed-zone top and bottom may be labelled "m" but be elevations in mRL. Check against the track range.
- Survey dictionaries are keyed by date, then by elevation as a string.
- Read every source, comment and quality field and report it.

## Plain-column files
- Survey files have two columns, `value elevation_mRL`.
- Transient files have two columns, time in years since a reference date, and value. Recover the reference date by matching the series against the JSON, and record it.
- File names do not always follow one pattern. Match files to wells by content and name, and report irregular names.
- Sign conventions can differ from the JSON (for example flows). Compare after accounting for them and record the convention.

## Mapping file
River and shoreline entries may be lists of separate segments (ragged arrays). Fault entries are single polylines. Use feature names as given.
