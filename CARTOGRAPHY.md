# Cartographic procedure (ArcGIS Pro; interactive, not scripted)

This restates the procedure described in the manuscript (Materials and Methods,
"Cartographic Layers"). It is documentation, not executable code.

1. Boundaries: Nigeria state boundaries from the Common Operational Dataset
   (HDX, COD-AB). Coordinate reference system for all maps: WGS 84 (EPSG:4326).
2. State case maps (Figure 4): join `derived/state_year_cases_clean.csv` to the state
   boundary attribute table by state name (names are already harmonized; check that all
   37 units join). Classify each year's count with the fixed manual classes
   0, 1–10, 11–40, 41–80, >80. The expected class of every state and year is listed in
   `derived/state_case_classes.csv`; after export, compare each map with this file.
3. Annual precipitation (Figure 7b–d): CHIRPS v2.0, 0.05°. 2023 and 2024 from the annual
   rasters; 2025 as the cell-by-cell sum of the monthly rasters (Raster Calculator).
   Fixed classes: ≤800, >800–1200, >1200–1600, >1600–2000, >2000 mm.
4. Elevation (Figure 7a): SRTMGL1 v003 tiles, mosaicked and clipped to Nigeria;
   continuous colour ramp.
5. Lithology (Figure 6b): Africa Surface Lithology (USGS/TNC, distributed by RCMRD),
   3 arc-seconds, unique-value symbology (19 classes; "n/a" = no information).
6. Land use (Figure 6a): ORNL DAAC Annual Land Use and Urban Land Cover (2016–2020),
   unique-value symbology.
