# Environment Agency LiDAR, 1 m, for the Carlisle domain

Source data for the 1 m Carlisle cases (`carlisle_peak_1m`,
`carlisle_peak_1m_sgs`; docs/TEST_CASES.md §3a). Only this README is in
the repository; the data are fetched into this folder (git-ignored).

## Dataset

- **Product:** LIDAR Composite Digital Terrain Model (DTM) – 1m, the **2022**
  composite (Environment Agency; Defra Data Services Platform dataset
  `13787b9a-26a4-4775-8523-806d13af58fc`,
  https://environment.data.gov.uk/dataset/13787b9a-26a4-4775-8523-806d13af58fc).
  "Produced by the Environment Agency in 2022 … from a combination of our
  Time Stamped archive and National LIDAR Programme surveys"; surveys from
  6 June 2000 to 2 April 2022; bare-earth, bridges and other surface objects
  removed; ±15 cm RMSE vertical; British National Grid (EPSG:27700), heights
  in metres above Ordnance Datum Newlyn (OSTN15).
- **Surveys used here** (the tiles' `*_Metadata.gpkg`, layer
  `lidar_used_in_merging_process`): the whole domain is one National LIDAR
  Programme flight, polygon `P_10627`, flown 7 February – 18 March 2020
  (`P_10626`, flown 31 Dec 2019 – 7 Feb 2020, covers only the southern
  250 m of the two southern tiles, outside the domain).
- **Licence:** Open Government Licence v3.0
  (https://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/).
- **Attribution:** © Environment Agency copyright and/or database right 2022.
  All rights reserved.

## Route (no account needed)

The Defra survey download, https://environment.data.gov.uk/survey, serves
each OS 5 km tile as a zip:

```
https://environment.data.gov.uk/tiles/collections/survey/lidar_composite_dtm/2022/1/<TILE>
```

`<TILE>` as NY3550 (= NY35se). The domain (338495–343250 × 554700–557760 m)
with a ~500 m margin needs NY3550, NY3555, NY4050, NY4055. Tiles for an area
are listed by `POST https://environment.data.gov.uk/tiles/collections/survey/search`
with a GeoJSON polygon (WGS 84) as the body. The same layer is also served by
OGC WCS
(https://environment.data.gov.uk/spatialdata/lidar-composite-digital-terrain-model-dtm-1m/wcs,
coverage `13787b9a-26a4-4775-8523-806d13af58fc__Lidar_Composite_Elevation_DTM_1m`),
but its GetCoverage answered 429 (rate limit) on 2026-12-21.

Fetched 2026-12-21 with

```bash
python cases/scripts/fetch_ea_dtm.py test/carlisle/ea_dtm_1m 338000 554000 344000 558500
julia --project=. cases/scripts/mosaic_dem.jl \
    test/carlisle/ea_dtm_1m/Carlisle_EA_DTM_1m_2022.tif 338000 554000 344000 558500 \
    --crs-from test/carlisle/Carlisle_LiDAR_5m_mean.tif test/carlisle/ea_dtm_1m/tiles
```

## Files

| File | Size | |
|---|---|---|
| `zips/lidar_composite_dtm-2022-1m-NY{3550,3555,4050,4055}.zip` | 251 MB | as downloaded |
| `tiles/NY??{ne,nw,se,sw}_DTM_1m.tif` (+ `.tfw`, `.tif.xml`, `_Metadata.gpkg`) | 255 MB | 5000 × 5000 Float32, nodata −3.4e38 |
| `Carlisle_EA_DTM_1m_2022.tif` | 57 MB | the mosaic, 338000–344000 × 554000–558500 (6000 × 4500 pixels of 1 m on the integer-metre grid), Float32, nodata −9999 (none), DEFLATE; CRS copied from `Carlisle_LiDAR_5m_mean.tif` (BNG + ODN height) |
| `vintage_check/` | 2.7 GB | other EA products for the same tiles (2022 composite at 2 m; time-stamped DTMs 2002, 2005, 2009, 2013, 2016; NLP 2020), used once to date the 5 m DEM (below); not needed by the cases |

SHA-256 of the mosaic: `f38f1ced93850fb11d6b8ab5097bf10623410c433c8ee2cd109ef7730215f720`.

## Against `Carlisle_LiDAR_5m_mean.tif`

The 1 m DTM averaged over each 5 m pixel of the 5 m DEM (582 012 pixels),
minus the 5 m DEM:

- **Off the Eden channel** they agree to a few cm: median −0.013 m, MAE
  0.074 m, 71 % of pixels within 5 cm. The 5 m DEM is not a mean of this DTM
  (nor of the 2 m composite, nor of the 2020 NLP survey alone, which make the
  same numbers). It agrees best with the 2016 0.5 m time-stamped survey where
  that covers (79 % of the domain: MAE 0.049 m, 86 % within 5 cm; 2020: 0.061
  m, 80 %), then 2013 (50 %: MAE 0.064 m); 2009 and 2002 are 0.15–0.16 m off.
  It is most likely an earlier EA composite of those surveys.
- **In the Eden channel** the 5 m DEM has a bed burnt in: 18 187 pixels
  (0.45 km², one connected channel with the mouths of the Caldew, Petteril
  and small becks) are 2.09 m (median) lower than the DTM, whose channel is
  the water surface of the 2020 flight (flat, e.g. 10.35 m against a 8.2 m bed
  at x = 340500). Every survey's channel is a water surface (2009: +1.10 m,
  2016: +1.37 m above the 5 m DEM's bed). The upper Caldew and Petteril are
  not burnt in the 5 m DEM (within ±0.25 m of the DTM).
- **Bridges and structures**: the DTM has bridges removed; the 5 m DEM keeps
  some decks, e.g. a bridge across the Eden ~50 m north of the `main` inflow
  point (342695, 557560; probably the M6's), crossings along the linear
  embankment that runs south-east from it to the eastern edge, and
  structures around Citadel station (−1.3 to −4 m clusters near
  340000–340200, 555400–555700). Elsewhere, scattered building-sized
  differences of ±1–4 m (presumably demolition, new building and earthworks
  between the surveys).
- 1 364 pixels agree to 0.1 mm; corr 0.9966; overall rms 0.47 m (the channel).

The cases therefore burn the 5 m DEM's Eden channel into the DTM
(`cases/scripts/burn_channels.jl`, d > 0.25 m in groups of ≥ 1000 5 m
pixels: 18 187 pixels, 0.86 Mm³ below the DTM), so that both DEMs carry the
same channel; the bridge north of the inflow is left out (the DTM's water
surface, ~2 m above the burnt bed, is upstream of the inflow).
