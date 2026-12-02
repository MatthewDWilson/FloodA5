# Globe viewers: CesiumJS and Giro3D

FloodA5 has one web globe viewer on two rendering engines: `--vis cesium`
(CesiumJS 1.147) and `--vis giro3d` (Giro3D 2.0.7 on three.js r180). Both
show a live run or a recorded one (`visualisation/web_replay.jl`, or a file
opened in the browser) with the same controls; the server always offers
both. This page compares them, to choose between them on evidence. Usage:
`USER_GUIDE.md` §6.2; protocol and configuration: `DATA_FORMATS.md` §6–§7.

## What is shared and what is not

Everything except drawing is shared (`visualisation/viewer-common/`): the
server and protocol, the controls and their behaviour (`js/app.js`,
`js/ui.js`), the mesh decoding, triangulation, cell lookup and colour maps,
the local-file reader, and the surface model — one mesh per surface, each
cell on its own vertices, per-frame values in float textures, the vertex
shader moving each vertex along the ellipsoid normal to $`\text{datum} + \text{depth}\ (+\ \text{offset})`$ (`js/surface.js`, GLSL used by both engines). An engine is a
thin adapter (`cesium/js/engine.js`, `giro3d/js/engine.js`; 165 and 367
lines at 0.9.3): viewer, basemaps, camera, picking, basemap heights, and its
version of `water.js`.

So the viewer's features work on both engines, including the recent ones:
the FloodA5 version after the logo and the pointer's latitude/longitude
(0.9.1), real-time (1:1) playback (0.9.1), smooth surfaces (0.8.14),
smooth playback and shading without facets (0.9.3), and basemaps and terrain
from `basemaps.json` (0.9.5). The exception is boat mode (0.9.4), which only
the Giro3D engine offers (below). Smooth playback blends
the two frames either side of the playback time in the vertex shader (frame
$`k`$ in texture slot $`k \bmod 2`$), paced by `js/interp.js`.

## Measurements

Carlisle, `test/case_runs/carlisle_peak_fine/runs/cart5_swe.h5` (582,012
cells, 112 frames), headless Edge on an RTX 4000 SFF Ada (Direct3D 11),
`visualisation/viewer-common/tools/smoke.mjs`; 0.8.4, 2026-11-25:

| | CesiumJS 1.147 | Giro3D 2.0.7 |
|---|---|---|
| Page start → first frame (empty browser cache, OSM) | 10.1–10.2 s | 6.6–7.9 s |
| Mesh decode + surfaces | 4.3–7.5 s | 4.0–5.5 s |
| Change of frame, data already in the browser | 6.2 ms | 5.8 ms |
| JS heap after loading | 446 MB | 379 MB |
| Vertical offset estimate, Google tiles (A5 run, 302 cells) | 52.2 m (p10 52.0, p50 52.6) | 52.4 m (p10 51.5, p50 53.0) |

Live (Carlisle A5 SGS, 29,902 cells, `-t 4`): both follow the run one frame
per second (frames 10 → 34–54 over 20 s, each rendered), status "running".

Smooth playback (0.9.3, CHANGELOG; headless Edge, `smoke.mjs`, 4 frames/s):
60 fps on the 30k-cell A5 mesh and on the 582k-cell 5 m mesh, both engines;
55–57 fps with the smooth surface on the 582k-cell mesh.

## Differences

| | CesiumJS | Giro3D |
|---|---|---|
| Delivery | One script from cesium.com (`FLOODA5_CESIUM_URL` for a local copy: offline) | ES-module packages from esm.sh (a dozen entries), pinned in an import map in `giro3d/index.html`; offline would need a local mirror or a bundle |
| Google Photorealistic 3D Tiles | Native (`createGooglePhotorealistic3DTileset`), Google Maps logo shown | 3d-tiles-renderer auth plugin (Cesium ion token or Google key); the viewer shows the Google Maps logo and the data providers (0.8.16) |
| Terrain | Cesium World Terrain (ion token); from `basemaps.json`: quantized-mesh tilesets, and Terrarium / Terrain-RGB tiles through the viewer's own heightmap provider (`cesium/js/layers.js`) | From `basemaps.json`: Terrarium and Terrain-RGB tiles in an `ElevationLayer`; no quantized-mesh (listed as unavailable). The ready-made Terrarium (AWS open data, no key) is from EA LiDAR in England, so in the DEM's datum (offset ≈ 0 at Carlisle) |
| Basemap heights for the offset | `sampleHeightMostDetailed` loads the detail it needs | Rays onto the loaded tiles: the viewer looks down over the domain and waits for the tiles first |
| Custom drawing | `CustomShader` on a glTF model built in the browser | Plain three.js mesh + `ShaderMaterial`: simpler, full three.js available |
| Boat mode (0.9.4, the three.js test) | Not offered (the engine declares no `boat` capability: no button) | A glTF boat on the drawn water, drifting with the flow, chase camera at ground level (`giro3d/js/boat.js`; physics shared: `viewer-common/js/boat-physics.js`) |
| Licence / governance | Apache-2.0; Cesium (Bentley); ion services commercial | MIT; Oslandia, OSGeo incubation; three.js ecosystem |
| Maturity of the globe | Long-standing | Globe mode since 2024; two major versions in 2026 (3.0 beta) |

## Engine quirks the viewer works around

Giro3D / three.js / 3d-tiles-renderer:
- **`Ellipsoid.toGeodetic` in Giro3D 2.0.7 is wrong by ~130 m in height** (and
  ~0.0008° in latitude) at mid-latitudes: Bowring's formula with the first
  eccentricity where the second belongs. `toCartesian` is right. The viewer
  uses its own `ecefToGeodetic` (`viewer-common/js/geometry.js`, tested to
  < 1 mm). Worth reporting upstream.
- Giro3D turns off three.js's shader error checks: a shader that does not
  compile draws nothing, silently. (Ours did: three.js declares no fragment
  output for an explicit GLSL3 `ShaderMaterial`.) `water.js` checks the
  program after the first draw and reports.
- The globe controls raycast the whole scene every frame; a brute-force pass
  over the surfaces' millions of vertices starved tile loading (15 s of a
  15 s profile). The surfaces are not raycastable.
- The Google auth plugin's "recommended settings" set `errorTarget` 20
  (Giro3D's default is 8): coarser tiles, fewer requests. Kept.

CesiumJS:
- `CustomShader` compiles the vertex and fragment texts separately: shared
  GLSL helpers have to be in both.
- Every glTF model computes a dynamic environment map by default, whose
  clean-up can run twice when models are replaced ("e._va is undefined" in
  Firefox); the surfaces are unlit, so it is off for them (0.8.15).

Problems found while building the viewers and fixed since (Bing imagery
loaded unseen before 0.8.3; the first request after building a large mesh
aborted, 0.8.3–0.8.15; no Google Maps logo in Giro3D before 0.8.16):
`LEGACY.md` §V1.

## Choosing

Both viewers meet the requirement — water at its height over photorealistic
3D tiles, live and replay, 500k+ cells — with the same controls and similar
speed. CesiumJS is the more complete globe out of the box (tile handling,
height sampling, attribution, offline copy). Giro3D starts faster, uses less
memory, gives plain three.js for custom drawing, and has no vendor in the
middle, at the price of more integration work (the quirks above) and a less
settled API. The shared code keeps either choice cheap: dropping one engine
deletes one directory.
