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

Flow particles are on both engines. The shared parts are
`viewer-common/js/flow.js` (the cells rasterised on a plane tangent to the
globe at the mesh origin, the particles moved on the CPU, the GLSL) and
`js/flowctl.js` (the controls, the frames' velocities, the timing). Each
engine adds only a trail layer, `*/js/flowlayer.js`: two 8-bit textures over
the domain, ping-ponged; each frame fades the previous one and draws the new
segments in as quads (blended with MAX), and the water shader reads the
texture at its own position on the plane and blends white in. Giro3D draws
the passes into three.js render targets; CesiumJS with its renderer's
`DrawCommand`s, `Framebuffer`s and `Texture`s (private API, issued in the
compute pass), the texture handed to the water's `CustomShader`. Drawn on
the water surface, the streaks are hidden where the water is (by terrain
or buildings) and never by the water. The particles start only on screen:
four times a second `flowctl.js` projects the corners of blocks of the
raster (about 48 along its longer side) with the engine's `project`, and
the blocks that meet the viewport are the view (`flow.js` `viewBlocks`);
out of view reads as dry, so particles leaving it start again inside, and
the count follows the wet share of the view.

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

### Large meshes

Synthetic replays of 1M, 4.68M and 10.6M square cells (10 m, 4 frames;
`test/vis_large_fixture.jl N`), before (0.10.1) and after the large-mesh
clean-up (stages 0–1 of
`projectinstructions/FloodA5_LargeMesh_Viewers_2026-12.md`); Xeon E-2278G,
128 GB, RTX 4000 SFF Ada, headless Edge, OpenStreetMap, 2026-12-09.
Below 3M cells the bed is shown (flat basemap), above it is off (size guard;
before, it was on). The mesh payload (44 B a cell) is unchanged.

Browser, replay server (`smoke.mjs --mem`: first frame from page start;
mesh = `status.meshLoadMs`, decode and surfaces; ArrayBuffers = the page's
typed arrays, not yet collected ones included; browser = private bytes of
all the browser's processes at the end, and the sum of their peaks):

| Cells | Engine | First frame | Mesh | ArrayBuffers | Browser (peak) |
|---|---|---|---|---|---|
| 1M | Giro3D | 24.0 → 13.3 s | 10.3 → 1.7 s | 432 → 110 MB | 2.0 (2.2) → 1.3 (1.6) GB |
| 1M | CesiumJS | 16.9 → 12.1 s | 11.5 → 3.4 s | 410 → 260 MB | not measured → 1.9 (2.1) GB |
| 4.68M | Giro3D | 70.4 → 20.5 s | 49.8 → 8.9 s | 1976 → 468 MB | 7.4 (7.7) → 3.0 (4.0) GB |
| 4.68M | CesiumJS | 62.3 → 15.3 s | 50.3 → 6.5 s | 1884 → 1179 MB | 8.5 (10.1) → 3.8 (4.2) GB |
| 10.6M | Giro3D | 109.5 → 27.1 s | 82.8 → 16.1 s | 4459 → 1063 MB | 15.1 (15.7) → 6.0 (8.0) GB |
| 10.6M | CesiumJS | not run → 22.6 s | not run → 12.7 s | not run → 2658 MB | not run → 7.5 (7.9) GB |

With the bed and both smooth surfaces on at 4.68M (after): Giro3D 5.7 GB
(peak 6.4), CesiumJS 8.9 GB (peak 9.7; a second model for the bed).
The GPU process holds most of it (10.6M: 4.5–4.6 GB after, 8.2 GB before).
A local file (1M, Giro3D, `smoke.mjs --file`): open 19.4 → 9.9 s, mesh
7.7 → 1.4 s, browser 2.8 (3.1) → 1.6 (2.1) GB.

The browser's mesh work in node (`bench_geometry.mjs --grid N N`): before,
water and bed each built with their GLB (`--glb`); after, one surface
(Giro3D: shared and released, `--surfaces 1 --release`; CesiumJS:
`--surfaces 1 --glb-inplace`), shown as Giro3D / CesiumJS. Load = parse to
surfaces; kept = typed arrays after it; the peak includes the smooth
surface's corner tables, which did not change (cornerIndex: 1.1 s at 1M,
18 s at 10.6M):

| Cells | Load | Kept | Peak | Quantiles + median | Locator (to the first pick) |
|---|---|---|---|---|---|
| 1M | 4.5 → 0.97 / 0.94 s | 385 → 63 / 78 MB | 668 → 282 / 297 MB | 0.94 → 0.07 s | 0.32 → 0.06 s |
| 4.68M | 24.5 → 4.3 / 3.2 s | 1804 → 295 / 366 MB | 3126 → 1318 / 1390 MB | 5.7 → 0.25 s | 2.0 → 0.3 s |
| 10.6M | 63.0 → 7.7 / 9.9 s | 4085 → 667 / 829 MB | 7077 → 2983 / 3145 MB | 16.6 → 0.6 s | 4.9 → 0.65 s |

Replay server, `encode_mesh` (`vis_large_fixture.jl N --bench`): 1M 2.16 s
and 929 MB allocated → 0.14 s and 160 MB; 4.68M 11.2 s and 4.3 GB → 0.70 s
and 0.75 GB; 10.6M 28.4 s and 10.0 GB → 1.5 s and 1.7 GB.

Commands (from the repository root; Git Bash):

```bash
julia --project=. test/vis_large_fixture.jl 4680000 --bench --payload mesh.bin   # the file: test/case_runs/vis_large/
node --expose-gc --max-old-space-size=16000 visualisation/viewer-common/tools/bench_geometry.mjs \
     --grid 2164 2164 --surfaces 1 --release --json            # or mesh.bin; --glb, --glb-inplace
FLOODA5_NO_VIS=1 julia --project=. visualisation/web_replay.jl test/case_runs/vis_large/vis_large_4680000.h5 --port 8161 &
node visualisation/viewer-common/tools/smoke.mjs --mem --settle 5 --timeout 600 \
     --url "http://localhost:8161/viz/giro3d/index.html?basemap=osm"
# a local file: web_replay.jl without a file, then smoke.mjs … --file RUN.h5
```

### Live on large meshes

The live viewer without the model (`test/vis_live_large.jl N`): a synthetic
square grid, a set-up that never yields (the mesh, then 30 s of work), then
time steps of 50 ms of work that push live frames with a stand-in for a
Float32 device run's sync and the cell speeds; `/api/info` probed every
second from another process; the browser is `smoke.mjs --mem` (Giro3D,
OpenStreetMap), opened as soon as the address is printed. Before = the live
path of 0.14.2 (`--legacy` with its `VisualisationServer.jl`), after = this
one; same machine as above, `-t 4`, 2026-12-10.

| | 4.68M before | 4.68M after | 10.6M before | 10.6M after |
|---|---|---|---|---|
| Address printed (s from start) | 0.8 | 38.1 | 0.9 | 44.0 |
| … first answer after it | 44.8 s (the whole set-up) | 4.2 s | 52.9 s | 4.0 s |
| Page start → first frame (`readyMs`) | 59.4 s | 17.1 s | 77.6 s | 26.6 s |
| Start → first frame | 60.2 s | 55.2 s | 78.5 s | 70.6 s |
| Frame sync + push (median) | 0.16 s | 0.067 s | 0.38 s | 0.14 s |
| Frames | 1 s apart, 5 variables | 1.2–1.4 s, 2 variables | 1 s, 5 variables | 2.6–3.3 s, 2 variables |
| Frames kept (MB) | 10 (893) | 11 (393) | 5 (1011) | 13 (1051; 16 kept, warned) |
| `/api/info` in the loop, median (max) | 0.13 (1.2) s = 2.7 steps | 0.032 (3.9) s = 0.65 steps | 0.13 (1.1) s | 0.038 (3.7) s |
| Browser private (peak) | 3.3 (4.3) GB | 3.2 (4.3) GB | 6.4 (7.9) GB | 6.2 (8.3) GB |
| Julia max RSS | 3.2 GB | 2.1 GB | 5.1 GB | 4.5 GB |

The maxima of the `/api/info` latency are the page's load (the mesh sent,
the server's code compiled on first use). Steady state at 4.68M, 60 s with a
WebSocket client that fetches each frame's depth and speed (as the page
does; `--client ws --setup 5 --duration 60`), and with no viewer
(`--client none --duration 30`); share of the loop's wall time in the second
half of the loop beyond the steps' own work:

| 4.68M | Frames | Sync + push | Loop beyond the steps | `/api/info` |
|---|---|---|---|---|
| Client, before | 45 in 60 s | 16 % of wall time | 19 % | 2.7 steps |
| Client, after | 31 in 60 s | 3.9 % | 7.9 % | 0.64 steps |
| No viewer, before | 18 in 30 s | 17 % | 21 % | 2.7 steps |
| No viewer, after | 1 (the first) | 0 | 3 % | 0.44 steps |

The pacing covers the sync and push (5 % by default); sending the frames to
the page (2 × 19 MB a frame at 4.68M, written by the main task's thread)
costs about as much again and is not counted. The browser's memory and
mesh time are those of a replay (above): level of detail (stage 2 of
`projectinstructions/FloodA5_LargeMesh_Viewers_2026-12.md`) is what lowers
them.

```bash
git show v0.14.2:visualisation/VisualisationServer.jl > visualisation/VisualisationServer_base.jl  # before (not committed)
FLOODA5_NO_VIS=1 julia --project=. -t 4 test/vis_live_large.jl 4680000 --setup 30 --smoke "--timeout 600 --settle 10" \
     [--legacy --server visualisation/VisualisationServer_base.jl]
FLOODA5_NO_VIS=1 julia --project=. -t 4 test/vis_live_large.jl 4680000 --setup 5 --duration 60 --client ws   # or none
```

### Flow particles

Flow particles (2026-12-09, headless Edge, `smoke.mjs`; Carlisle A5
`carlisle_peak/runs/a5_li.h5`, 29,902 cells; a 436 × 288 raster of 11 m
pixels, built in 38 ms; trail texture 4096 × 2706). *Move* is the CPU step
(all particles, the velocity field, the segments) and *draw* is issuing the
two GPU passes (GPU time not measured), both averaged over frames:

| | CesiumJS 1.147 | Giro3D 2.0.7 |
|---|---|---|
| Default density, frame 46 (18,700 particles) | move 1.3–1.7 ms, draw 1.0–1.3 ms, 60 fps | move 1.3–1.6 ms, draw 1.4 ms, 60 fps |
| Density 3, frame 101 (69,000) | move 5.3 ms, draw 1.7 ms, 60 fps | move 7.3 ms, draw 1.8 ms, 57 fps |
| Density 6, frame 101 (138,000) | move 11.5 ms, draw 1.7 ms, 59 fps | move 11.4 ms, draw 2.1 ms, 53 fps |
| Default density, close-up of the river (the smoke test's `flyTo`; frame 46) | 26,700 particles in 146 of 1,276 blocks: move 1.8 ms, draw 0.9 ms, 60 fps | 30,800 in 83 blocks: move 2.0 ms, draw 1.3 ms, 60 fps |
| Density 3, smooth playback (73,600) | move 6.6 ms, draw 0.8 ms, 60 fps | move 8.1 ms, draw 2.2 ms, 56 fps |

Finding the view costs 2.4–3.5 ms (CesiumJS) and 1.4–2 ms (Giro3D) four
times a second. A step costs 55–75 ns a particle in Node (`flow.js` alone) and 75–100 ns in
the browser, so 50,000 particles cost 4–5 ms a frame on the CPU. The
default density, scaled by the wet area, stays well under that. Moving the
particles on the GPU (positions in a float texture) or in a worker is the
way to more.

## Differences

| | CesiumJS | Giro3D |
|---|---|---|
| Delivery | One script from cesium.com (`FLOODA5_CESIUM_URL` for a local copy: offline) | ES-module packages from esm.sh (a dozen entries), pinned in an import map in `giro3d/index.html`; offline would need a local mirror or a bundle |
| Google Photorealistic 3D Tiles | Native (`createGooglePhotorealistic3DTileset`), Google Maps logo shown | 3d-tiles-renderer auth plugin (Cesium ion token or Google key); the viewer shows the Google Maps logo and the data providers (0.8.16) |
| Terrain | Cesium World Terrain (ion token); from `basemaps.json`: quantized-mesh tilesets, and Terrarium / Terrain-RGB tiles through the viewer's own heightmap provider (`cesium/js/layers.js`) | From `basemaps.json`: Terrarium and Terrain-RGB tiles in an `ElevationLayer`; no quantized-mesh (listed as unavailable). The ready-made Terrarium (AWS open data, no key) is from EA LiDAR in England, so in the DEM's datum (offset ≈ 0 at Carlisle) |
| Basemap heights for the offset | `sampleHeightMostDetailed` loads the detail it needs; *From view*: `sampleHeight` on the tiles shown | Rays onto the loaded tiles: the viewer looks down over the domain and waits for the tiles first (on a large domain, coarse tiles that sag); *From view*: the current view's tiles. Each sample records its tile's geometric error |
| Local 3D tilesets (`--tiles`, kind `3dtiles`) | `Cesium3DTileset.fromUrl`; the offset's samples (`sampleHeight`) also hit the globe around the tileset | A `Tiles3D` entity (3d-tiles-renderer: meshopt, Draco, KTX2, implicit tiling); the offset's rays hit the tileset only |
| Feature properties (a click on a local tileset's feature; `capabilities.featureInfo`, `pickFeature`) | `scene.pick` → a `Cesium3DTileFeature` of the local tileset: `getPropertyIds` / `getProperty` (EXT_structural_metadata or a batch table) | A ray from the camera onto the tileset's shown meshes (three.js ignores `.visible`: hidden layers skipped), the hit triangle's feature id (EXT_mesh_features attribute, or 3d-tiles-renderer's read of an id texture) → its row of the property table (EXT_structural_metadata); b3dm batch tables not read |
| Custom drawing | `CustomShader` on a glTF model built in the browser | Plain three.js mesh + `ShaderMaterial`: simpler, full three.js available |
| Boat mode (0.9.4; boat v2: the rescue RIB) | Not offered (the engine declares no `boat` capability: no button) | A rescue RIB built in code on the drawn water, drifting with the flow, chase camera at ground level; water kept out of the hull, outboard and propeller moving, trim and heel, a wake on the water, engine sound (off by default) (`giro3d/js/boat.js`, `rib.js`, `wake.js`; shared: `viewer-common/js/boat-physics.js`, `boat-geometry.js`, `boat-effects.js`, `boat-sound.js`) |
| Flow particles | Trail passes as `DrawCommand`s in the compute pass (private renderer API: may need changes with CesiumJS updates) | Trail passes into three.js render targets |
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
