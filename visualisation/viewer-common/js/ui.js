// ui.js — the viewer's controls (the same for every rendering engine).
// app.js inserts this markup; the engine draws into #viewer.

export const UI_HTML = `
<header id="topbar">
  <div class="logo">Flood<span>A5</span><span id="app-version" class="ver" title="FloodA5 version of this viewer"></span></div>
  <div id="status-dot" class="dot"></div>
  <div id="status-label" class="status">starting</div>
  <div id="run-label" class="run" title="Run"></div>
  <button id="open-file" class="btn" type="button"
          title="Open a FloodA5 output (.h5) from this computer or from a link: it is read in this browser">Open…</button>
  <input id="file-input" type="file" accept=".h5,.hdf5" hidden>
  <div class="spacer"></div>
  <div class="stat"><div class="k">Cells</div><div class="v" id="stat-cells">–</div></div>
  <div class="stat"><div class="k">Frames</div><div class="v" id="stat-frames">0</div></div>
  <div class="stat"><div class="k">Wet cells</div><div class="v accent" id="stat-wet">–</div></div>
  <div class="stat"><div class="k">Max depth</div><div class="v warn" id="stat-max">–</div></div>
  <div class="stat"><div class="k">Sim time</div><div class="v" id="stat-time">–</div></div>
</header>

<aside id="panel">
  <button id="panel-toggle" class="icon-btn" title="Hide/show the panel">☰</button>
  <div id="panel-body">
    <nav class="tabs" role="tablist" aria-label="Panel">
      <button id="tab-btn-layers" class="tab" role="tab" data-tab="layers" aria-selected="true" aria-controls="tab-layers">Layers</button>
      <button id="tab-btn-run" class="tab" role="tab" data-tab="run" aria-selected="false" aria-controls="tab-run">Run</button>
      <button id="tab-btn-about" class="tab" role="tab" data-tab="about" aria-selected="false" aria-controls="tab-about">About</button>
    </nav>
    <div id="tab-layers" class="tab-pane" role="tabpanel" aria-labelledby="tab-btn-layers">
    <section id="var-section">
      <details class="fold" data-fold="variable" open>
      <summary><h2>Variable</h2><span id="var-status" class="fold-status"></span></summary>
      <select id="var"></select>
      <button id="legend-bar" class="legend" type="button" title="Colour palette: click to change"
              aria-haspopup="listbox" aria-expanded="false"></button>
      <div id="palette-menu" class="palette-menu" role="listbox" aria-label="Colour palette" hidden></div>
      <div id="legend-labels" class="legend-labels"><span id="legend-min">0</span><span id="legend-unit"></span><span id="legend-max">1</span></div>
      <div id="legend-classes" class="legend-classes" hidden></div>
      <div class="row" id="class-row" hidden>
        <label for="show-classes">Classes</label>
        <input id="show-classes" type="checkbox">
      </div>
      <div class="row" id="breaks-row" hidden>
        <input id="breaks" type="text" aria-label="Class breaks" title="Class boundaries, increasing (e.g. 0.75, 1.25, 2)">
        <button id="breaks-reset" class="btn" type="button" title="The default breaks">Reset</button>
      </div>
      <div class="row" id="range-row">
        <label for="range-mode">Range</label>
        <select id="range-mode" title="run: the 2nd–98th percentiles of the whole run (wet cells); frame: of the frame shown">
          <option value="run">run (2–98 %)</option>
          <option value="frame">frame (1–99 %)</option>
          <option value="fixed">fixed</option>
        </select>
      </div>
      <div class="row" id="range-fixed" hidden>
        <input id="range-min" type="number" step="any" aria-label="Range minimum">
        <span>to</span>
        <input id="range-max" type="number" step="any" aria-label="Range maximum">
      </div>
      </details>
    </section>

    <section id="hazard-section" hidden>
      <details class="fold" data-fold="parameters" open>
      <summary><h2 title="The parameters of the layer shown (and of the plot's variable); kept in this browser. See About.">Parameters <span id="hz-for" class="for"></span></h2></summary>
      <div id="hz-g-landuse">
        <div class="row">
          <label for="hz-landuse" title="Defra hazard rating: the debris factor's land use (one for the whole run)">Land use</label>
          <select id="hz-landuse"></select>
        </div>
      </div>
      <div id="hz-g-person">
        <div class="row">
          <label for="hz-person" title="Hazard degree (Chen et al. 2019): the person">Person</label>
          <select id="hz-person"></select>
        </div>
        <div class="row">
          <label for="hz-mass">Mass</label>
          <input id="hz-mass" type="number" min="1" max="300" step="0.1"><span class="val">kg</span>
        </div>
        <div class="row">
          <label for="hz-height">Height</label>
          <input id="hz-height" type="number" min="0.3" max="2.5" step="0.01"><span class="val">m</span>
        </div>
        <details class="sub">
          <summary>Calibration (Chen et al.)</summary>
          <div class="row"><label for="hz-theta">Tilt θ</label><input id="hz-theta" type="number" min="1" max="90" step="1"><span class="val">°</span></div>
          <div class="row"><label for="hz-alpha">α</label><input id="hz-alpha" type="number" min="0.01" step="0.001"></div>
          <div class="row"><label for="hz-beta">β</label><input id="hz-beta" type="number" min="0" step="0.001"></div>
          <div class="row"><button id="hz-reset" class="btn" type="button" title="θ = 75°, α = 3.064, β = 0.303">Recommended</button></div>
        </details>
      </div>
      <div id="hz-g-flood">
        <div class="row">
          <label for="hz-flood_depth" title="Time of first flooding and duration of flooding">Flooded if depth ≥</label>
          <input id="hz-flood_depth" type="number" min="0" step="0.01"><span class="val">m</span>
        </div>
      </div>
      </details>
    </section>

    <section id="display-section">
      <details class="fold" data-fold="display">
      <summary><h2>Display</h2></summary>
      <div class="row">
        <label for="display-mode">Surface</label>
        <select id="display-mode">
          <option value="0">water level</option>
          <option value="1">depth × exaggeration</option>
        </select>
      </div>
      <div class="row" id="exag-row" hidden>
        <label for="exag">Exaggeration</label>
        <input id="exag" type="range" min="1" max="100" step="1" value="10">
        <span id="exag-val" class="val">10×</span>
      </div>
      <div class="row">
        <label for="opacity">Opacity</label>
        <input id="opacity" type="range" min="0.1" max="1" step="0.05" value="0.8">
        <span id="opacity-val" class="val">0.80</span>
      </div>
      <div class="row">
        <label for="min-depth">Wet if depth ≥</label>
        <input id="min-depth" type="number" min="0" step="0.01" value="0.05">
        <span class="val">m</span>
      </div>
      <div class="row">
        <label for="show-borders">Cell borders</label>
        <input id="show-borders" type="checkbox">
      </div>
      <div class="row">
        <label for="smooth-water" title="Join the cells at their corners: each corner at the mean level of its wet cells, each cell's centre at its own level; colours blend (not with classes) and the surface is shaded by its slope. For viewing: the flat cells show the model's own values.">Smooth surface</label>
        <input id="smooth-water" type="checkbox">
      </div>
      <div class="row sub">
        <label for="shade-water" title="Shade the smooth surface by its slope (heights exaggerated for the shading only), lit from the north-west">Shading</label>
        <input id="shade-water" type="checkbox">
      </div>
      </details>
    </section>

    <section id="time-section">
      <details class="fold" data-fold="time">
      <summary><h2 title="The simulation's calendar (the run's --start-time, UTC) and the sun it places: kept in this browser">Date and sun</h2><span id="time-status" class="fold-status"></span></summary>
      <div class="row">
        <label for="start-time" class="short" title="The date and time of t = 0, in UTC: from the run (--start-time), or set here for this file (kept in this browser; ?start= in the address sets it too)">Start, UTC</label>
        <input id="start-time" type="datetime-local" aria-label="Simulation start, UTC">
      </div>
      <div class="row sub">
        <span id="start-source" class="help"></span>
        <button id="start-reset" class="btn" type="button" title="Forget the start set here: use the run's (or none)" hidden>Reset</button>
      </div>
      <div class="row">
        <label for="time-zone" title="Dates on the timeline and in the Run tab: in UTC, or in the local time at the run's location (its time zone, from the domain's centre)">Show dates in</label>
        <select id="time-zone">
          <option value="utc">UTC</option>
          <option value="local">local time at the run</option>
        </select>
      </div>
      <div class="row">
        <label for="sun-mode" title="Where the sun is: for the simulation time shown (it moves as the run plays), for a fixed date and time, or the viewer's default light">Sun</label>
        <select id="sun-mode">
          <option value="sim">at the simulation time</option>
          <option value="fixed">at a fixed date and time</option>
          <option value="default">default light</option>
        </select>
      </div>
      <div class="row sub" id="sun-fixed-row" hidden>
        <label for="sun-fixed" class="short">At, UTC</label>
        <input id="sun-fixed" type="datetime-local" aria-label="Sun date and time, UTC">
      </div>
      <p id="sun-info" class="help"></p>
      </details>
    </section>

    <section id="flow-section" class="fold-check">
      <span id="flow-label" class="h2-check"><input id="flow-on" type="checkbox" aria-label="Flow: particles on the water"></span>
      <details class="fold" data-fold="flow">
      <summary><h2>Flow</h2></summary>
      <div id="flow-controls" hidden>
      <div class="row">
        <label for="flow-density" title="How many particles: more where more is wet">Density</label>
        <input id="flow-density" type="range" min="0" max="1000" step="1">
        <span id="flow-density-val" class="val"></span>
      </div>
      <div class="row">
        <label for="flow-speed" title="How much faster than the water the particles move (set for the run's typical speed; this multiplies it)">Speed-up</label>
        <input id="flow-speed" type="range" min="0" max="1000" step="1">
        <span id="flow-speed-val" class="val"></span>
      </div>
      <div class="row">
        <label for="flow-trail" title="How long a streak takes to fade">Trail</label>
        <input id="flow-trail" type="range" min="0" max="1000" step="1">
        <span id="flow-trail-val" class="val"></span>
      </div>
      </div>
      </details>
    </section>

    <section id="inputs-section" hidden>
      <details class="fold" data-fold="inputs">
      <summary><h2 title="The run's inputs as the model applied them (/inputs in the output file): point sources, rain, the boundary sides. Maps of inputs without time (Manning's n) are in the layer menu, group Inputs.">Inputs</h2></summary>
      <div class="row">
        <label class="check" title="The point sources at their points: hover for what each is; click one to plot its discharge over time"><input id="in-sources" type="checkbox" checked> Point sources <span id="in-sources-n"></span></label>
      </div>
      <div id="in-kinds" class="bldg-legend"></div>
      <div class="row">
        <label class="check" title="The boundary sides on the domain's outline, coloured by their condition; a side an edge inflow enters through links to its source (hover, click)"><input id="in-sides" type="checkbox"> Boundary sides <span id="in-sides-n"></span></label>
      </div>
      <div id="in-side-legend" class="bldg-legend" hidden></div>
      <div class="row">
        <button id="in-rain" class="btn" type="button" title="The rain rate over the run (the domain mean, mm/h)">Rainfall</button>
        <button id="in-volume" class="btn" type="button" title="Cumulative volumes: rain, sources, out through the boundary, and the water in the domain (a mass-balance view)">Volumes</button>
      </div>
      <p id="in-note" class="help"></p>
      </details>
    </section>

    <section id="bed-section" class="fold-check">
      <span class="h2-check" title="Draw the bed surface (the model's bed elevations)"><input id="show-bed" type="checkbox" aria-label="Bed surface: show"></span>
      <details class="fold" data-fold="bed">
      <summary><h2>Bed surface</h2></summary>
      <div id="bed-controls">
      <button id="bed-legend" class="legend" type="button" title="Bed colour palette: click to change"
              aria-haspopup="listbox" aria-expanded="false"></button>
      <div id="bed-palette-menu" class="palette-menu" role="listbox" aria-label="Bed colour palette" hidden></div>
      <div class="legend-labels"><span id="bed-min">–</span><span>m</span><span id="bed-max">–</span></div>
      <div class="row">
        <label for="bed-range-mode">Range</label>
        <select id="bed-range-mode" title="auto: the 1st–99th percentiles of the bed elevations">
          <option value="auto">auto (1–99 %)</option>
          <option value="fixed">fixed</option>
        </select>
      </div>
      <div class="row" id="bed-range-fixed" hidden>
        <input id="bed-range-min" type="number" step="any" aria-label="Bed range minimum">
        <span>to</span>
        <input id="bed-range-max" type="number" step="any" aria-label="Bed range maximum">
      </div>
      <div class="row">
        <label for="bed-opacity">Opacity</label>
        <input id="bed-opacity" type="range" min="0.1" max="1" step="0.05" value="1">
        <span id="bed-opacity-val" class="val">1.00</span>
      </div>
      <div class="row">
        <label for="smooth-bed" title="Join the cells at their corners (each corner at the mean elevation of its cells), shaded by the slope">Smooth</label>
        <input id="smooth-bed" type="checkbox">
      </div>
      <div class="row sub">
        <label for="shade-bed" title="Shade the smooth bed by its slope, lit from the north-west">Shading</label>
        <input id="shade-bed" type="checkbox">
      </div>
      </div>
      </details>
    </section>

    <section id="basemap-section">
      <details class="fold" data-fold="basemap">
      <summary><h2>Basemap</h2><span id="basemap-status" class="fold-status"></span></summary>
      <select id="basemap" aria-label="Basemap imagery"></select>
      <div class="row">
        <label for="terrain" class="short" title="Terrain under the basemap (basemaps.json; 3D tiles have their own)">Terrain</label>
        <select id="terrain"></select>
      </div>
      <div class="row tile-layers" id="tile-layers-row" hidden>
        <span class="short lbl" title="The layers of the 3D tileset: untick one to hide it (kept in this browser, per basemap)">Layers</span>
        <div id="tile-layers" class="tile-layer-checks"></div>
      </div>
      <div class="row">
        <label for="offset" class="short">Offset <span class="info" tabindex="0"
          title="Vertical offset (m), added to the model's heights to give the basemap's. For a DEM on a mean-sea-level datum and a basemap with ellipsoidal heights (3D tiles) it is the geoid height there: between about −107 and +86 m worldwide. Each basemap keeps its own; it is estimated from the basemap when not given (--offset). Estimate redoes it.">ⓘ</span></label>
        <input id="offset" type="number" step="0.1" value="0" aria-label="Vertical offset in metres">
        <span class="val short">m</span>
        <button id="calibrate" class="btn" title="Estimate from the basemap's heights under the whole mesh (the camera looks down on the domain while the tiles load, then comes back)">Estimate</button>
      </div>
      <div class="row">
        <span class="short"></span>
        <button id="calibrate-view" class="btn" title="Estimate from the cells in view, on the basemap's tiles as loaded for this view (the camera does not move): zoom in on the area that matters">From view</button>
        <button id="offset-csv" class="btn" disabled title="Save the last estimate's samples (cell, lon, lat, bed, basemap height, difference, tile detail) as CSV; the diagnostics are in the log">Samples CSV</button>
      </div>
      <p id="offset-source" class="help"></p>
      </details>
    </section>

    <section id="bldg-section" class="fold-check" hidden>
      <span class="h2-check" title="Colour the buildings by the water depth at each (the deepest over the cells under it), at the time shown: the 3D tileset's own, or OpenStreetMap buildings over other basemaps"><input id="bldg-on" type="checkbox" aria-label="Flooded buildings: colour by depth"></span>
      <details class="fold" data-fold="buildings">
      <summary><h2>Flooded buildings</h2><span id="bldg-fold-status" class="fold-status"></span></summary>
      <div id="bldg-controls" hidden>
      <div class="row">
        <label for="bldg-thr" title="A building counts as flooded when the depth at it is at least this">Flooded if ≥</label>
        <input id="bldg-thr" type="number" min="0" step="0.05" value="0.1" aria-label="Flood threshold at a building in metres">
        <span class="val short">m</span>
      </div>
      <div id="bldg-osm" hidden>
        <p id="bldg-osm-ask" class="help">This basemap has no buildings of its own.
          <span class="info" tabindex="0" title="The server downloads the outlines of the buildings around the cells that were ever flooded (at least 5 cm deep, or the Flooded if ≥ threshold when that is lower, but at least 1 mm) from OpenStreetMap, through the Overpass API, and matches them to the cells as for a 3D tileset. It sends the area's bounding boxes to that service, nothing else. Heights come from the buildings' tags (height, or storeys × 3 m), else 7 m. The first download can take a minute or more; the server keeps it for 30 days. In a live run the depths at them are read again as frames arrive, from that copy: buildings of a grown flooded area are fetched only when you press the button again.">ⓘ</span></p>
        <div class="row">
          <button id="bldg-osm-load" class="btn" type="button" title="Download the outlines of the buildings in the run's flooded area from OpenStreetMap (through the Overpass API), then draw them extruded to their height, coloured by the depth at each">OpenStreetMap buildings</button>
          <button id="bldg-osm-refresh" class="btn" type="button" hidden title="Download the OpenStreetMap buildings again (ignore the server's copy, kept for 30 days)">Download again</button>
        </div>
        <p class="help">From <span id="bldg-osm-host">Overpass</span>.
          <span id="bldg-osm-credit" hidden>Buildings © <a href="https://www.openstreetmap.org/copyright" target="_blank" rel="noopener">OpenStreetMap</a> contributors (ODbL).</span></p>
      </div>
      <div id="bldg-opacity-row" class="row" hidden>
        <label for="bldg-opacity" title="How opaque the OpenStreetMap buildings are: lower lets the basemap's own buildings and the water show through">Opacity</label>
        <input id="bldg-opacity" type="range" min="0.1" max="1" step="0.05" value="0.7" aria-label="Opacity of the OpenStreetMap buildings">
      </div>
      <div class="row">
        <label id="bldg-dry-label" for="bldg-dry" title="Draw the buildings on the mesh that are not flooded lighter, so the flooded ones stand out; off: their own colours">Lighten dry ones</label>
        <input id="bldg-dry" type="checkbox" checked>
      </div>
      <div id="bldg-legend" class="bldg-legend"></div>
      <div class="row">
        <button id="bldg-plots" class="btn" type="button" title="Buildings flooded over time, and by depth at the time shown">Plots</button>
        <button id="bldg-csv" class="btn" type="button" title="Each building: id, name, class, height, ground level, cells, depth now, maximum depth">CSV</button>
      </div>
      </div>
      <p id="bldg-status" class="help"></p>
      <p class="help">Rain ponded around a building counts too: the model has no urban drainage yet
        <span class="info" tabindex="0" title="FloodA5 does not represent sewers, gullies or other urban drainage (nor infiltration): in a heavy-rain run all the rain stays on the surface, so water ponds in streets and yards where drains would take much of it, and more buildings count as flooded than would be. Raise 'Flooded if ≥' to look past shallow ponding.">ⓘ</span></p>
      </details>
    </section>

    <section class="buttons">
      <button id="home" class="btn">Home view</button>
      <button id="boat-btn" class="btn" type="button" aria-pressed="false" hidden
              title="Boat mode: a boat on the water of the frame shown, drifting with the flow (W/S throttle, A/D steer, Esc to leave)">Boat</button>
      <span id="engine-label" class="engine"></span>
    </section>
    </div>
    <div id="tab-run" class="tab-pane info" role="tabpanel" aria-labelledby="tab-btn-run" hidden></div>
    <div id="tab-about" class="tab-pane info" role="tabpanel" aria-labelledby="tab-btn-about" hidden></div>
  </div>
</aside>

<footer id="playbar" class="">
  <input id="timeline" type="range" min="0" max="0" value="0" step="1" aria-label="Frame">
  <div class="controls">
    <button id="btn-start" class="btn" title="First frame">⏮</button>
    <button id="btn-back" class="btn" title="Previous frame (←)">◀</button>
    <button id="btn-play" class="btn" title="Play/pause (space)">▶</button>
    <button id="btn-fwd" class="btn" title="Next frame (→)">▶|</button>
    <button id="btn-end" class="btn" title="Last frame">⏭</button>
    <select id="speed" title="Playback speed">
      <option value="fps:2">2 frames/s</option>
      <option value="fps:4">4 frames/s</option>
      <option value="fps:10">10 frames/s</option>
      <option value="x:1">real time (1:1)</option>
      <option value="x:60">1 min/s</option>
      <option value="x:600">10 min/s</option>
      <option value="x:3600" selected>1 h/s</option>
      <option value="x:7200">2 h/s</option>
      <option value="x:43200">12 h/s</option>
      <option value="x:86400">24 h/s</option>
    </select>
    <button id="btn-live" class="btn active" title="Follow the newest frame">● LIVE</button>
    <label class="play-opt" title="Smooth playback: blend the frames either side of the playback time (fronts advance cell by cell). Falls back to frame by frame when frames are slow to arrive."><input id="smooth-play" type="checkbox" checked> smooth</label>
    <div id="time-label" class="time">–</div>
  </div>
</footer>

<section id="plot" class="dock-bottom" aria-label="Time series" hidden>
  <div class="plot-head">
    <select id="plot-var" aria-label="Plotted variable"></select>
    <div id="plot-legend" class="plot-legend"></div>
    <button id="plot-csv" class="btn" type="button" title="Download the plotted series as CSV">CSV</button>
    <button id="plot-dock" class="btn" type="button" title="Dock at the bottom or on the right">⇆</button>
    <button id="plot-close" class="icon-btn" type="button" title="Close the plot (removes every line)">✕</button>
  </div>
  <div class="plot-body"><canvas id="plot-canvas"></canvas></div>
  <p class="help plot-help">Right-click the map to add a cell, click a source (Inputs) to add it; click the plot to go to that time.</p>
</section>
<section id="bplot" aria-label="Flooded buildings" hidden>
  <div class="plot-head">
    <span class="bplot-title">Flooded buildings</span>
    <button id="bplot-close" class="icon-btn" type="button" title="Close">✕</button>
  </div>
  <div class="bplot-body">
    <div class="bplot-cell"><canvas id="bplot-count"></canvas></div>
    <div class="bplot-cell"><canvas id="bplot-hist"></canvas></div>
  </div>
  <p class="help plot-help">Click the left plot to go to that time.</p>
</section>
<div id="markers" aria-hidden="true"></div>
<div id="ctx-menu" class="ctx-menu" role="menu" hidden>
  <button id="ctx-add" type="button" role="menuitem">Add to plot</button>
  <button id="ctx-remove" type="button" role="menuitem" hidden>Remove from plot</button>
</div>

<div id="credits"></div>
<div id="cursor-pos" class="cursor-pos" title="Position of the mouse pointer" aria-live="off"></div>
<div id="tooltip" hidden></div>
<div id="log"></div>
<div id="fatal" hidden></div>
<div id="open-prompt" class="open-prompt" hidden>
  <button id="open-prompt-close" class="icon-btn prompt-close" type="button" title="Close" hidden>✕</button>
  <h2>Open a run</h2>
  <p>A FloodA5 output file (<code>.h5</code>, format 2: FloodA5 0.4 or later) from this computer.
     It is read here, in the browser — nothing is uploaded.</p>
  <button id="open-prompt-btn" class="btn" type="button">Choose a file…</button>
  <p class="help">or drop it anywhere on the page</p>
  <h3>or from a link</h3>
  <div class="row">
    <input id="open-url" type="url" placeholder="https://…/run.h5" aria-label="Link to a FloodA5 output file" spellcheck="false">
    <button id="open-url-btn" class="btn" type="button">Open</button>
  </div>
  <p class="help">A file on a web server that lets this page read it (CORS), read in pieces where the
     server allows (range requests). The page's address then links to it (<code>?file=…</code>).</p>
</div>
<div id="drop-hint" class="drop-hint" hidden>Drop a FloodA5 output (.h5) to open it</div>
`;
