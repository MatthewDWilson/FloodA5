// layers.js — Giro3D layers for the entries of basemaps.json (0.9.5;
// viewer-common/js/basemaps.js): OpenLayers sources (XYZ, WMTS, TileWMS) in
// a ColorLayer for imagery, and an ElevationLayer for Terrarium (our format,
// terrarium.js) or Terrain-RGB (Giro3D's MapboxTerrainFormat) tiles. Giro3D
// has no quantized-mesh terrain (the engine marks it unavailable).

import ColorLayer from '@giro3d/giro3d/core/layer/ColorLayer.js';
import ElevationLayer from '@giro3d/giro3d/core/layer/ElevationLayer.js';
import TiledImageSource from '@giro3d/giro3d/sources/TiledImageSource.js';
import MapboxTerrainFormat from '@giro3d/giro3d/formats/MapboxTerrainFormat.js';
import XYZ from 'ol/source/XYZ.js';
import WMTS from 'ol/source/WMTS.js';
import TileWMS from 'ol/source/TileWMS.js';
import TileGrid from 'ol/tilegrid/TileGrid.js';
import WMTSTileGrid from 'ol/tilegrid/WMTS.js';
import { TerrariumFormat } from './terrarium.js';
import { expandSubdomains, tileGrid, projectedBounds, placeholders } from '../../viewer-common/js/basemaps.js';

function grids(e) {
  const g = tileGrid(e), extent = projectedBounds(e) || g.extent;   // (Giro3D needs the grid's extent)
  const opts = { origin: g.origin, resolutions: g.resolutions, tileSize: g.tileSize, minZoom: e.minZoom,
                 extent };
  return { g, opts };
}

/** The OpenLayers source of an imagery or terrain-tile entry. */
export function olSource(e) {
  const { g, opts } = grids(e);
  const common = { projection: e.projection || 'EPSG:3857', crossOrigin: 'anonymous' };
  if (e.kind === 'wmts') {
    const rest = placeholders(e.url).includes('TileMatrix');
    return new WMTS({
      ...common, urls: expandSubdomains(e.url, e.subdomains), layer: e.layer, style: e.style,
      matrixSet: e.tileMatrixSet, format: e.format, requestEncoding: rest ? 'REST' : 'KVP',
      tileGrid: new WMTSTileGrid({ ...opts, matrixIds: g.matrixIds }),
    });
  }
  if (e.kind === 'wms') {
    return new TileWMS({
      ...common, url: e.url, tileGrid: new TileGrid(opts),
      params: { LAYERS: e.layers, STYLES: e.styles, FORMAT: e.format, VERSION: e.version, TRANSPARENT: false },
    });
  }
  // xyz, terrarium, terrain-rgb
  return new XYZ({ ...common, urls: expandSubdomains(e.url, e.subdomains), tileGrid: new TileGrid(opts) });
}

export function colorLayer(e) {
  return new ColorLayer({ name: e.id, source: new TiledImageSource({ source: olSource(e) }) });
}

export function elevationLayer(e) {
  return new ElevationLayer({
    // full resolution: coarser terrain smooths river channels away, and the
    // depth test then hides the water in them
    name: e.id, resolutionFactor: 1,
    source: new TiledImageSource({
      retries: 1, format: e.kind === 'terrain-rgb' ? new MapboxTerrainFormat() : new TerrariumFormat(),
      source: olSource(e),
    }),
  });
}
