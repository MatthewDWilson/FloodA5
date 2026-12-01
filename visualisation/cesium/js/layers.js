// layers.js — CesiumJS providers for the entries of basemaps.json (0.9.5;
// viewer-common/js/basemaps.js): imagery (xyz → UrlTemplateImageryProvider,
// wmts → WebMapTileServiceImageryProvider, wms → WebMapServiceImageryProvider)
// and terrain (quantized-mesh → CesiumTerrainProvider; Terrarium and
// Terrain-RGB tiles → RgbTerrainProvider below: CesiumJS has no provider of
// its own for them).

import { attributionHtml, cesiumTemplate, tileGrid, terrainDecoder } from '../../viewer-common/js/basemaps.js';

const credit = (C, e) => new C.Credit(attributionHtml(e), true);
const scheme = (C, e) => (e.projection === 'EPSG:4326' ? new C.GeographicTilingScheme() : new C.WebMercatorTilingScheme());
const rectangle = (C, e) => (e.bounds ? C.Rectangle.fromDegrees(...e.bounds) : undefined);

/** An imagery provider for an entry of kind xyz, wmts or wms. */
export function imageryProvider(C, e) {
  const common = {
    tilingScheme: scheme(C, e), tileWidth: e.tileSize, tileHeight: e.tileSize,
    minimumLevel: e.minZoom, maximumLevel: e.maxZoom, rectangle: rectangle(C, e), credit: credit(C, e),
  };
  if (e.kind === 'xyz') {
    return new C.UrlTemplateImageryProvider({ ...common, url: cesiumTemplate(e.url),
                                              ...(e.subdomains ? { subdomains: e.subdomains } : {}) });
  }
  if (e.kind === 'wmts') {
    return new C.WebMapTileServiceImageryProvider({
      ...common, url: e.url, layer: e.layer, style: e.style, format: e.format, tileMatrixSetID: e.tileMatrixSet,
      tileMatrixLabels: tileGrid(e).matrixIds, ...(e.subdomains ? { subdomains: e.subdomains } : {}),
    });
  }
  if (e.kind === 'wms') {
    const crs = e.projection;
    return new C.WebMapServiceImageryProvider({
      ...common, url: e.url, layers: e.layers,
      parameters: { format: e.format, styles: e.styles, transparent: false, version: e.version },
      ...(e.version === '1.3.0' ? { crs } : { srs: crs }),
    });
  }
  throw new Error(`${e.id}: not imagery`);
}

/** A terrain provider for an entry of kind quantized-mesh, terrarium or terrain-rgb. */
export async function terrainProvider(C, e) {
  if (e.kind === 'quantized-mesh') return C.CesiumTerrainProvider.fromUrl(e.url, { credit: credit(C, e) });
  if (e.kind === 'terrarium' || e.kind === 'terrain-rgb') return new RgbTerrainProvider(C, e);
  throw new Error(`${e.id}: not terrain`);
}

/** Pixels of an image (ImageBitmap or HTMLImageElement). */
function pixels(img) {
  const w = img.width, h = img.height;
  const canvas = typeof OffscreenCanvas !== 'undefined' ? new OffscreenCanvas(w, h)
    : Object.assign(document.createElement('canvas'), { width: w, height: h });
  const ctx = canvas.getContext('2d', { willReadFrequently: true });
  ctx.drawImage(img, 0, 0);
  return { data: ctx.getImageData(0, 0, w, h).data, width: w, height: h };
}

/**
 * Terrain from Terrarium or Terrain-RGB PNG/WebP tiles (Web Mercator XYZ): each
 * tile decoded into a 65 × 65 heightmap (bilinear between pixel centres; the
 * edges are shared with the neighbours, within a pixel — skirts hide the
 * rest). Above maxZoom CesiumJS refines the last tiles itself (no children).
 * The TerrainProvider interface of CesiumJS ≥ 1.107.
 */
export class RgbTerrainProvider {
  constructor(C, e) {
    this.C = C;
    this.entry = e;
    this.decode = terrainDecoder(e.kind);
    this.tilingScheme = new C.WebMercatorTilingScheme();
    this.size = 65;
    this.errorEvent = new C.Event();
    this.credit = credit(C, e);
    this.hasWaterMask = false;
    this.hasVertexNormals = false;
    this.availability = undefined;
    this.ready = true;
    this._levelZeroError = C.TerrainProvider.getEstimatedLevelZeroGeometricErrorForAHeightmap(
      this.tilingScheme.ellipsoid, this.size, this.tilingScheme.getNumberOfXTilesAtLevel(0));
    this._subs = e.subdomains || [];
  }

  getLevelMaximumGeometricError(level) { return this._levelZeroError / (1 << level); }

  getTileDataAvailable(x, y, level) { return level <= this.entry.maxZoom ? undefined : false; }

  loadTileDataAvailability() { return undefined; }

  _url(x, y, level) {
    const n = 2 ** level, s = this._subs.length ? this._subs[(x + y) % this._subs.length] : '';
    return this.entry.url.replace(/\{([^{}]*)\}/g, (m, p) => (
      p === 'z' ? level : p === 'x' ? x : p === 'y' ? y : p === '-y' ? n - 1 - y : p === 's' ? s : m));
  }

  requestTileGeometry(x, y, level, request) {
    const C = this.C, N = this.size, e = this.entry;
    const childTileMask = level < e.maxZoom ? 15 : 0;
    if (level < e.minZoom) {
      return Promise.resolve(new C.HeightmapTerrainData({ buffer: new Float32Array(N * N), width: N, height: N, childTileMask }));
    }
    const res = new C.Resource({ url: this._url(x, y, level), request });
    const p = res.fetchImage({ preferImageBitmap: true, flipY: false, skipColorSpaceConversion: true });
    if (!p) return undefined;                 // throttled: CesiumJS asks again
    return p.then(img => {
      const { data, width: W, height: H } = pixels(img);
      img.close?.();
      const at = (i, j) => { const k = 4 * (j * W + i); return this.decode(data[k], data[k + 1], data[k + 2]); };
      const buf = new Float32Array(N * N);
      for (let r = 0; r < N; r++) {
        const py = Math.min(Math.max((r / (N - 1)) * H - 0.5, 0), H - 1), j0 = Math.floor(py), j1 = Math.min(j0 + 1, H - 1), fy = py - j0;
        for (let c = 0; c < N; c++) {
          const px = Math.min(Math.max((c / (N - 1)) * W - 0.5, 0), W - 1), i0 = Math.floor(px), i1 = Math.min(i0 + 1, W - 1), fx = px - i0;
          buf[r * N + c] = (at(i0, j0) * (1 - fx) + at(i1, j0) * fx) * (1 - fy) + (at(i0, j1) * (1 - fx) + at(i1, j1) * fx) * fy;
        }
      }
      return new C.HeightmapTerrainData({ buffer: buf, width: N, height: N, childTileMask });
    });
  }
}
