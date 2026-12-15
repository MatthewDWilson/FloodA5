// inputs.js — the run's inputs on the CesiumJS map (engine.setInputMarkers,
// setBoundaryLines; viewer-common/js/inputsctl.js decides what and where):
// the point sources as billboards (the symbol per kind from
// viewer-common/js/inputs.js markerCanvas) and the boundary sides as
// polylines a few pixels wide, coloured by their condition. Both are drawn
// over the surfaces: billboards without the depth test, the lines with a
// depth-fail appearance of the same colour.

import { markerCanvas } from '../../viewer-common/js/inputs.js';

const MARKER_PX = 18;            // symbol size (CSS pixels)
const LINE_PX = 3;               // side width (CSS pixels)

export class InputOverlay {
  constructor(viewer) {
    this.viewer = viewer;
    this.billboards = null;
    this.lines = null;
    this.images = new Map();
  }

  get scene() { return this.viewer.scene; }

  _image(kind) {
    let c = this.images.get(kind);
    if (!c) { c = markerCanvas(kind, MARKER_PX, 2); this.images.set(kind, c); }
    return c;
  }

  setMarkers(list) {
    const C = window.Cesium;
    if (this.billboards) { this.scene.primitives.remove(this.billboards); this.billboards = null; }
    if (list?.length) {
      const b = new C.BillboardCollection({ scene: this.scene });
      for (const m of list) {
        b.add({
          position: C.Cartesian3.fromDegrees(m.lon, m.lat, m.h), image: this._image(m.kind),
          width: MARKER_PX, height: MARKER_PX, disableDepthTestDistance: Number.POSITIVE_INFINITY,
          verticalOrigin: C.VerticalOrigin.CENTER, horizontalOrigin: C.HorizontalOrigin.CENTER,
        });
      }
      this.billboards = this.scene.primitives.add(b);
    }
    this.scene.requestRender();
  }

  setLines(seg) {
    const C = window.Cesium;
    if (this.lines) { this.scene.primitives.remove(this.lines); this.lines = null; }
    if (seg?.n) {
      const colors = seg.colors.map(c => C.ColorGeometryInstanceAttribute.fromColor(C.Color.fromCssColorString(c)));
      const instances = new Array(seg.n);
      for (let k = 0; k < seg.n; k++) {
        instances[k] = new C.GeometryInstance({
          geometry: new C.PolylineGeometry({
            positions: [C.Cartesian3.fromDegrees(seg.lonA[k], seg.latA[k], seg.h[k]),
                        C.Cartesian3.fromDegrees(seg.lonB[k], seg.latB[k], seg.h[k])],
            width: LINE_PX, arcType: C.ArcType.NONE, vertexFormat: C.PolylineColorAppearance.VERTEX_FORMAT,
          }),
          // (a depth-fail appearance with per-instance colours needs its own colour attribute too)
          attributes: { color: colors[seg.code[k]] || colors[0], depthFailColor: colors[seg.code[k]] || colors[0] },
        });
      }
      this.lines = this.scene.primitives.add(new C.Primitive({
        geometryInstances: instances,
        appearance: new C.PolylineColorAppearance({ translucent: false }),
        depthFailAppearance: new C.PolylineColorAppearance({ translucent: false }),
        asynchronous: true,
      }));
    }
    this.scene.requestRender();
  }
}
