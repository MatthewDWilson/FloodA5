// inputs.js — the run's inputs on the Giro3D map (engine.setInputMarkers,
// setBoundaryLines; viewer-common/js/inputsctl.js decides what and where):
// the point sources as screen-sized symbols (one THREE.Points per kind, the
// symbol a canvas texture from viewer-common/js/inputs.js markerCanvas) and
// the boundary sides as coloured segments (LineSegments2: lines a few pixels
// wide; plain one-pixel LineSegments if that module does not load). Both are
// drawn over the surfaces (no depth test) and placed relative to a local
// origin (ECEF values in float32 would shake at street level).

import * as THREE from 'three';
import Ellipsoid from '@giro3d/giro3d/core/geographic/Ellipsoid.js';
import { markerCanvas } from '../../viewer-common/js/inputs.js';

const ELL = Ellipsoid.WGS84;
const MARKER_PX = 18;            // symbol size (CSS pixels)
const LINE_PX = 3;               // side width (CSS pixels)
const ORDER = 9000;              // drawn after the surfaces and the 3D tiles

/** The wide-line classes of three's examples (null if they do not load: thin lines instead). */
let wide = null;
function wideLines() {
  wide ??= Promise.all([
    import('three/examples/jsm/lines/LineSegments2.js'),
    import('three/examples/jsm/lines/LineSegmentsGeometry.js'),
    import('three/examples/jsm/lines/LineMaterial.js'),
  ]).then(([a, b, c]) => ({ LineSegments2: a.LineSegments2, LineSegmentsGeometry: b.LineSegmentsGeometry, LineMaterial: c.LineMaterial }))
    .catch(() => null);
  return wide;
}

export class InputOverlay {
  constructor(engine) {
    this.engine = engine;
    this.markers = null;           // THREE.Group of Points
    this.lines = null;             // LineSegments2 | LineSegments
    this.textures = new Map();
    this.job = 0;
  }

  get instance() { return this.engine.instance; }

  _texture(kind) {
    let t = this.textures.get(kind);
    if (!t) {
      t = new THREE.CanvasTexture(markerCanvas(kind, MARKER_PX, 2));
      t.colorSpace = THREE.SRGBColorSpace;
      this.textures.set(kind, t);
    }
    return t;
  }

  _remove(obj) {
    if (!obj) return;
    this.instance.scene.remove(obj);
    obj.traverse(o => { o.geometry?.dispose(); o.material?.dispose(); });   // (the symbols' textures are kept)
    this.instance.notifyChange();
  }

  /** The local origin of a set of points (lon, lat, h). */
  static origin(lons, lats, hs) {
    let x = 0, y = 0, z = 0, n = 0;
    for (let k = 0; k < lons.length; k++) {
      if (!Number.isFinite(lons[k])) continue;
      const p = ELL.toCartesian(lats[k], lons[k], hs[k]);
      x += p.x; y += p.y; z += p.z; n++;
    }
    return n ? new THREE.Vector3(x / n, y / n, z / n) : new THREE.Vector3();
  }

  setMarkers(list) {
    this._remove(this.markers); this.markers = null;
    if (!list?.length) return;
    const o = InputOverlay.origin(list.map(m => m.lon), list.map(m => m.lat), list.map(m => m.h));
    const group = new THREE.Group();
    group.name = 'flooda5-input-markers';
    group.position.copy(o);
    const dpr = this.instance.renderer.getPixelRatio?.() || 1;
    const kinds = [...new Set(list.map(m => m.kind))];
    for (const kind of kinds) {
      const ms = list.filter(m => m.kind === kind);
      const pos = new Float32Array(ms.length * 3);
      ms.forEach((m, k) => {
        const p = ELL.toCartesian(m.lat, m.lon, m.h).sub(o);
        pos[3 * k] = p.x; pos[3 * k + 1] = p.y; pos[3 * k + 2] = p.z;
      });
      const g = new THREE.BufferGeometry();
      g.setAttribute('position', new THREE.BufferAttribute(pos, 3));
      g.computeBoundingSphere();
      const pts = new THREE.Points(g, new THREE.PointsMaterial({
        map: this._texture(kind), size: MARKER_PX * dpr, sizeAttenuation: false, transparent: true,
        alphaTest: 0.05, depthTest: false, depthWrite: false,
      }));
      pts.renderOrder = ORDER + 1;
      pts.frustumCulled = false;
      group.add(pts);
    }
    this.instance.scene.add(group);
    group.updateMatrixWorld(true);
    this.markers = group;
    this.instance.notifyChange();
  }

  async setLines(seg) {
    const job = ++this.job;
    this._remove(this.lines); this.lines = null;
    if (!seg?.n) return;
    const W = await wideLines();
    if (job !== this.job) return;
    const n = seg.n;
    const o = InputOverlay.origin(seg.lonA, seg.latA, seg.h);
    const pos = new Float32Array(n * 6), col = new Float32Array(n * 6);
    const rgb = seg.colors.map(c => new THREE.Color(c).convertSRGBToLinear());
    for (let k = 0; k < n; k++) {
      const a = ELL.toCartesian(seg.latA[k], seg.lonA[k], seg.h[k]).sub(o);
      const b = ELL.toCartesian(seg.latB[k], seg.lonB[k], seg.h[k]).sub(o);
      pos.set([a.x, a.y, a.z, b.x, b.y, b.z], 6 * k);
      const c = rgb[seg.code[k]] || rgb[0];
      col.set([c.r, c.g, c.b, c.r, c.g, c.b], 6 * k);
    }
    let obj;
    if (W) {
      const g = new W.LineSegmentsGeometry();
      g.setPositions(pos); g.setColors(col);
      const m = new W.LineMaterial({ linewidth: LINE_PX, vertexColors: true, depthTest: false, depthWrite: false, transparent: true });
      obj = new W.LineSegments2(g, m);
      // (LineSegments2 sets the material's resolution from the viewport before each render)
    } else {
      const g = new THREE.BufferGeometry();
      g.setAttribute('position', new THREE.BufferAttribute(pos, 3));
      g.setAttribute('color', new THREE.BufferAttribute(col, 3));
      obj = new THREE.LineSegments(g, new THREE.LineBasicMaterial({ vertexColors: true, depthTest: false, depthWrite: false, transparent: true }));
    }
    obj.name = 'flooda5-boundary-sides';
    obj.position.copy(o);
    obj.renderOrder = ORDER;
    obj.frustumCulled = false;
    this.instance.scene.add(obj);
    obj.updateMatrixWorld(true);
    this.lines = obj;
    this.lines.wide = !!W;
    this.instance.notifyChange();
  }
}
