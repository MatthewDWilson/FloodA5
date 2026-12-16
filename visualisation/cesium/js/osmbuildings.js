// osmbuildings.js — OpenStreetMap buildings on the CesiumJS map
// (engine.setOsmBuildings, setOsmBuildingColours; viewer-common/js/buildingsctl.js
// decides what, viewer-common/js/osm-buildings.js builds the mesh): one
// Primitive with a geometry instance per building (positions in double
// precision: Cesium draws them relative to the eye), translucent, lit by the
// scene, and coloured per instance — a new frame or threshold only changes the
// instances' colour and show attributes.

export class OsmBuildingsLayer {
  constructor(viewer) {
    this.viewer = viewer;
    this.primitive = null;
    this.n = 0;
    this.rgba = null;            // the colours to apply (also before the primitive is ready)
    this.applied = null;
    this._onRender = () => this._apply();
    viewer.scene.postRender.addEventListener(this._onRender);
  }

  get scene() { return this.viewer.scene; }

  clear() {
    if (this.primitive) { this.scene.primitives.remove(this.primitive); this.primitive = null; }
    this.n = 0; this.applied = null;
    this.scene.requestRender();
  }

  /** The buildings' mesh (extrudeBuildings) or null: none. */
  set(g) {
    const C = window.Cesium;
    this.clear();
    if (!g?.indices.length) return;
    const instances = [];
    const [ox, oy, oz] = g.origin;
    for (let b = 0; b < g.n; b++) {
      const vs = g.vertexStart[b], ve = g.vertexStart[b + 1], is = g.indexStart[b], ie = g.indexStart[b + 1];
      if (ie <= is) continue;
      const p = new Float64Array(3 * (ve - vs));
      for (let v = vs; v < ve; v++) {
        p[3 * (v - vs)] = g.positions[3 * v] + ox; p[3 * (v - vs) + 1] = g.positions[3 * v + 1] + oy; p[3 * (v - vs) + 2] = g.positions[3 * v + 2] + oz;
      }
      const idx = (ve - vs) < 65536 ? new Uint16Array(ie - is) : new Uint32Array(ie - is);
      for (let i = is; i < ie; i++) idx[i - is] = g.indices[i] - vs;
      const geometry = new C.Geometry({
        attributes: {
          position: new C.GeometryAttribute({ componentDatatype: C.ComponentDatatype.DOUBLE, componentsPerAttribute: 3, values: p }),
          normal: new C.GeometryAttribute({ componentDatatype: C.ComponentDatatype.FLOAT, componentsPerAttribute: 3,
                                           values: g.normals.slice(3 * vs, 3 * ve) }),
        },
        indices: idx, primitiveType: C.PrimitiveType.TRIANGLES, boundingSphere: C.BoundingSphere.fromVertices(p),
      });
      instances.push(new C.GeometryInstance({
        geometry, id: `flooda5-osm-${b}`,
        attributes: { color: new C.ColorGeometryInstanceAttribute(0.9, 0.9, 0.9, 0.0), show: new C.ShowGeometryInstanceAttribute(false) },
      }));
    }
    this.n = g.n;
    this.ids = instances.map(i => Number(i.id.slice(12)));
    this.primitive = this.scene.primitives.add(new C.Primitive({
      geometryInstances: instances,
      appearance: new C.PerInstanceColorAppearance({ translucent: true, closed: true }),
      asynchronous: false, allowPicking: false,
    }));
    this.applied = null;
    this.scene.requestRender();
  }

  /** RGBA per building (Uint8Array; alpha 0: not drawn), or null: every building hidden. */
  setColours(rgba) {
    this.rgba = rgba;
    this._apply();
    this.scene.requestRender();
  }

  // set the instances' attributes once the primitive is ready (after its first update)
  _apply() {
    const P = this.primitive;
    if (!P || !P.ready || this.applied === this.rgba) return;
    const rgba = this.rgba;
    for (const b of this.ids) {
      const a = P.getGeometryInstanceAttributes(`flooda5-osm-${b}`);
      if (!a) continue;
      const al = rgba && rgba.length === 4 * this.n ? rgba[4 * b + 3] : 0;
      a.show = new Uint8Array([al > 0 ? 1 : 0]);
      if (al > 0) a.color = new Uint8Array([rgba[4 * b], rgba[4 * b + 1], rgba[4 * b + 2], al]);
    }
    this.applied = rgba;
    this.scene.requestRender();
  }
}
