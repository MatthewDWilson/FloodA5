// osmbuildings.js — OpenStreetMap buildings on the Giro3D map
// (engine.setOsmBuildings, setOsmBuildingColours; viewer-common/js/buildingsctl.js
// decides what, viewer-common/js/osm-buildings.js builds the mesh): one
// THREE.Mesh of every building, extruded, with a colour and an alpha per
// vertex (the building's depth class, semi-transparent; alpha 0 hides one),
// placed relative to a local origin (ECEF values in float32 would shake at
// street level). The scene has no lights (the Google tiles are unlit), so the
// material is unlit and the walls and roofs are shaded once, by their
// direction to the sun, into the vertex colours.

import * as THREE from 'three';
import { vertexColours } from '../../viewer-common/js/osm-buildings.js';

/** Drawn after the bed (1) and before the water (2): the water then covers the parts under it. */
const ORDER = 1.5;

// sRGB 0–255 → linear 0–255 (the renderer's colours are linear; its output is sRGB)
const LINEAR = Uint8Array.from({ length: 256 }, (_, i) => Math.round(255 * new THREE.Color().setRGB(i / 255, 0, 0, THREE.SRGBColorSpace).r));

export class OsmBuildingsLayer {
  constructor(engine) {
    this.engine = engine;
    this.mesh = null;
    this.geom = null;            // extrudeBuildings' result
    this.shade = null;           // per vertex, 0–1
    this.rgba = null;            // per building (the last colours)
  }

  get instance() { return this.engine.instance; }

  clear() {
    if (!this.mesh) return;
    this.instance.scene.remove(this.mesh);
    this.mesh.geometry.dispose(); this.mesh.material.dispose();
    this.mesh = null; this.geom = null;
    this.instance.notifyChange();
  }

  /** The buildings' mesh (extrudeBuildings) or null: none. */
  set(g) {
    this.clear();
    if (!g?.indices.length) return;
    const nv = g.vertexStart[g.n];
    const geo = new THREE.BufferGeometry();
    geo.setAttribute('position', new THREE.BufferAttribute(Float32Array.from(g.positions), 3));
    geo.setAttribute('normal', new THREE.BufferAttribute(g.normals, 3));
    this.colors = new Uint8Array(4 * nv);
    geo.setAttribute('color', new THREE.BufferAttribute(this.colors, 4, true));
    geo.setIndex(new THREE.BufferAttribute(g.indices, 1));
    geo.computeBoundingSphere();
    // shading: roofs and sunlit walls light, walls away from the sun darker (the sun as the engine's)
    const o = new THREE.Vector3(...g.origin);
    const sun = (this.engine._sunDir?.clone() ?? o.clone()).normalize();
    this.shade = new Float32Array(nv);
    for (let v = 0; v < nv; v++) {
      const d = g.normals[3 * v] * sun.x + g.normals[3 * v + 1] * sun.y + g.normals[3 * v + 2] * sun.z;
      this.shade[v] = 0.62 + 0.38 * Math.max(d, 0);
    }
    const mat = new THREE.MeshBasicMaterial({
      vertexColors: true, transparent: true, depthWrite: true, side: THREE.FrontSide, alphaTest: 0.01,
    });
    const mesh = new THREE.Mesh(geo, mat);
    mesh.name = 'flooda5-osm-buildings';
    mesh.position.copy(o);
    mesh.renderOrder = ORDER;
    this.instance.scene.add(mesh);
    mesh.updateMatrixWorld(true);
    this.mesh = mesh; this.geom = g;
    if (this.rgba?.length === 4 * g.n) this.setColours(this.rgba); else this.instance.notifyChange();
  }

  /** RGBA per building (Uint8Array, sRGB; alpha 0: not drawn), or null: every building hidden. */
  setColours(rgba) {
    this.rgba = rgba;
    if (!this.mesh) return;
    const g = this.geom, c = this.colors;
    if (!rgba) c.fill(0);
    else {
      vertexColours(rgba, g.vertexStart, c);
      for (let v = 0, n = g.vertexStart[g.n]; v < n; v++) {
        const s = this.shade[v];
        c[4 * v] = Math.round(LINEAR[c[4 * v]] * s);
        c[4 * v + 1] = Math.round(LINEAR[c[4 * v + 1]] * s);
        c[4 * v + 2] = Math.round(LINEAR[c[4 * v + 2]] * s);
      }
    }
    this.mesh.geometry.getAttribute('color').needsUpdate = true;
    this.instance.notifyChange();
  }
}
