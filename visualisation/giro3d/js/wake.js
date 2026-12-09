// wake.js — the boat's wake on the water (boat v2): the ribbons of
// viewer-common/js/boat-effects.js wakeRibbons (the wash behind the stern,
// the two arms of the Kelvin wake at speed) put on the drawn water surface
// (boat-physics.js waterLevelAt: the flood level, the smooth surface and the
// blend of smooth playback) a few centimetres above it, and drawn with foam
// made in the shader (value noise). Transparent, after the water (water.js:
// renderOrder 2), not written to the depth buffer; the boat's mask hides it
// inside the hull.

import * as THREE from 'three';
import { geodeticToEcef } from '../../viewer-common/js/geometry.js';
import { waterLevelAt } from '../../viewer-common/js/boat-physics.js';
import { WAKE_DEFAULTS, allocWake, wakeRibbons } from '../../viewer-common/js/boat-effects.js';

export const WAKE_ORDER = 3;
const LIFT = 0.04;          // m above the drawn water
const REBASE = 2000;        // m: the positions' centre moves with the boat beyond this

const VERTEX = `
#include <common>
#include <logdepthbuf_pars_vertex>
attribute float aAge, aSide, aCross, aAlong, aStrength, aKind;
varying float vAge, vSide, vCross, vAlong, vStrength, vKind;
void main() {
  vAge = aAge; vSide = aSide; vCross = aCross; vAlong = aAlong; vStrength = aStrength; vKind = aKind;
  gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
  #include <logdepthbuf_vertex>
}
`;

const FRAGMENT = `
#include <common>
#include <logdepthbuf_pars_fragment>
uniform float uMaxAge, uTime, uOpacity;
varying float vAge, vSide, vCross, vAlong, vStrength, vKind;
float fa5Hash(vec2 p) { return fract(sin(dot(p, vec2(127.1, 311.7))) * 43758.5453); }
float fa5Noise(vec2 p) {
  vec2 i = floor(p), f = fract(p), u = f * f * (3.0 - 2.0 * f);
  return mix(mix(fa5Hash(i), fa5Hash(i + vec2(1.0, 0.0)), u.x), mix(fa5Hash(i + vec2(0.0, 1.0)), fa5Hash(i + vec2(1.0, 1.0)), u.x), u.y);
}
float fa5Fbm(vec2 p) {
  float s = 0.0, a = 0.5;
  for (int k = 0; k < 4; k++) { s += a * fa5Noise(p); p = p * 2.03 + vec2(17.1, 3.7); a *= 0.5; }
  return s;
}
void main() {
  #include <logdepthbuf_fragment>
  float x = clamp(vAge / uMaxAge, 0.0, 1.0);
  float fade = (1.0 - x) * (1.0 - x) * (1.0 + 2.0 * x) * (1.0 - 0.35 * x);     // boat-effects.js wakeFade
  float s = abs(vSide), a;
  vec3 col;
  if (vKind < 0.5) {
    // the wash: streaks of foam along the track — dense at the stern (the stern wash), breaking up and
    // thinning with age
    float n = fa5Fbm(vec2(vCross * 1.6, vAlong * 0.35 - uTime * 0.3));
    float young = exp(-vAge / 1.5);
    float cover = mix(0.5, 0.15, x) + 0.3 * young;
    float foam = smoothstep(1.0 - cover - 0.1, 1.0 - cover + 0.1, n);
    a = foam * (0.45 + 0.4 * young) * (1.0 - smoothstep(0.6, 1.0, s));
    col = vec3(0.96, 0.98, 1.0);
  } else {
    // an arm: a ridge across the band, broken into whitecaps along it
    float n = fa5Fbm(vec2(vCross * 2.0, vAlong * 0.5));
    float crest = 1.0 - s;
    a = crest * (0.4 + 0.5 * smoothstep(0.45, 0.75, n));
    col = vec3(0.9, 0.95, 1.0);
  }
  a *= vStrength * fade * uOpacity;
  if (a < 0.004) discard;
  gl_FragColor = vec4(col, a);
}
`;

export class WakeMesh {
  constructor(instance, params = WAKE_DEFAULTS) {
    this.instance = instance;
    this.p = params;
    this.buf = allocWake(Math.ceil(params.maxAge / params.interval) + 3);
    const nV = this.buf.lon.length;
    const g = new THREE.BufferGeometry();
    const attr = (name, k) => { const a = new THREE.BufferAttribute(new Float32Array(k * nV), k); a.setUsage(THREE.DynamicDrawUsage); g.setAttribute(name, a); return a; };
    this.pos = attr('position', 3);
    this.attrs = { aAge: attr('aAge', 1), aSide: attr('aSide', 1), aCross: attr('aCross', 1), aAlong: attr('aAlong', 1),
                   aStrength: attr('aStrength', 1), aKind: attr('aKind', 1) };
    this.index = new THREE.BufferAttribute(new Uint32Array(this.buf.index.length), 1);
    this.index.setUsage(THREE.DynamicDrawUsage);
    g.setIndex(this.index);
    g.setDrawRange(0, 0);
    this.material = new THREE.ShaderMaterial({
      vertexShader: VERTEX, fragmentShader: FRAGMENT, transparent: true, depthWrite: false, side: THREE.DoubleSide,
      uniforms: { uMaxAge: { value: params.maxAge }, uTime: { value: 0 }, uOpacity: { value: 1 } },
    });
    this.object3d = new THREE.Mesh(g, this.material);
    this.object3d.name = 'flooda5-boat-wake';
    this.object3d.frustumCulled = false;
    this.object3d.renderOrder = WAKE_ORDER;
    this.object3d.raycast = () => {};
    this.centre = null;
    this.nVert = 0;
    this.stats = { wet: 0, arms: 0 };     // (scripts: vertices on wet cells, the strongest arm)
  }

  /**
   * Rebuild from the wake (boat-effects.js) on the surface `sv` (boat.js
   * _sampleView): head = the stern now, now = time (s), beam (m).
   */
  update(wake, head, now, beam, sv) {
    const b = wakeRibbons(wake, head, now, beam, this.buf, this.p);
    this.nVert = b.nVert;
    const g = this.object3d.geometry;
    if (b.nVert === 0) { g.setDrawRange(0, 0); return; }
    const hc = waterLevelAt(sv, head.lon, head.lat), h0 = hc ? hc.level : 0;
    if (!this.centre || Math.hypot(...geodeticToEcef(head.lon, head.lat, h0).map((x, k) => x - this.centre[k])) > REBASE) {
      this.centre = geodeticToEcef(head.lon, head.lat, h0);
      this.object3d.position.set(...this.centre);
      this.object3d.updateMatrixWorld(true);
    }
    const P = this.pos.array, A = this.attrs, c = this.centre;
    let arms = 0, wet = 0;
    for (let v = 0; v < b.nVert; v++) {
      const s = waterLevelAt(sv, b.lon[v], b.lat[v]);
      const isWet = !!(s && s.wet), h = s ? s.level : h0;
      const e = geodeticToEcef(b.lon[v], b.lat[v], h + LIFT);
      P[3 * v] = e[0] - c[0]; P[3 * v + 1] = e[1] - c[1]; P[3 * v + 2] = e[2] - c[2];
      A.aAge.array[v] = b.age[v]; A.aSide.array[v] = b.side[v]; A.aCross.array[v] = b.cross[v];
      A.aAlong.array[v] = b.along[v]; A.aStrength.array[v] = isWet ? b.strength[v] : 0; A.aKind.array[v] = b.kind[v];
      if (isWet) wet++;
      if (b.kind[v] > 0.5 && isWet) arms = Math.max(arms, b.strength[v]);
    }
    this.stats = { wet, arms };
    this.index.array.set(b.index.subarray(0, b.nIdx));
    for (const a of [this.pos, ...Object.values(A)]) { a.clearUpdateRanges(); a.addUpdateRange(0, a.itemSize * b.nVert); a.needsUpdate = true; }
    this.index.clearUpdateRanges(); this.index.addUpdateRange(0, b.nIdx); this.index.needsUpdate = true;
    g.setDrawRange(0, b.nIdx);
    this.material.uniforms.uTime.value = now;
  }

  dispose() {
    this.object3d.geometry.dispose();
    this.material.dispose();
  }
}
