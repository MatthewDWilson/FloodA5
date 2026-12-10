// water.js — the water and bed surfaces as three.js meshes for Giro3D
// (the model and its uniforms: viewer-common/js/surface.js).
//
// One three.js mesh per surface, positions relative to an ECEF centre
// (Object3D position, float64 on the CPU: three forms the model-view matrix in
// double precision, so street-level views do not jitter). Water and bed share
// one BufferGeometry (0.10.2: the same vertices, two materials); on large
// meshes its arrays are dropped from memory once on the GPU. A new frame rewrites the
// float DataTextures of its slot (two slots: smooth playback, 0.9.2). The shader includes three's logarithmic-depth chunks so
// that depth testing against Giro3D's tiles is right whichever depth buffer
// the renderer uses. Needs WebGL 2 (texelFetch).

import * as THREE from 'three';
import { buildSurface, packCellValues, packStatic, finiteMedian } from '../../viewer-common/js/geometry.js';
import { colormapTable } from '../../viewer-common/js/colormaps.js';
import { defaultStyle, glslHelpers, glslFragmentHelpers, glslSurfaceVertex } from '../../viewer-common/js/surface.js';
import { FLOW_GLSL } from '../../viewer-common/js/flow.js';

/** Uniform names: uDepth, uDepth1, uMinDepth, … */
const U = k => `u${k[0].toUpperCase()}${k.slice(1)}`;

const VERTEX = `
#include <common>
#include <logdepthbuf_pars_vertex>
${glslHelpers()}
attribute float cell;
attribute float edge;
attribute float corner;          // smooth surface: the vertex's corner (−1 at the centre; unset until smoothing is first on)
uniform sampler2D uDepth, uDepth1, uCvar, uCvar1, uStatic, uCorner, uCorner1, uGrad, uGrad1;
uniform float uTexW, uStaticW, uCornerW, uGradW, uNCorners, uW, uMinDepth, uH0, uOffset, uMode, uCmode, uExag,
              uDepthBias, uBiasNear, uBiasFar, uSmooth, uBlend, uShade;
uniform vec3 uCentre;
uniform vec3 uFlowE, uFlowN;      // flow tracing: the trail texture's plane (flow.js)
uniform vec4 uFlowBox;
varying float vDepth;
varying float vCval;
varying float vEdge;
varying vec3 vPos;
varying vec3 vUp;
varying vec2 vGrad;
varying vec2 vFlow;
void main() {${glslSurfaceVertex(U, 'cell', 'corner')}
  vFlow = ${FLOW_GLSL.waterVertex('position', 'uFlowE', 'uFlowN', 'uFlowBox')};
  vec3 n = fa5Normal(position + uCentre);
  // (the mesh's matrix is a translation to uCentre: model = world − uCentre)
  vec3 p0 = position + n * (level + uOffset - uH0);
  vec3 p = fa5DepthBias(p0, cameraPosition - uCentre, uDepthBias, vec2(uBiasNear, uBiasFar));
  vDepth = d;
  vEdge = edge;
  vCval = cval;
  vPos = p0; vUp = n; vGrad = grad;
  gl_Position = projectionMatrix * modelViewMatrix * vec4(p, 1.0);
  #include <logdepthbuf_vertex>
}
`;

const FRAGMENT = `
#include <common>
#include <logdepthbuf_pars_fragment>
${glslHelpers()}${glslFragmentHelpers()}${FLOW_GLSL.waterHelpers()}
uniform sampler2D uCmap, uFlow;
uniform float uCmin, uCmax, uAlpha, uMinDepth, uMode, uBorders, uSmooth, uShadeExag, uShade, uFlowOn;
uniform vec3 uFlowColor;
varying float vDepth;
varying float vCval;
varying float vEdge;
varying vec3 vPos;
varying vec3 vUp;
varying vec2 vGrad;
varying vec2 vFlow;
// three.js declares no fragment output for an explicit GLSL3 ShaderMaterial
layout(location = 0) out highp vec4 fa5FragColor;
void main() {
  float line = fa5Border(vEdge, uBorders);
  if (uMode < 1.5 && vDepth < uMinDepth) discard;
  #include <logdepthbuf_fragment>
  vec3 c = texture(uCmap, fa5MapCoord(vCval, uCmin, uCmax)).rgb;
  if (uSmooth > 0.5) c = clamp(c * fa5Shading(uShade, vGrad, vPos, normalize(vUp), uShadeExag), 0.0, 1.0);
  c = mix(c, vec3(1.0), line);
  float flow = fa5FlowAt(uFlow, vFlow, uFlowOn);       // flow tracing: the streaks over the colours
  c = mix(c, uFlowColor, flow);
  fa5FragColor = vec4(c, max(max(uAlpha, line), flow));
}
`;

const STYLE_UNIFORMS = { mode: 'uMode', cmode: 'uCmode', cmin: 'uCmin', cmax: 'uCmax', alpha: 'uAlpha',
                         minDepth: 'uMinDepth', exag: 'uExag', offset: 'uOffset', borders: 'uBorders',
                         depthBias: 'uDepthBias', biasNear: 'uBiasNear', biasFar: 'uBiasFar', smooth: 'uSmooth', blend: 'uBlend', shadeExag: 'uShadeExag',
                         shade: 'uShade' };

/** The textures of slots 0 and 1 (smooth playback). */
const SLOT_TEX = { corner: ['uCorner', 'uCorner1'], grad: ['uGrad', 'uGrad1'] };

/**
 * Meshes of at least this many cells keep no CPU copy of their geometry once it is on
 * the GPU (three's BufferAttribute.onUpload): nothing reads it after that (picking uses the
 * basemap, the boat the mesh, the bounds are computed before), and it is the largest
 * allocation of a large mesh. Smaller meshes keep it, so that a lost WebGL context restores.
 */
export const RELEASE_CELLS = 1_000_000;

/** The geometry of each mesh and its static texture (bed, datum), shared by its surfaces built at the same h0. */
const SHARED = new WeakMap();

/** Drop an attribute's array once uploaded (this: the attribute). */
function releaseArray() { this.array = null; }

/** The surface geometry of `mesh` at height h0: shared with the mesh's other surfaces (counted). */
function sharedGeometry(mesh, h0) {
  const hit = SHARED.get(mesh);
  if (hit && hit.h0 === h0 && hit.users > 0) { hit.users++; return hit; }
  const surface = buildSurface(mesh, h0);
  const g = new THREE.BufferGeometry();
  const release = mesh.nCells >= RELEASE_CELLS;
  const attr = (a, k) => { const b = new THREE.BufferAttribute(a, k); return release ? b.onUpload(releaseArray) : b; };
  g.setAttribute('position', attr(surface.positions, 3));
  g.setAttribute('cell', attr(surface.cell, 1));
  g.setAttribute('edge', attr(surface.edge, 1));
  g.setIndex(attr(surface.indices, 1));
  g.computeBoundingSphere();
  g.computeBoundingBox();              // (both now: the positions may be gone when they are asked for)
  const st = packStatic(mesh.elevation, mesh.base, mesh.nCells);
  const stat = floatTexture(st);
  if (release) stat.onUpdate = () => { stat.image.data = null; };       // (uploaded once: never changes)
  const entry = { geometry: g, static: stat, staticW: st.width, h0, centre: surface.centre, users: 1, released: release };
  if (!hit || hit.users === 0) SHARED.set(mesh, entry);     // (a second h0 meanwhile: its own geometry, not shared)
  return entry;
}

export class SurfaceMesh {
  /**
   * @param {object} instance  Giro3D Instance
   * @param {object} mesh      parsed mesh (protocol.js)
   * @param {object} opts      {role: 'water'|'bed', h0, show}
   */
  static async create(instance, mesh, opts = {}) {
    const s = new SurfaceMesh(instance, mesh, opts);
    await instance.add(s.object3d);
    instance.notifyChange();
    return s;
  }

  constructor(instance, mesh, { role = 'water', h0, show = true } = {}) {
    this.instance = instance;
    this.role = role;
    this.n = mesh.nCells;
    this.h0 = Number.isFinite(h0) ? h0 : (finiteMedian(mesh.base) || 0);
    this.style = defaultStyle(role);
    this.shared = sharedGeometry(mesh, this.h0);
    const g = this.shared.geometry, surface = { centre: this.shared.centre };
    const zero = () => floatTexture(packCellValues(new Float32Array(0), this.n));
    const one = () => floatTexture({ data: new Float32Array(4), width: 1, height: 1 });
    this.depthTex = [zero(), zero()];            // slots 0 and 1
    this.cvarTex = [zero(), zero()];
    const s = this.style;
    this.material = new THREE.ShaderMaterial({
      glslVersion: THREE.GLSL3,
      vertexShader: VERTEX,
      fragmentShader: FRAGMENT,
      uniforms: {
        uDepth: { value: this.depthTex[0] }, uDepth1: { value: this.depthTex[1] },
        uCvar: { value: this.cvarTex[0] }, uCvar1: { value: this.cvarTex[1] },
        uStatic: { value: this.shared.static },
        uCmap: { value: colormapTexture(s.colormap) },
        uTexW: { value: this.depthTex[0].image.width },
        uW: { value: 0 },
        uStaticW: { value: this.shared.staticW },
        uCentre: { value: new THREE.Vector3(...surface.centre) },
        uH0: { value: this.h0 },
        uOffset: { value: s.offset }, uMode: { value: s.mode }, uCmode: { value: s.cmode },
        uCmin: { value: s.cmin }, uCmax: { value: s.cmax }, uAlpha: { value: s.alpha },
        uMinDepth: { value: s.minDepth }, uExag: { value: s.exag },
        uBorders: { value: s.borders }, uDepthBias: { value: s.depthBias },
        uBiasNear: { value: s.biasNear }, uBiasFar: { value: s.biasFar },
        uCorner: { value: one() }, uCorner1: { value: one() }, uCornerW: { value: 1 },
        uGrad: { value: one() }, uGrad1: { value: one() }, uGradW: { value: 1 }, uNCorners: { value: 0 },
        uSmooth: { value: s.smooth }, uBlend: { value: s.blend }, uShadeExag: { value: s.shadeExag },
        uShade: { value: s.shade },
        uFlow: { value: one() }, uFlowOn: { value: 0 }, uFlowColor: { value: new THREE.Vector3(1, 1, 1) },
        uFlowE: { value: new THREE.Vector3(1, 0, 0) }, uFlowN: { value: new THREE.Vector3(0, 1, 0) },
        uFlowBox: { value: new THREE.Vector4(0, 0, 1, 1) },
      },
      transparent: role !== 'bed' || s.alpha < 1,     // the bed: opaque unless its opacity is < 1
      depthWrite: role === 'bed' && s.alpha >= 1,
      side: THREE.DoubleSide,
    });
    this.object3d = new THREE.Mesh(g, this.material);
    this._flowNone = this.material.uniforms.uFlow.value;      // (flow tracing off: an empty texture)
    this.object3d.name = `flooda5-${role}`;
    this.object3d.position.set(...surface.centre);
    this.object3d.frustumCulled = false;            // vertices move in the shader
    // Not raycastable: the globe controls raycast the scene every frame to find
    // the ground, and a brute-force pass over millions of vertices (whose
    // CPU positions are not where the shader draws them anyway) starves tile
    // loading. Picking uses the basemap (engine.pickLonLat).
    this.object3d.raycast = () => {};
    this.object3d.renderOrder = role === 'bed' ? 1 : 2;
    if (show === false) this.object3d.visible = false;
    this.object3d.updateMatrixWorld(true);
    // Giro3D turns three.js's shader error checks off: check this program once
    // it has been compiled, so a broken shader is reported, not silently blank.
    this.object3d.onAfterRender = renderer => {
      this.object3d.onAfterRender = () => {};
      checkProgram(renderer, this.material, role);
    };
  }

  /** Frame depths (Float32Array, mesh order) into texture slot 0 or 1. */
  setDepth(depth, slot = 0) {
    const t = this.depthTex[slot];
    packCellValues(depth, this.n, t.image.data);
    t.needsUpdate = true;
    this.instance.notifyChange();
  }

  /** Smooth playback: the weight of slot 1 (0: slot 0's frame, 1: slot 1's). */
  setBlend(w) {
    if (this.material.uniforms.uW.value === w) return;
    this.material.uniforms.uW.value = w;
    this.instance.notifyChange();
  }

  /** Smooth surface: the corners (geometry.js cornerIndex), attached once. */
  async setCorners(ci) {
    const g = this.object3d.geometry;
    // (on the shared geometry: set by whichever surface is smoothed first; the array is the corner index's own)
    if (ci && !g.getAttribute('corner')) g.setAttribute('corner', new THREE.BufferAttribute(ci.vertexCorner, 1));
    if (ci) this.material.uniforms.uNCorners.value = ci.nCorners;
  }

  /** A packed texture {data, width, height} into slot 0 or 1 of a SLOT_TEX kind. */
  _setSlotTexture(kind, slot, p, widthUniform) {
    const u = this.material.uniforms[SLOT_TEX[kind][slot]];
    if (u.value.image.width === p.width && u.value.image.height === p.height) {
      u.value.image.data.set(p.data);
      u.value.needsUpdate = true;
    } else {
      u.value.dispose();
      u.value = floatTexture({ data: Float32Array.from(p.data), width: p.width, height: p.height });
      this.material.uniforms[widthUniform].value = p.width;
    }
    this.instance.notifyChange();
  }

  /** Smooth surface: the corner values (geometry.js cornerValues / bedCornerValues, packed). */
  setCornerValues(p, slot = 0) { this._setSlotTexture('corner', slot, p, 'uCornerW'); }

  /** Smooth surface, shading: the slopes at the vertices (geometry.js surfaceGradients). */
  setGradients(p, slot = 0) { this._setSlotTexture('grad', slot, p, 'uGradW'); }

  /** Values for COLOR_MODE.texture (Float32Array, mesh order) into slot 0 or 1. */
  setColorValues(values, slot = 0) {
    const t = this.cvarTex[slot];
    packCellValues(values, this.n, t.image.data);
    t.needsUpdate = true;
    this.instance.notifyChange();
  }

  /**
   * Flow tracing (flowlayer.js): any of {texture (the trail texture; null:
   * none), on, box [x0, y0, 1/width, 1/height], E, N (the plane, flow.js
   * tangentFrame), color [r, g, b]}.
   */
  setFlow({ texture, on, box, E, N, color } = {}) {
    const u = this.material.uniforms;
    if (texture !== undefined) u.uFlow.value = texture || this._flowNone || (this._flowNone = floatTexture({ data: new Float32Array(4), width: 1, height: 1 }));
    if (on !== undefined) u.uFlowOn.value = on ? 1 : 0;
    if (box) u.uFlowBox.value.set(...box);
    if (E) u.uFlowE.value.set(...E);
    if (N) u.uFlowN.value.set(...N);
    if (color) u.uFlowColor.value.set(...color);
    this.instance.notifyChange();
  }

  setStyle(s) {
    const old = this.style;
    this.style = { ...old, ...s };
    for (const [k, u] of Object.entries(STYLE_UNIFORMS)) {
      if (s[k] !== undefined) this.material.uniforms[u].value = this.style[k];
    }
    if (s.colormap && s.colormap !== old.colormap) {
      this.material.uniforms.uCmap.value.dispose();
      this.material.uniforms.uCmap.value = colormapTexture(s.colormap);
    }
    if (this.role === 'bed' && s.alpha !== undefined) {
      const tr = this.style.alpha < 1;
      if (tr !== this.material.transparent) {
        this.material.transparent = tr;
        this.material.depthWrite = !tr;
        this.material.needsUpdate = true;
      }
    }
    this.instance.notifyChange();
  }

  set show(v) { this.object3d.visible = v; this.instance.notifyChange(); }
  get show() { return this.object3d.visible; }

  destroy() {
    this.instance.remove(this.object3d);
    const last = --this.shared.users === 0;              // (the last surface on the shared geometry and texture)
    if (last) this.object3d.geometry.dispose();
    const f = this.material.uniforms.uFlow;
    if (f.value !== this._flowNone) f.value = null;          // (the trail texture is the flow layer's)
    for (const u of Object.values(this.material.uniforms)) {
      if (u.value && u.value.isTexture && (last || u.value !== this.shared.static)) u.value.dispose();
    }
    this.material.dispose();
    this.instance.notifyChange();
  }
}

function checkProgram(renderer, material, role) {
  try {
    const gl = renderer.getContext(), p = renderer.properties.get(material).currentProgram;
    if (!p || gl.getProgramParameter(p.program, gl.LINK_STATUS)) return;
    const msg = `FloodA5 ${role} shader failed: ${gl.getShaderInfoLog(p.vertexShader) || ''} ` +
                `${gl.getShaderInfoLog(p.fragmentShader) || ''} ${gl.getProgramInfoLog(p.program) || ''}`;
    console.error(msg.trim());
    window.__flooda5?.errors.push(msg.trim());
  } catch { /* diagnostics only */ }
}

function floatTexture({ data, width, height }) {
  const t = new THREE.DataTexture(data, width, height, THREE.RGBAFormat, THREE.FloatType);
  t.minFilter = t.magFilter = THREE.NearestFilter;
  t.generateMipmaps = false;
  t.needsUpdate = true;
  return t;
}

function colormapTexture(name) {
  const t = new THREE.DataTexture(colormapTable(name), 256, 1, THREE.RGBAFormat, THREE.UnsignedByteType);
  t.minFilter = t.magFilter = THREE.NearestFilter;
  t.generateMipmaps = false;
  t.needsUpdate = true;
  return t;
}
