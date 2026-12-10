// water.js — the water and bed surfaces as CesiumJS models with a custom shader
// (the model and its uniforms: viewer-common/js/surface.js).
//
// One glTF model per surface, built in the browser; a new frame is a texture
// upload into its slot (two slots: smooth playback, 0.9.2; CesiumJS keeps the
// old texture until the new one is created, so nothing flashes). Water is translucent and depth-tested; the bed is opaque
// unless its opacity is below 1 (CesiumJS fixes a custom shader's
// translucency when it is created: the shader is rebuilt when that changes).
// Needs WebGL 2. The smooth surface (0.8.14) needs each vertex's corner as
// an attribute: the model is rebuilt with it the first time smoothing is on.
// A surface created hidden (the bed, mostly) builds its model only when first
// shown (0.10.2): each model is a whole copy of the mesh on the GPU.

import { buildSurfaceGlb, packCellValues, packStatic, finiteMedian, geodeticToEcef } from '../../viewer-common/js/geometry.js';
import { colormapTable } from '../../viewer-common/js/colormaps.js';
import { defaultStyle, glslHelpers, glslFragmentHelpers, glslSurfaceVertex } from '../../viewer-common/js/surface.js';
import { FLOW_GLSL } from '../../viewer-common/js/flow.js';

// Each model gets its own base path: CesiumJS caches a GLB's buffers under the base path's
// key (`${basePath}-buffer-id-0`), so two models from bytes with the same (default '') path
// would share the first one's buffers.
let modelSeq = 0;

/** Uniform names: u_depth, u_depth1, u_minDepth, … */
const U = k => `u_${k}`;

// (the corner attribute exists only in a model built for the smooth surface)
const vertexShader = corners => `${glslHelpers()}
void vertexMain(VertexInput vsInput, inout czm_modelVertexOutput vsOutput) {${
  glslSurfaceVertex(U, 'vsInput.attributes.cell', corners ? 'vsInput.attributes.fa5corner' : null)}
  vec3 n = fa5Normal(vsInput.attributes.positionMC + u_centre);
  vec3 p = vsInput.attributes.positionMC + n * (level + u_offset - u_h0);
  vsOutput.positionMC = fa5DepthBias(p, (czm_inverseModelView * vec4(0.0, 0.0, 0.0, 1.0)).xyz, u_depthBias,
                                     vec2(u_biasNear, u_biasFar));
  v_depth = d;
  v_fa5Edge = vsInput.attributes.fa5edge;
  v_cval = cval;
  v_fa5Pos = p; v_fa5Up = n; v_fa5Grad = grad;
  v_fa5Flow = ${FLOW_GLSL.waterVertex('vsInput.attributes.positionMC', 'u_flowE', 'u_flowN', 'u_flowBox')};
}
`;

// (CesiumJS compiles the custom vertex and fragment texts separately: both need the helpers)
const FRAGMENT = `${glslHelpers()}${glslFragmentHelpers()}${FLOW_GLSL.waterHelpers()}
void fragmentMain(FragmentInput fsInput, inout czm_modelMaterial material) {
  float line = fa5Border(v_fa5Edge, u_borders);
  if (u_mode < 1.5 && v_depth < u_minDepth) discard;
  vec3 c = texture(u_cmap, fa5MapCoord(v_cval, u_cmin, u_cmax)).rgb;
  if (u_smooth > 0.5) c = clamp(c * fa5Shading(u_shade, v_fa5Grad, v_fa5Pos, normalize(v_fa5Up), u_shadeExag), 0.0, 1.0);
  float flow = fa5FlowAt(u_flow, v_fa5Flow, u_flowOn);     // flow tracing: the streaks over the colours
  material.diffuse = mix(mix(c, vec3(1.0), line), u_flowColor, flow);
  material.alpha = max(max(u_alpha, line), flow);
}
`;

/** Style keys and their uniforms (surface.js defaultStyle). */
const STYLE_UNIFORMS = [
  ['u_offset', 'offset'], ['u_mode', 'mode'], ['u_cmode', 'cmode'], ['u_cmin', 'cmin'], ['u_cmax', 'cmax'],
  ['u_alpha', 'alpha'], ['u_minDepth', 'minDepth'], ['u_exag', 'exag'], ['u_borders', 'borders'],
  ['u_depthBias', 'depthBias'], ['u_biasNear', 'biasNear'], ['u_biasFar', 'biasFar'], ['u_smooth', 'smooth'], ['u_blend', 'blend'], ['u_shadeExag', 'shadeExag'],
  ['u_shade', 'shade'],
];

/** The textures of slots 0 and 1 (smooth playback) and their width uniforms. */
const SLOT_TEX = { depth: ['u_depth', 'u_depth1'], cvar: ['u_cvar', 'u_cvar1'],
                   corner: ['u_corner', 'u_corner1', 'u_cornerW'], grad: ['u_grad', 'u_grad1', 'u_gradW'] };

export class SurfaceLayer {
  /** @param {object} opts {role: 'water'|'bed', h0, show (default true: false builds the model when first shown)} */
  static async create(viewer, mesh, opts = {}) {
    const layer = new SurfaceLayer(viewer, mesh, opts);
    await layer._load();
    return layer;
  }

  constructor(viewer, mesh, { role = 'water', h0, show = true } = {}) {
    this.viewer = viewer;
    this.mesh = mesh;
    this.role = role;
    this.h0 = Number.isFinite(h0) ? h0 : (finiteMedian(mesh.base) || 0);
    this.n = mesh.nCells;
    this.style = defaultStyle(role);
    this._depthBuf = [null, null];     // per slot
    this._cvarBuf = [null, null];
    this.corners = null;          // smooth surface: geometry.js cornerIndex, once asked for
    this._show = show !== false;
    this._loading = null;         // a model being built
    this._destroyed = false;
  }

  async _load() {
    const C = window.Cesium;
    this.centre = geodeticToEcef(this.mesh.originLon, this.mesh.originLat, this.h0);    // (buildSurface's centre)
    const st = packStatic(this.mesh.elevation, this.mesh.base, this.n);
    const zero = packCellValues(new Float32Array(0), this.n);
    const U = C.UniformType, s = this.style;
    const one = () => floatTexture({ data: new Float32Array(4), width: 1, height: 1 });
    // current uniform values (type, value): kept to rebuild the shader
    this._uni = {
      u_depth: [U.SAMPLER_2D, floatTexture(zero)],
      u_depth1: [U.SAMPLER_2D, floatTexture(zero)],
      u_cvar: [U.SAMPLER_2D, floatTexture(zero)],
      u_cvar1: [U.SAMPLER_2D, floatTexture(zero)],
      u_w: [U.FLOAT, 0],
      u_static: [U.SAMPLER_2D, floatTexture(st)],
      u_cmap: [U.SAMPLER_2D, colormapTexture(s.colormap)],
      u_texW: [U.FLOAT, zero.width],
      u_staticW: [U.FLOAT, st.width],
      u_centre: [U.VEC3, new C.Cartesian3(...this.centre)],
      u_h0: [U.FLOAT, this.h0],
      u_corner: [U.SAMPLER_2D, one()],
      u_corner1: [U.SAMPLER_2D, one()],
      u_cornerW: [U.FLOAT, 1],
      u_grad: [U.SAMPLER_2D, one()],
      u_grad1: [U.SAMPLER_2D, one()],
      u_gradW: [U.FLOAT, 1],
      u_nCorners: [U.FLOAT, 0],
      // flow tracing (flowlayer.js): the trail texture (through the uniform map: a render target) and its plane
      u_flow: [U.SAMPLER_2D, one()],
      u_flowOn: [U.FLOAT, 0],
      u_flowColor: [U.VEC3, new C.Cartesian3(1, 1, 1)],
      u_flowE: [U.VEC3, new C.Cartesian3(1, 0, 0)],
      u_flowN: [U.VEC3, new C.Cartesian3(0, 1, 0)],
      u_flowBox: [U.VEC4, new C.Cartesian4(0, 0, 1, 1)],
    };
    this._flowTex = null;          // () → the trail texture (a Cesium Texture), or null
    for (const [name, key] of STYLE_UNIFORMS) this._uni[name] = [U.FLOAT, s[key]];
    this.translucent = this._wantsTranslucent();
    if (this._show) await this._ensureModel();
  }

  /** Build the model if there is none (once; concurrent calls share the build). */
  _ensureModel() {
    if (this.model || this._destroyed) return Promise.resolve(this.model);
    this._loading ??= this._buildModel().then(m => {
      this._loading = null;
      if (this._destroyed) { this.viewer.scene.primitives.remove(m); return null; }
      return (this.model = m);
    }, e => { this._loading = null; throw e; });
    return this._loading;
  }

  /** A model of the mesh (with the corner attribute once the smooth surface was asked for), shown.
   *  The surface is built straight into the GLB (geometry.js buildSurfaceGlb, 0.10.2) and handed
   *  to CesiumJS as bytes: no separate vertex arrays, no blob. */
  async _buildModel() {
    const C = window.Cesium;
    let surface = buildSurfaceGlb(this.mesh, this.h0, this.corners?.vertexCorner);
    const centre = surface.centre, gltf = surface.glb;
    surface = null;
    this.shader = this._makeShader();
    const model = await C.Model.fromGltfAsync({
      gltf,
      basePath: `flooda5-surface-${++modelSeq}/`,
      releaseGltfJson: true,            // (unique models: CesiumJS need not keep the glTF once loaded)
      modelMatrix: C.Matrix4.fromTranslation(new C.Cartesian3(...centre)),
      upAxis: C.Axis.Z,
      forwardAxis: C.Axis.X,
      customShader: this.shader,
      // (unlit: no image-based lighting; CesiumJS's dynamic environment map would
      // be computed per model for nothing, and its clean-up could fail when models
      // are replaced: "e._va is undefined" in DynamicEnvironmentMapManager, Firefox)
      environmentMapOptions: { enabled: false },
      shadows: C.ShadowMode.DISABLED,
      backFaceCulling: false,
      allowPicking: false,
    });
    model.show = this._show;
    this.viewer.scene.primitives.add(model);
    await new Promise((resolve, reject) => {
      const t0 = performance.now();
      const check = () => {
        if (model.ready) return resolve();
        if (performance.now() - t0 > 120000) return reject(new Error('surface model did not load'));
        requestAnimationFrame(check);
      };
      check();
    });
    return model;
  }

  /** Smooth surface: the corners (geometry.js cornerIndex); the model is rebuilt with them once. */
  async setCorners(ci) {
    if (!ci || this.corners) return;
    this.corners = ci;
    this._set('u_nCorners', ci.nCorners);
    if (this._loading) await this._loading.catch(() => null);     // (a model being built without them)
    if (!this.model || this._destroyed) return;     // none yet (hidden): built with the corners when shown
    const old = this.model;
    const m = await this._buildModel();
    if (this._destroyed) { this.viewer.scene.primitives.remove(m); return; }
    this.model = m;
    if (old) this.viewer.scene.primitives.remove(old);
  }

  /** A packed texture {data, width, height} into slot 0 or 1 of a SLOT_TEX kind. */
  _setSlotTexture(kind, slot, p) {
    const [t0, t1, wName] = SLOT_TEX[kind];
    this._set(slot ? t1 : t0, floatTexture(p));
    if (wName && this._uni[wName][1] !== p.width) this._set(wName, p.width);
  }

  /** Smooth surface: the corner values (geometry.js cornerValues / bedCornerValues, packed). */
  setCornerValues(p, slot = 0) { this._setSlotTexture('corner', slot, p); }

  /** Smooth surface, shading: the slopes at the vertices (geometry.js surfaceGradients). */
  setGradients(p, slot = 0) { this._setSlotTexture('grad', slot, p); }

  /** Smooth playback: the weight of slot 1 (0: slot 0's frame, 1: slot 1's). */
  setBlend(w) { if (this._uni.u_w[1] !== w) this._set('u_w', w); }

  _wantsTranslucent() { return this.role !== 'bed' || this.style.alpha < 1; }

  _makeShader() {
    const C = window.Cesium, uniforms = {};
    for (const [name, [type, value]] of Object.entries(this._uni)) uniforms[name] = { type, value };
    const shader = new C.CustomShader({
      uniforms,
      varyings: { v_depth: C.VaryingType.FLOAT, v_cval: C.VaryingType.FLOAT, v_fa5Edge: C.VaryingType.FLOAT,
                  v_fa5Pos: C.VaryingType.VEC3, v_fa5Up: C.VaryingType.VEC3, v_fa5Grad: C.VaryingType.VEC2,
                  v_fa5Flow: C.VaryingType.VEC2 },
      lightingModel: C.LightingModel.UNLIT,
      translucencyMode: this.translucent ? C.CustomShaderTranslucencyMode.TRANSLUCENT
                                         : C.CustomShaderTranslucencyMode.OPAQUE,
      vertexShaderText: vertexShader(!!this.corners),
      fragmentShaderText: FRAGMENT,
    });
    // the trail texture is a render target, not a TextureUniform: read it through the uniform map
    // (the model copies the map's functions when it builds its draw commands)
    const dflt = shader.uniformMap.u_flow;
    shader.uniformMap.u_flow = () => (this._flowTex && this._flowTex()) || dflt();
    return shader;
  }

  /**
   * Flow tracing (flowlayer.js): any of {texture (() → the trail texture, or
   * null), on, box [x0, y0, 1/width, 1/height], E, N (the plane, flow.js
   * tangentFrame), color [r, g, b]}.
   */
  setFlow({ texture, on, box, E, N, color } = {}) {
    const C = window.Cesium;
    if (texture !== undefined) this._flowTex = texture;
    if (on !== undefined) this._set('u_flowOn', on ? 1 : 0);
    if (box) this._set('u_flowBox', new C.Cartesian4(...box));
    if (E) this._set('u_flowE', new C.Cartesian3(...E));
    if (N) this._set('u_flowN', new C.Cartesian3(...N));
    if (color) this._set('u_flowColor', new C.Cartesian3(...color));
  }

  _set(name, value) {
    this._uni[name][1] = value;
    this.shader?.setUniform(name, value);      // (no shader before the first model: _makeShader takes _uni)
  }

  /** Frame depths (Float32Array, mesh order) into texture slot 0 or 1. */
  setDepth(depth, slot = 0) {
    const p = packCellValues(depth, this.n, this._depthBuf[slot]);
    this._depthBuf[slot] = p.data;
    this._setSlotTexture('depth', slot, p);
  }

  /** Values for COLOR_MODE.texture (Float32Array, mesh order) into slot 0 or 1. */
  setColorValues(values, slot = 0) {
    const p = packCellValues(values, this.n, this._cvarBuf[slot]);
    this._cvarBuf[slot] = p.data;
    this._setSlotTexture('cvar', slot, p);
  }

  /** Update any of: mode, cmode, cmin, cmax, alpha, minDepth, exag, offset, borders, colormap. */
  setStyle(s) {
    const old = this.style;
    this.style = { ...old, ...s };
    for (const [name, key] of STYLE_UNIFORMS) {
      if (s[key] !== undefined && s[key] !== old[key]) this._set(name, this.style[key]);
    }
    if (s.colormap && s.colormap !== old.colormap) this._set('u_cmap', colormapTexture(s.colormap));
    const tr = this._wantsTranslucent();
    if (tr !== this.translucent) {
      this.translucent = tr;
      if (this.model) {                   // (no model yet: its shader is made with it)
        this.shader = this._makeShader();
        this.model.customShader = this.shader;
      }
    }
  }

  set show(v) {
    this._show = v;
    if (this.model) this.model.show = v;
    else if (v && this._uni) this._ensureModel().catch(e => console.error(`FloodA5 ${this.role} surface: ${e.message || e}`));
  }
  get show() { return this._show; }

  destroy() {
    this._destroyed = true;
    if (this.model) {
      this.viewer.scene.primitives.remove(this.model);   // destroys it
      this.model = null;
    }
  }
}

function floatTexture({ data, width, height }) {
  const C = window.Cesium;
  return new C.TextureUniform({
    typedArray: data, width, height,
    pixelFormat: C.PixelFormat.RGBA,
    pixelDatatype: C.PixelDatatype.FLOAT,
    minificationFilter: C.TextureMinificationFilter.NEAREST,
    magnificationFilter: C.TextureMagnificationFilter.NEAREST,
  });
}

const cmapCache = new Map();
function colormapTexture(name) {
  const C = window.Cesium;
  if (!cmapCache.has(name)) cmapCache.set(name, colormapTable(name));
  return new C.TextureUniform({
    typedArray: cmapCache.get(name), width: 256, height: 1,
    pixelFormat: C.PixelFormat.RGBA,
    pixelDatatype: C.PixelDatatype.UNSIGNED_BYTE,
    minificationFilter: C.TextureMinificationFilter.NEAREST,
    magnificationFilter: C.TextureMagnificationFilter.NEAREST,
  });
}
