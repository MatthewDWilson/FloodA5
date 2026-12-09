// flowlayer.js — flow tracing for the CesiumJS engine: the trail texture's
// passes (the particles and the rules: viewer-common/js/flow.js; the same
// passes for Giro3D: giro3d/js/flowlayer.js).
//
// CesiumJS has no public API for drawing into a texture, so this uses its
// renderer classes (Texture, Framebuffer, VertexArray, DrawCommand,
// ShaderProgram, RenderState — exported by the Cesium build, used the same
// way by e.g. the cesium-wind-layer project; no code taken from it). A
// primitive in the scene puts one command in the compute pass of each frame
// rendered (before anything is drawn): it fades the trail texture into the
// other one of a pair, then draws the particles' segments into it (instanced
// quads, blended with MAX). The water shader (water.js) reads the latest
// texture through its uniform map.

import { FLOW_GLSL, FADE_FLOOR } from '../../viewer-common/js/flow.js';

const FADE_VS = `in vec4 position;
in vec2 textureCoordinates;
out vec2 vUV;
void main() {
  vUV = textureCoordinates;
  gl_Position = position;
}`;

const FADE_FS = `uniform sampler2D uPrev;
uniform float uDecay, uFloor;
uniform vec4 uRemap;
in vec2 vUV;
void main() {${FLOW_GLSL.fadeFragment('uPrev', 'vUV', 'uDecay', 'uFloor', 'uRemap')}
  out_FragColor = vec4(fa5o, 0.0, 0.0, 1.0);
}`;

const SEG_VS = `in vec2 corner;
in vec4 seg;
in float bright;
uniform vec2 uTexSize;
uniform float uHalfWidth;
out float vAcross;
out float vBright;
void main() {${FLOW_GLSL.segmentVertex('uTexSize', 'uHalfWidth')}}`;

const SEG_FS = `in float vAcross;
in float vBright;
void main() {
  out_FragColor = vec4(${FLOW_GLSL.segmentFragment()}, 0.0, 0.0, 1.0);
}`;

const GL_MAX = 0x8008;          // (WebGL 2 blend equation MAX)
const COMPUTE_PASS = 1;         // (Cesium.Pass.COMPUTE, if the build does not export Pass)

export class FlowLayer {
  /**
   * @param engine  the CesiumJS engine
   * @param water   the water SurfaceLayer (water.js): it reads the trail texture
   * @param opts    {width, height (texels), maxSegments}
   */
  constructor(engine, water, { width, height, maxSegments }) {
    const C = window.Cesium;
    this.C = C; this.engine = engine; this.water = water;
    this.scene = engine.viewer.scene;
    const context = this.context = this.scene.context;
    this.w = width; this.h = height;
    const sampler = new C.Sampler({
      wrapS: C.TextureWrap.CLAMP_TO_EDGE, wrapT: C.TextureWrap.CLAMP_TO_EDGE,
      minificationFilter: C.TextureMinificationFilter.LINEAR, magnificationFilter: C.TextureMagnificationFilter.LINEAR,
    });
    const tex = () => new C.Texture({ context, width, height, pixelFormat: C.PixelFormat.RED,
                                      pixelDatatype: C.PixelDatatype.UNSIGNED_BYTE, sampler });
    this.tex = [tex(), tex()];
    this.fbo = this.tex.map(t => new C.Framebuffer({ context, colorTextures: [t], destroyAttachments: false }));
    this.cur = 0;
    const viewport = new C.BoundingRectangle(0, 0, width, height);
    // the fade pass
    this.fadeUniforms = { prev: this.tex[0], decay: 1, floor: FADE_FLOOR, remap: new C.Cartesian4(1, 1, 0, 0) };
    const fu = this.fadeUniforms;
    this.fadeCmd = new C.DrawCommand({
      vertexArray: context.getViewportQuadVertexArray(),
      primitiveType: C.PrimitiveType.TRIANGLES,
      shaderProgram: C.ShaderProgram.fromCache({ context, vertexShaderSource: FADE_VS, fragmentShaderSource: FADE_FS,
                                                 attributeLocations: { position: 0, textureCoordinates: 1 } }),
      uniformMap: { uPrev: () => fu.prev, uDecay: () => fu.decay, uFloor: () => fu.floor, uRemap: () => fu.remap },
      renderState: C.RenderState.fromCache({ viewport }),
      owner: this,
    });
    // the segments
    this.segUniforms = { texSize: new C.Cartesian2(width, height), halfWidth: 1 };
    const su = this.segUniforms;
    this.segProgram = C.ShaderProgram.fromCache({ context, vertexShaderSource: SEG_VS, fragmentShaderSource: SEG_FS,
                                                  attributeLocations: { corner: 0, seg: 1, bright: 2 } });
    this.segRenderState = C.RenderState.fromCache({
      viewport,
      blending: { enabled: true, equationRgb: C.BlendEquation?.MAX ?? GL_MAX, equationAlpha: C.BlendEquation?.MAX ?? GL_MAX,
                  functionSourceRgb: C.BlendFunction.ONE, functionDestinationRgb: C.BlendFunction.ONE,
                  functionSourceAlpha: C.BlendFunction.ONE, functionDestinationAlpha: C.BlendFunction.ONE },
    });
    this.segUniformMap = { uTexSize: () => su.texSize, uHalfWidth: () => su.halfWidth };
    this.cornerBuffer = C.Buffer.createVertexBuffer({ context, typedArray: new Float32Array([0, -1, 0, 1, 1, -1, 1, 1]),
                                                      usage: C.BufferUsage.STATIC_DRAW });
    this.indexBuffer = C.Buffer.createIndexBuffer({ context, typedArray: new Uint16Array([0, 1, 2, 2, 1, 3]),
                                                    usage: C.BufferUsage.STATIC_DRAW, indexDatatype: C.IndexDatatype.UNSIGNED_SHORT });
    this.cornerBuffer.vertexArrayDestroyable = false;       // (shared by the vertex arrays made in _ensure)
    this.indexBuffer.vertexArrayDestroyable = false;
    this.cap = 0;
    this._ensure(maxSegments || 1024);
    // the work for the next frame rendered: segments queued by draw() (several draws between two
    // renders are drawn together, the fades multiplied)
    this.queue = new Float32Array(5 * this.cap); this.nQueued = 0; this.decay = 1; this.dirty = false;
    this.clearNext = true;
    this.water.setFlow({ texture: () => this.tex[this.cur] });
    const self = this;
    this.command = { pass: C.Pass?.COMPUTE ?? COMPUTE_PASS, owner: this, execute: ce => self._execute(ce._context ?? context) };
    this.primitive = {
      show: true,
      update: frameState => {
        if (!frameState.passes.render || !(self.dirty || self.clearNext)) return;
        frameState.commandList.push(self.command);
      },
      isDestroyed: () => false,
      destroy: () => {},
    };
    this.scene.primitives.add(this.primitive);
  }

  _ensure(n) {
    if (n <= this.cap) return;
    const C = this.C, context = this.context;
    this.cap = Math.max(n, Math.ceil(this.cap * 1.5));
    this.segVA?.destroy();
    this.segBuffer = C.Buffer.createVertexBuffer({ context, sizeInBytes: 20 * this.cap, usage: C.BufferUsage.DYNAMIC_DRAW });
    const F = C.ComponentDatatype.FLOAT;
    this.segVA = new C.VertexArray({
      context,
      attributes: [
        { index: 0, vertexBuffer: this.cornerBuffer, componentsPerAttribute: 2, componentDatatype: F },
        { index: 1, vertexBuffer: this.segBuffer, componentsPerAttribute: 4, componentDatatype: F,
          offsetInBytes: 0, strideInBytes: 20, instanceDivisor: 1 },
        { index: 2, vertexBuffer: this.segBuffer, componentsPerAttribute: 1, componentDatatype: F,
          offsetInBytes: 16, strideInBytes: 20, instanceDivisor: 1 },
      ],
      indexBuffer: this.indexBuffer,
    });
    this.segCmd = new C.DrawCommand({
      vertexArray: this.segVA, primitiveType: C.PrimitiveType.TRIANGLES, count: 6, instanceCount: 0,
      shaderProgram: this.segProgram, uniformMap: this.segUniformMap, renderState: this.segRenderState, owner: this,
    });
    if (this.queue) {
      const q = new Float32Array(5 * this.cap); q.set(this.queue.subarray(0, 5 * this.nQueued)); this.queue = q;
    }
  }

  /** Queue one step: fade by `decay`, then n segments (FlowParticles.step's array) `halfWidth` texels wide. */
  draw(seg, n, { decay, halfWidth }) {
    this._ensure(this.nQueued + n);
    this.queue.set(seg.subarray(0, 5 * n), 5 * this.nQueued);
    this.nQueued += n;
    this.decay *= decay;
    this.segUniforms.halfWidth = halfWidth;
    this.dirty = true;
  }

  clear() { this.clearNext = true; this.nQueued = 0; this.decay = 1; }

  /** In the compute pass of a rendered frame: the fade and the segments into the other texture. */
  _execute(context) {
    const next = 1 - this.cur, fu = this.fadeUniforms;
    fu.prev = this.tex[this.cur];
    fu.decay = this.clearNext ? 0 : this.decay;
    this.fadeCmd.framebuffer = this.fbo[next];
    this.fadeCmd.execute(context);
    const n = this.clearNext ? 0 : this.nQueued;
    if (n) {
      this.segBuffer.copyFromArrayView(this.queue.subarray(0, 5 * n), 0);
      this.segCmd.instanceCount = n;
      this.segCmd.framebuffer = this.fbo[next];
      this.segCmd.execute(context);
    }
    this.cur = next;
    this.nQueued = 0; this.decay = 1; this.dirty = false; this.clearNext = false;
  }

  destroy() {
    this.scene.primitives.remove(this.primitive);
    this.water.setFlow({ on: false, texture: null });
    for (const f of this.fbo) f.destroy();
    for (const t of this.tex) t.destroy();
    this.segVA?.destroy();
    this.cornerBuffer.isDestroyed() || this.cornerBuffer.destroy();
    this.indexBuffer.isDestroyed() || this.indexBuffer.destroy();
    this.segProgram.destroy?.();
    this.fadeCmd.shaderProgram?.destroy?.();
  }
}
