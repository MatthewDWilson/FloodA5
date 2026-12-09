// flowlayer.js — flow tracing for the Giro3D engine: the trail texture's
// passes in three.js (the particles and the rules: viewer-common/js/flow.js).
//
// Two 8-bit, one-channel render targets over the domain (ping-pong). Each
// draw: the fade pass writes the previous texture, faded, into the other;
// then the segments the particles moved along are drawn into it as quads,
// blended with MAX (a streak over a streak stays as bright as the brighter).
// The water shader (water.js) reads the latest of the two.

import * as THREE from 'three';
import { FLOW_GLSL, FADE_FLOOR } from '../../viewer-common/js/flow.js';

const FADE_VS = `precision highp float;
in vec3 position;
out vec2 vUV;
void main() {
  vUV = position.xy * 0.5 + 0.5;
  gl_Position = vec4(position.xy, 0.0, 1.0);
}`;

const FADE_FS = `precision highp float;
uniform sampler2D uPrev;
uniform float uDecay, uFloor;
uniform vec4 uRemap;
in vec2 vUV;
out vec4 fa5Out;
void main() {${FLOW_GLSL.fadeFragment('uPrev', 'vUV', 'uDecay', 'uFloor', 'uRemap')}
  fa5Out = vec4(fa5o, 0.0, 0.0, 1.0);
}`;

const SEG_VS = `precision highp float;
in vec2 corner;
in vec4 seg;
in float bright;
uniform vec2 uTexSize;
uniform float uHalfWidth;
out float vAcross;
out float vBright;
void main() {${FLOW_GLSL.segmentVertex('uTexSize', 'uHalfWidth')}}`;

const SEG_FS = `precision highp float;
in float vAcross;
in float vBright;
out vec4 fa5Out;
void main() {
  fa5Out = vec4(${FLOW_GLSL.segmentFragment()}, 0.0, 0.0, 1.0);
}`;

export class FlowLayer {
  /**
   * @param engine  the Giro3D engine
   * @param water   the water SurfaceMesh (water.js): it reads the trail texture
   * @param opts    {width, height (texels), maxSegments}
   */
  constructor(engine, water, { width, height, maxSegments }) {
    this.engine = engine; this.water = water;
    this.renderer = engine.instance.renderer;
    this.w = width; this.h = height;
    const rt = () => new THREE.WebGLRenderTarget(width, height, {
      format: THREE.RedFormat, type: THREE.UnsignedByteType, depthBuffer: false, stencilBuffer: false,
      minFilter: THREE.LinearFilter, magFilter: THREE.LinearFilter, generateMipmaps: false,
      wrapS: THREE.ClampToEdgeWrapping, wrapT: THREE.ClampToEdgeWrapping,
    });
    this.rt = [rt(), rt()];
    this.cur = 0;                                     // the texture the water reads
    this.camera = new THREE.Camera();
    // the fade pass: a full-screen triangle pair
    this.fadeMat = new THREE.RawShaderMaterial({
      glslVersion: THREE.GLSL3, vertexShader: FADE_VS, fragmentShader: FADE_FS,
      uniforms: { uPrev: { value: null }, uDecay: { value: 1 }, uFloor: { value: FADE_FLOOR },
                  uRemap: { value: new THREE.Vector4(1, 1, 0, 0) } },
      depthTest: false, depthWrite: false, blending: THREE.NoBlending,
    });
    this.fadeScene = new THREE.Scene();
    const quad = new THREE.Mesh(new THREE.PlaneGeometry(2, 2), this.fadeMat);
    quad.frustumCulled = false;
    this.fadeScene.add(quad);
    // the segments: one instanced quad each (5 floats: u0, v0, u1, v1, brightness)
    this.cap = 0;
    this.segMat = new THREE.RawShaderMaterial({
      glslVersion: THREE.GLSL3, vertexShader: SEG_VS, fragmentShader: SEG_FS,
      uniforms: { uTexSize: { value: new THREE.Vector2(width, height) }, uHalfWidth: { value: 1 } },
      depthTest: false, depthWrite: false, transparent: true, side: THREE.DoubleSide,   // (quads either way round)
      blending: THREE.CustomBlending, blendEquation: THREE.MaxEquation,
      blendSrc: THREE.OneFactor, blendDst: THREE.OneFactor,
    });
    this.segScene = new THREE.Scene();
    this._ensure(maxSegments || 1024);
    this.clear();
    water.setFlow({ texture: this.rt[this.cur].texture });
  }

  /** Room for n segments (the instance buffer). */
  _ensure(n) {
    if (n <= this.cap) return;
    this.cap = Math.max(n, Math.ceil(this.cap * 1.5));
    if (this.segMesh) { this.segScene.remove(this.segMesh); this.segMesh.geometry.dispose(); }
    const g = new THREE.InstancedBufferGeometry();
    g.setAttribute('corner', new THREE.BufferAttribute(new Float32Array([0, -1, 0, 1, 1, -1, 1, 1]), 2));
    g.setIndex([0, 1, 2, 2, 1, 3]);
    this.buf = new THREE.InstancedInterleavedBuffer(new Float32Array(5 * this.cap), 5, 1);
    this.buf.setUsage(THREE.DynamicDrawUsage);
    g.setAttribute('seg', new THREE.InterleavedBufferAttribute(this.buf, 4, 0));
    g.setAttribute('bright', new THREE.InterleavedBufferAttribute(this.buf, 1, 4));
    g.instanceCount = 0;
    this.segMesh = new THREE.Mesh(g, this.segMat);
    this.segMesh.frustumCulled = false;
    this.segScene.add(this.segMesh);
  }

  /** Render `scene` into render target k (no clearing). */
  _pass(scene, k) {
    const r = this.renderer;
    r.setRenderTarget(this.rt[k]);
    r.render(scene, this.camera);
  }

  _withState(fn) {
    const r = this.renderer, target = r.getRenderTarget(), autoClear = r.autoClear;
    r.autoClear = false;
    try { fn(); } finally { r.setRenderTarget(target); r.autoClear = autoClear; }
  }

  /**
   * One step: fade the trails by `decay`, then draw n segments (seg: the
   * Float32Array of FlowParticles.step) `halfWidth` texels wide.
   */
  draw(seg, n, { decay, halfWidth }) {
    this._ensure(n);
    if (n) {
      this.buf.array.set(seg.subarray(0, 5 * n));
      this.buf.clearUpdateRanges?.();
      this.buf.addUpdateRange?.(0, 5 * n);
      this.buf.needsUpdate = true;
    }
    this.segMesh.geometry.instanceCount = n;
    this.segMat.uniforms.uHalfWidth.value = halfWidth;
    const next = 1 - this.cur;
    this.fadeMat.uniforms.uPrev.value = this.rt[this.cur].texture;
    this.fadeMat.uniforms.uDecay.value = decay;
    this._withState(() => {
      this._pass(this.fadeScene, next);
      if (n) this._pass(this.segScene, next);
    });
    this.cur = next;
    this.water.setFlow({ texture: this.rt[this.cur].texture });
    this.engine.instance.notifyChange();
  }

  /** No trails. */
  clear() {
    this.fadeMat.uniforms.uDecay.value = 0;
    this._withState(() => {
      for (const k of [0, 1]) { this.fadeMat.uniforms.uPrev.value = this.rt[1 - k].texture; this._pass(this.fadeScene, k); }
    });
    this.engine.instance.notifyChange();
  }

  /** The trail texture's statistics (tests, the console): {max, mean, lit (fraction > 0.1)}. */
  readStats() {
    const { w, h } = this, buf = new Uint8Array(w * h);
    this.renderer.readRenderTargetPixels(this.rt[this.cur], 0, 0, w, h, buf);
    let max = 0, sum = 0, lit = 0;
    for (let i = 0; i < buf.length; i++) { const v = buf[i]; sum += v; if (v > max) max = v; if (v > 25) lit++; }
    return { max: max / 255, mean: sum / 255 / buf.length, lit: lit / buf.length };
  }

  destroy() {
    this.water.setFlow({ on: false, texture: null });
    for (const t of this.rt) t.dispose();
    this.fadeMat.dispose(); this.segMat.dispose();
    this.segMesh?.geometry.dispose();
    for (const o of this.fadeScene.children) o.geometry?.dispose();
    this.engine.instance.notifyChange();
  }
}
