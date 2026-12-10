// rib.js — the rescue RIB of boat mode as three.js objects (the geometry:
// viewer-common/js/boat-geometry.js ribModel, built in code; boat v2).
//
// Nodes: root (placed by boat.js: origin on the waterline amidships, +x to
// port, +y up, +z the bow) → the hull's parts, the mask that keeps the water
// out of the hull, and engineYaw (at the engine's pivot on the transom:
// steering about y) → engineTilt (about x: + raises the lower unit) → the
// engine's parts and prop (spins about z).
//
// Physically based materials lit by an environment map of their own (a sky
// with a sun, through PMREM) instead of scene lights: lights would also reach
// other lit materials in the Giro3D scene. The map is turned to the local
// vertical at the boat (setEnvFrame).

import * as THREE from 'three';
import { ribModel } from '../../viewer-common/js/boat-geometry.js';

/** renderOrder: the boat's opaque parts, then its depth mask (before the water: water.js 2), the glass last. */
export const RIB_ORDER = { boat: 0, mask: 1.5, glass: 4 };

const MATERIALS = {
  bottom:     { color: 0x6c747c, roughness: 0.5 },
  hull:       { color: 0xf0f2f3, roughness: 0.3 },
  deck:       { color: 0x3a4045, roughness: 0.95 },
  collar:     { color: 0xff5508, roughness: 0.55 },                 // safety orange
  strake:     { color: 0x151515, roughness: 0.7 },
  console:    { color: 0xeceff1, roughness: 0.35 },
  glass:      { color: 0x22323f, roughness: 0.05, metalness: 0.2, transparent: true, opacity: 0.5,
                side: THREE.DoubleSide, depthWrite: false },
  seat:       { color: 0xe4e8eb, roughness: 0.4 },
  cushion:    { color: 0x1b1d1f, roughness: 0.75 },
  steel:      { color: 0xcdd2d7, roughness: 0.25, metalness: 1 },
  light:      { color: 0x1d4fff, emissive: 0x3070ff, emissiveIntensity: 2.5, roughness: 0.2 },
  engine:     { color: 0x18191b, roughness: 0.35 },
  engineGrey: { color: 0x3b4045, roughness: 0.5 },
  prop:       { color: 0xbcc1c6, roughness: 0.3, metalness: 1, side: THREE.DoubleSide },
};

let envCache = null;      // {renderer, texture}

/**
 * The environment: sky above (pale at the horizon, deeper blue overhead), a
 * dull ground below, a sun 45° up in the south-west (as engine.js setSun),
 * in the local frame x east, y up, z south.
 */
function environment(renderer) {
  if (envCache && envCache.renderer === renderer) return envCache.texture;
  const scene = new THREE.Scene();
  const sun = new THREE.Vector3(-0.5, Math.SQRT1_2, 0.5).normalize();
  scene.add(new THREE.Mesh(new THREE.SphereGeometry(50, 48, 24), new THREE.ShaderMaterial({
    side: THREE.BackSide, depthWrite: false,
    uniforms: { uSun: { value: sun } },
    vertexShader: 'varying vec3 vDir; void main() { vDir = position; gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0); }',
    fragmentShader: `uniform vec3 uSun; varying vec3 vDir;
void main() {
  vec3 d = normalize(vDir);
  vec3 ground = vec3(0.22, 0.24, 0.22), horizon = vec3(0.86, 0.9, 0.95), zenith = vec3(0.35, 0.55, 0.85);
  vec3 c = d.y < 0.0 ? mix(horizon * 0.6, ground, smoothstep(0.0, 0.25, -d.y)) : mix(horizon, zenith, sqrt(d.y));
  c += vec3(1.0, 0.95, 0.85) * (pow(max(dot(d, uSun), 0.0), 600.0) * 60.0 + pow(max(dot(d, uSun), 0.0), 12.0) * 0.6);
  gl_FragColor = vec4(c, 1.0);
}`,
  })));
  const pm = new THREE.PMREMGenerator(renderer);
  const texture = pm.fromScene(scene, 0).texture;
  pm.dispose();
  scene.traverse(o => { o.geometry?.dispose(); o.material?.dispose(); });
  envCache = { renderer, texture };
  return texture;
}

function geometry(m) {
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(m.positions, 3));
  g.setAttribute('normal', new THREE.BufferAttribute(m.normals, 3));
  g.setIndex(new THREE.BufferAttribute(m.indices, 1));
  g.computeBoundingSphere();
  return g;
}

/**
 * The RIB, built once per call (≈ 18k triangles).
 * @returns {{root, engineYaw, engineTilt, prop, materials, model, setEnvFrame(east, north, up)}}
 */
export function buildRib(renderer, { length = 5.5, beam = 2.3 } = {}) {
  const model = ribModel({ length, beam });
  const env = environment(renderer);
  const materials = {};
  for (const [k, o] of Object.entries(MATERIALS)) {
    materials[k] = new THREE.MeshStandardMaterial({ ...o, envMap: env, envMapIntensity: 1 });
    materials[k].name = `flooda5-rib-${k}`;
  }
  const add = (parent, parts) => {
    for (const [k, m] of Object.entries(parts)) {
      const mesh = new THREE.Mesh(geometry(m), materials[k]);
      mesh.name = `flooda5-rib-${k}`;
      mesh.renderOrder = k === 'glass' ? RIB_ORDER.glass : RIB_ORDER.boat;
      parent.add(mesh);
    }
  };
  const root = new THREE.Group();
  root.name = 'flooda5-rib';
  add(root, model.hull);
  // the mask: depth only, after the boat's parts (so they stay visible under it) and before the
  // water (transparent: drawn after every opaque object), which then fails the depth test inside
  const mask = new THREE.Mesh(geometry(model.mask.mesh), new THREE.MeshBasicMaterial({ colorWrite: false, side: THREE.DoubleSide }));
  mask.name = 'flooda5-boat-mask';
  mask.renderOrder = RIB_ORDER.mask;
  root.add(mask);
  const engineYaw = new THREE.Group(), engineTilt = new THREE.Group(), prop = new THREE.Group();
  engineYaw.name = 'flooda5-rib-engine'; prop.name = 'flooda5-rib-prop';
  engineYaw.position.set(...model.engine.pivot);
  root.add(engineYaw); engineYaw.add(engineTilt);
  add(engineTilt, model.engine.parts);
  prop.position.set(...model.prop.at);
  engineTilt.add(prop);
  add(prop, model.prop.parts);
  const m4 = new THREE.Matrix4(), e = new THREE.Euler(), south = new THREE.Vector3();
  return {
    root, engineYaw, engineTilt, prop, mask, materials, model,
    /**
     * The environment map's frame at the boat: ECEF directions → the map's
     * (x east, y up, z south). three samples the map at R(−angles)·d
     * (WebGLMaterials negates envMapRotation's angles, same order), so the
     * angles are those of R, negated.
     */
    setEnvFrame(east, north, up) {
      south.copy(north).negate();
      m4.makeBasis(east, up, south).transpose();
      e.setFromRotationMatrix(m4, 'XYZ');
      for (const mat of Object.values(materials)) mat.envMapRotation.set(-e.x, -e.y, -e.z, 'XYZ');
    },
  };
}
