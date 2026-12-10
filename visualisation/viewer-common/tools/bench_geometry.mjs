#!/usr/bin/env node
// tools/bench_geometry.mjs — CPU-side cost of the viewer's mesh geometry (the
// browser's part of loading a mesh, without the GPU): time and typed-array
// memory (process.memoryUsage().arrayBuffers) after each step.
//
//   node --expose-gc visualisation/viewer-common/tools/bench_geometry.mjs MESH.bin [options]
//   node --expose-gc visualisation/viewer-common/tools/bench_geometry.mjs --grid NX NY [options]
//
//   MESH.bin        a /api/mesh payload (curl -o MESH.bin http://localhost:PORT/api/mesh, or
//                   test/vis_large_fixture.jl N --bench --payload MESH.bin)
//   --grid NX NY    a synthetic square grid of NX × NY cells (~10 m at 49.6° N), built as
//                   parseMesh returns it
//   --surfaces S    surfaces built and kept (default 2: water and bed, as the viewers did
//                   before 0.10.2; 1: one geometry shared, Giro3D, or CesiumJS with the bed off)
//   --release       drop the surfaces' arrays once built (as after a GPU upload that frees them)
//   --glb           also build the CesiumJS GLB of each surface (kept until the next step)
//   --glb-inplace   build each surface straight into its GLB instead (buildSurfaceGlb, CesiumJS
//                   since 0.10.2; the GLB kept until the next step)
//   --no-smooth     skip the smooth surface (cornerIndex, gradientSlots, per-frame passes)
//   --frames K      per-frame passes timed (default 3)
//   --json          print the results as JSON
//
// Large meshes need memory: --max-old-space-size=16000 and a machine with
// ~7 GB free at 10M cells (the numbers: docs/GLOBE_VIEWERS.md "Measurements").

import { readFileSync } from 'node:fs';
import { performance } from 'node:perf_hooks';
import { parseMesh } from '../js/protocol.js';
import * as G from '../js/geometry.js';      // (namespace: older trees lack buildSurfaceGlb)
const { CellLocator, cellCentres, finiteMedian, finiteQuantile, buildSurface, buildGlb, packStatic,
        packCellValues, cornerIndex, gradientSlots, cornerValues, surfaceGradients } = G;

const args = process.argv.slice(2);
const opt = (name, dflt) => { const i = args.indexOf(name); return i >= 0 ? args[i + 1] : dflt; };
const has = name => args.includes(name);
const nSurf = +opt('--surfaces', '2'), nFrames = +opt('--frames', '3');

/** A synthetic mesh payload: nx × ny squares of ~10 m (the layout of VisualisationServer.encode_mesh). */
export function gridPayload(nx, ny, dx = 10) {
  const n = nx * ny, nv = 4 * n;
  const dlat = dx / 111320, dlon = dx / (111320 * Math.cos(49.6 * Math.PI / 180));
  const buf = new ArrayBuffer(32 + 4 * (n + 1) + 8 * nv + 8 * n), dv = new DataView(buf);
  [70, 65, 53, 77].forEach((c, i) => dv.setUint8(i, c));
  dv.setUint32(4, 1, true); dv.setUint32(8, n, true); dv.setUint32(12, nv, true);
  dv.setFloat64(16, 6.1, true); dv.setFloat64(24, 49.6, true);
  let o = 32;
  const off = new Uint32Array(buf, o, n + 1); o += 4 * (n + 1);
  const lo = new Float32Array(buf, o, nv); o += 4 * nv;
  const la = new Float32Array(buf, o, nv); o += 4 * nv;
  const el = new Float32Array(buf, o, n); o += 4 * n;
  const ba = new Float32Array(buf, o, n);
  const x0 = -nx * dlon / 2, y0 = -ny * dlat / 2;
  for (let i = 0; i < n; i++) {
    const r = Math.floor(i / nx), c = i % nx, v = 4 * i;
    off[i + 1] = v + 4;
    const a = x0 + c * dlon, b = x0 + (c + 1) * dlon, s = y0 + r * dlat, t = y0 + (r + 1) * dlat;
    lo[v] = a; la[v] = s; lo[v + 1] = b; la[v + 1] = s; lo[v + 2] = b; la[v + 2] = t; lo[v + 3] = a; la[v + 3] = t;
    el[i] = ba[i] = 200 + 20 * Math.abs(2 * r / ny - 1) ** 1.5 + 5 * (1 - c / nx);
  }
  return buf;
}

const gc = globalThis.gc || (() => {});
const MB = b => b / 2 ** 20;
const rows = [];
let peak = 0, t0 = performance.now();
function step(name, fn) {
  const t = performance.now();
  const r = fn();
  const ms = performance.now() - t;
  const now = process.memoryUsage().arrayBuffers;
  peak = Math.max(peak, now);
  gc(); gc();          // (twice: a released ArrayBuffer's memory may only be counted free after a second pass)
  const kept = process.memoryUsage().arrayBuffers;
  rows.push({ step: name, ms: Math.round(ms), arrayBuffersMB: Math.round(MB(kept)), beforeGcMB: Math.round(MB(now)) });
  return r;
}

let buffer, source;
if (has('--grid')) {
  const nx = +opt('--grid'), ny = +args[args.indexOf('--grid') + 2];
  source = `grid ${nx} × ${ny}`;
  buffer = step('synthetic payload', () => gridPayload(nx, ny));
} else {
  const file = args.find(a => !a.startsWith('--') && !/^\d+$/.test(a));
  if (!file) { console.error('usage: bench_geometry.mjs MESH.bin | --grid NX NY [--surfaces S] [--release] [--glb | --glb-inplace] [--no-smooth] [--json]'); process.exit(2); }
  source = file;
  buffer = step('read payload', () => { const b = readFileSync(file); return b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength); });
}
t0 = performance.now();
const mesh = step('parseMesh', () => parseMesh(buffer));
const n = mesh.nCells;
step('cellCentres', () => (globalThis.__centres = cellCentres(mesh)));
const loc = step('CellLocator', () => new CellLocator(mesh));
// picks at cell centres (the answer is known): the first may build a lazy locator
const { lon: clon, lat: clat } = globalThis.__centres;
const probes = Array.from({ length: 1000 }, (_, k) => Math.floor((k + 0.5) * n / 1000));
let hits = 0;
step('locator: first find', () => { hits += loc.find(clon[probes[0]], clat[probes[0]]) === probes[0] ? 1 : 0; });
step('locator: 999 finds', () => { for (let k = 1; k < probes.length; k++) hits += loc.find(clon[probes[k]], clat[probes[k]]) === probes[k] ? 1 : 0; });
const h0 = step('finiteMedian(base)', () => finiteMedian(mesh.base));
step('finiteQuantile(elevation) ×2', () => [finiteQuantile(mesh.elevation, 0.01), finiteQuantile(mesh.elevation, 0.99)]);
const surfaces = (globalThis.__surfaces = []);       // (kept alive to the end, as the viewer keeps them)
for (let s = 0; s < nSurf; s++) {
  if (has('--glb-inplace')) {
    if (!G.buildSurfaceGlb) { console.error('--glb-inplace: this tree has no buildSurfaceGlb'); process.exit(2); }
    const sf = step(`buildSurfaceGlb ${s + 1}`, () => G.buildSurfaceGlb(mesh, h0));
    step(`packStatic ${s + 1}`, () => (sf.static = packStatic(mesh.elevation, mesh.base, n)));
    if (!has('--release')) surfaces.push(sf);
    continue;
  }
  const sf = step(`buildSurface ${s + 1}`, () => buildSurface(mesh, h0));
  step(`packStatic ${s + 1}`, () => (sf.static = packStatic(mesh.elevation, mesh.base, n)));
  if (has('--glb')) step(`buildGlb ${s + 1}`, () => (sf.glb = buildGlb(sf)));
  if (has('--release')) { sf.positions = sf.cell = sf.edge = sf.indices = sf.glb = null; }
  else surfaces.push(sf);
}
for (const sf of surfaces) sf.glb = null;
step('(GLBs released)', () => 0);
const loadMs = performance.now() - t0;
const loadedMB = MB(process.memoryUsage().arrayBuffers);
const depth = new Float32Array(n), cv = new Float32Array(n);
for (let i = 0; i < n; i++) { const d = h0 + 4 - mesh.base[i]; depth[i] = d > 0 ? d : 0; cv[i] = depth[i] * 0.5; }
let ci = null, slots = null;
if (!has('--no-smooth')) {
  ci = step('cornerIndex', () => cornerIndex(mesh));
  slots = step('gradientSlots', () => gradientSlots(mesh, ci));
}
const bufs = { d: null, c: null, k: null, g: null };
for (let k = 0; k < nFrames; k++) {
  step(`frame ${k + 1}: packCellValues ×2`, () => { bufs.d = packCellValues(depth, n, bufs.d).data; bufs.c = packCellValues(cv, n, bufs.c).data; });
  if (ci) {
    const p = step(`frame ${k + 1}: cornerValues`, () => cornerValues(ci, depth, mesh.base, mesh.elevation, cv, 0.05, bufs.k));
    bufs.k = p.data;
    step(`frame ${k + 1}: surfaceGradients`, () => { bufs.g = surfaceGradients(mesh, ci, slots, p.data, depth, mesh.base, mesh.elevation, 0.05, bufs.g).data; });
  }
}
const out = { source, cells: n, vertices: mesh.nVertices, payloadMB: +MB(buffer.byteLength).toFixed(1), surfaces: nSurf,
              release: has('--release'), glb: has('--glb-inplace') ? 'inplace' : has('--glb'), locatorHits: `${hits}/${probes.length}`,
              loadMs: Math.round(loadMs), loadedMB: Math.round(loadedMB), peakMB: Math.round(MB(peak)),
              corners: ci ? ci.nCorners : null, steps: rows };
if (has('--json')) console.log(JSON.stringify(out, null, 1));
else {
  console.log(`${source}: ${n.toLocaleString()} cells, ${mesh.nVertices.toLocaleString()} vertices, payload ${out.payloadMB} MB; ` +
              `${nSurf} surface(s)${out.release ? ', released' : ''}${out.glb ? (out.glb === 'inplace' ? ', GLB in place' : ', GLB') : ''}`);
  for (const r of rows) console.log(`${r.step.padEnd(34)} ${String(r.ms).padStart(7)} ms ${String(r.arrayBuffersMB).padStart(7)} MB`);
  console.log(`load (parse … surfaces) ${out.loadMs} ms, typed arrays then ${out.loadedMB} MB; peak ≥ ${out.peakMB} MB; ` +
              `locator ${out.locatorHits} right`);
}
