// boat-geometry.js — boat mode's geometry, engine-independent: plain arrays
// (positions, normals, indices) that an engine turns into its own meshes
// (giro3d/js/boat.js). No three.js, no DOM: node tests check them
// (test/boat-geometry.test.js).
//
// The boat's frame: metres, +x to port, +y up, +z toward the bow (three.js's
// convention for the model in boat.js); y = 0 is the waterline.
//
// A mesh here: {positions: Float32Array (x, y, z), normals: Float32Array,
// indices: Uint32Array (triangles, counter-clockwise seen from outside)}.

/**
 * A hull's outline in plan: straight sides (half-width `halfBeam`) from the
 * transom (z = zAft) to `bowStart` of the way to the bow, then a
 * super-ellipse (exponent `p`; 2: an ellipse) to the stem at z = zBow.
 * @returns closed polygon [[x, z], …], clockwise seen from above
 *   (port side aft to bow, then starboard back), no point repeated.
 */
export function planOutline(halfBeam, zAft, zBow, { bowStart = 0.55, n = 24, p = 2 } = {}) {
  const zs = zAft + (zBow - zAft) * bowStart;
  const side = [];
  side.push([halfBeam, zAft]);
  for (let k = 0; k < n; k++) {
    // angle parameter: dense where the curvature is
    const a = (k / n) * Math.PI / 2;
    const z = zs + (zBow - zs) * Math.sin(a);
    const x = halfBeam * Math.pow(Math.max(0, 1 - Math.pow(Math.sin(a), p)), 1 / p);
    side.push([x, z]);
  }
  const out = side.map(([x, z]) => [x, z]);
  out.push([0, zBow]);
  for (let k = side.length - 1; k >= 0; k--) out.push([-side[k][0], side[k][1]]);
  return out;
}

/** A flat polygon at height y (a fan from its centroid; the outline must be star-shaped about it), normal +y. */
export function fanMesh(outline, y) {
  const n = outline.length;
  let cx = 0, cz = 0;
  for (const [x, z] of outline) { cx += x; cz += z; }
  cx /= n; cz /= n;
  const positions = new Float32Array(3 * (n + 1)), normals = new Float32Array(3 * (n + 1));
  positions.set([cx, y, cz], 0);
  outline.forEach(([x, z], k) => positions.set([x, y, z], 3 * (k + 1)));
  for (let k = 0; k <= n; k++) normals[3 * k + 1] = 1;
  const indices = new Uint32Array(3 * n);
  for (let k = 0; k < n; k++) {
    const a = 1 + k, b = 1 + (k + 1) % n;
    // seen from above (+y) with +x to port and +z forward, the outline turns clockwise: (centre, b, a) faces up
    indices.set([0, b, a], 3 * k);
  }
  return { positions, normals, indices };
}
