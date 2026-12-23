'use strict';
/* fusion.js — place a partner structure beside the host.

   Both proteins are treated as rigid bodies. The partner is turned so that its
   attachment point faces the host's, then slid in along that axis until the
   two would overlap. The distance left between the two attachment points is
   the closest those two residues can get given the shapes of the molecules,
   which is the number a linker has to cover. It is a placement, not a
   predicted complex: nothing here says the fusion folds this way. */

const V = {
  sub: (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]],
  add: (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]],
  mul: (a, s) => [a[0] * s, a[1] * s, a[2] * s],
  dot: (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2],
  cross: (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]],
  norm: (a) => Math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]),
  unit: function (a) { const n = this.norm(a) || 1; return [a[0] / n, a[1] / n, a[2] / n]; }
};

function centroidOf(xyzs) {
  const c = [0, 0, 0];
  for (const p of xyzs) { c[0] += p[0]; c[1] += p[1]; c[2] += p[2]; }
  const n = xyzs.length || 1;
  return [c[0] / n, c[1] / n, c[2] / n];
}

// Rodrigues rotation of v about a unit axis k by angle a (radians).
function rotateAbout(v, k, a) {
  const c = Math.cos(a), s = Math.sin(a);
  const kv = V.cross(k, v), kd = V.dot(k, v);
  return [v[0] * c + kv[0] * s + k[0] * kd * (1 - c),
          v[1] * c + kv[1] * s + k[1] * kd * (1 - c),
          v[2] * c + kv[2] * s + k[2] * kd * (1 - c)];
}

// A rotation that carries unit vector a onto unit vector b.
function alignRotation(a, b) {
  const d = Math.max(-1, Math.min(1, V.dot(a, b)));
  if (d > 0.999999) return { k: [0, 0, 1], a: 0 };
  if (d < -0.999999) {
    // antiparallel: any perpendicular axis will do
    let p = Math.abs(a[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
    return { k: V.unit(V.cross(a, p)), a: Math.PI };
  }
  return { k: V.unit(V.cross(a, b)), a: Math.acos(d) };
}

// Direction that points away from the body at this residue.
function outwardAt(res, allXyz) {
  const c = centroidOf(allXyz);
  const p = res.atoms.CA || res.list[0].xyz;
  const v = V.sub(p, c);
  return V.norm(v) < 1e-6 ? [0, 0, 1] : V.unit(v);
}

/* Where a linker actually leaves the chain.

   A fusion construct does not hang the partner off a side chain: it cuts the
   backbone between two residues and splices the linker into that peptide
   bond. So the point is the middle of C(i)–N(i+1), not CA(i), and at a
   terminus it is the free C or N itself. `a` is residue i and `b` is i+1;
   either may be null when the junction is a chain end. */
function junctionAnchor(a, b, allXyz) {
  const c = centroidOf(allXyz);
  let p = null;
  if (a && b && a.atoms.C && b.atoms.N) p = V.mul(V.add(a.atoms.C, b.atoms.N), 0.5);
  else if (b && !a) p = b.atoms.N || b.atoms.CA;          // before the first residue
  else if (a && !b) p = a.atoms.C || a.atoms.CA;          // after the last residue
  else p = (a && a.atoms.C) || (b && b.atoms.N) || (a || b).atoms.CA;
  const v = V.sub(p, c);
  return { anchor: p, normal: V.norm(v) < 1e-6 ? [0, 0, 1] : V.unit(v) };
}

/* Place `partner` (a parsed structure) against `host`.
   hostRes / partnerRes are the attachment residues.
   Returns { gap, pose, tried } where pose maps a partner coordinate to world. */
function placePartner(hostAtoms, hostGridCA, hostRes, partner, partnerRes, opts) {
  opts = opts || {};
  const spins = opts.spins || 12;
  const hostXyz = hostAtoms.map((a) => a.xyz);
  const pXyz = partner.atoms.map((a) => a.xyz);
  // When the caller knows the junction the linker is spliced into, leave from
  // there; otherwise fall back to the residue's own CA.
  const hj = opts.hostJunction || { anchor: hostRes.atoms.CA || hostRes.list[0].xyz, normal: outwardAt(hostRes, hostXyz) };
  const pj = opts.partnerJunction || { anchor: partnerRes.atoms.CA || partnerRes.list[0].xyz, normal: outwardAt(partnerRes, pXyz) };
  const nH = hj.normal, nP = pj.normal;
  const anchorH = hj.anchor, anchorP = pj.anchor;

  // turn the partner so its attachment faces the host
  const base = alignRotation(nP, V.mul(nH, -1));
  const partnerCA = partner.atoms.filter((a) => a.name === 'CA').map((a) => a.xyz);
  const far = 0, near = 0;

  let best = null;
  for (let i = 0; i < spins; i++) {
    const theta = (2 * Math.PI * i) / spins;
    // rotate each partner CA into the host frame, about the partner anchor
    const rot = (p) => {
      let v = V.sub(p, anchorP);
      v = rotateAbout(v, base.k, base.a);
      v = rotateAbout(v, nH, theta);
      return v;
    };
    const rotated = partnerCA.map(rot);
    // slide along nH: find the smallest gap with no CA closer than the cutoff
    const CUT = 5.2;
    const ok = (d) => {
      const off = V.add(anchorH, V.mul(nH, d));
      for (const v of rotated) {
        const q = V.add(off, v);
        const hit = hostGridCA.near(q, CUT);
        if (hit.length) return false;
      }
      return true;
    };
    let lo = 0, hi = 12;
    while (!ok(hi) && hi < 600) hi *= 1.6;
    if (hi >= 600) continue;
    for (let k = 0; k < 18; k++) {
      const mid = (lo + hi) / 2;
      if (ok(mid)) hi = mid; else lo = mid;
    }
    if (!best || hi < best.gap) best = { gap: hi, theta: theta, rot: rot };
  }
  if (!best) return null;
  const off = V.add(anchorH, V.mul(nH, best.gap));
  return {
    gap: best.gap,
    normal: nH,
    anchorHost: anchorH,
    anchorPartner: off,
    map: (p) => V.add(off, best.rot(p))
  };
}

// A smooth path from one anchor to the other whose length matches the linker.
/* Draw the linker as the kind of chain it actually is.

   Both kinds are drawn along the same axis: a curve from one junction to the
   other that bulges outward until its length matches the linker's contour
   length. That curve carries the fact that a 40 A chain cannot cross a 7 A gap
   in a straight line; it has to go around.

   On that axis a rigid linker is wound as the alpha helix it forms, about 1.5 A
   of rise per residue and 3.6 residues per turn, which reads as a coiled rod.
   A flexible one gets a few broad, loose waves instead, which reads as a
   floppy loop.

   This is a cartoon, not a conformation. The axis is matched to the contour
   length, but the coil and the waves drawn on it add length of their own, so
   the line on screen is longer than the chain. What it is faithful to is the
   part that matters when choosing a linker: how far the chain has to reach
   around, and whether it is a rod or a loop. Nothing here knows the real
   conformation, and the numbers beside the picture are the honest ones. */
function linkerPath(a, b, bulgeDir, targetLen, steps, kind) {
  steps = steps || 64;
  kind = kind || 'flex';
  const chordV = V.sub(b, a), chord = V.norm(chordV);
  const u = chord < 1e-6 ? [0, 0, 1] : V.mul(chordV, 1 / chord);
  let p1 = V.sub(bulgeDir || [0, 0, 1], V.mul(u, V.dot(bulgeDir || [0, 0, 1], u)));
  if (V.norm(p1) < 1e-6) p1 = V.cross(u, Math.abs(u[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0]);
  p1 = V.unit(p1);
  const p2 = V.unit(V.cross(u, p1));
  const mid = V.mul(V.add(a, b), 0.5);

  // the axis: a quadratic curve bulged until it is as long as the chain
  const axisAt = (h, t) => {
    const ctrl = V.add(mid, V.mul(p1, h));
    const w = 1 - t;
    return [w * w * a[0] + 2 * w * t * ctrl[0] + t * t * b[0],
            w * w * a[1] + 2 * w * t * ctrl[1] + t * t * b[1],
            w * w * a[2] + 2 * w * t * ctrl[2] + t * t * b[2]];
  };
  const axisLen = (h) => {
    let L = 0, prev = a;
    for (let i = 1; i <= steps; i++) { const q = axisAt(h, i / steps); L += V.norm(V.sub(q, prev)); prev = q; }
    return L;
  };
  // a rigid rod keeps its full length; a flexible chain is drawn with part of
  // its slack in the axis and the rest in the waves, or it looks like a spring
  const want = kind === 'rigid' ? targetLen : Math.max(chord, chord + (targetLen - chord) * 0.55);
  let h = 0;
  if (want > chord + 0.5) {
    let lo = 0, hi = Math.max(10, want);
    for (let i = 0; i < 26; i++) { const m = (lo + hi) / 2; if (axisLen(m) < want) lo = m; else hi = m; }
    h = (lo + hi) / 2;
  }

  const pts = [];
  if (kind === 'rigid') {
    const turns = Math.max(1, (targetLen / 1.5) / 3.6);
    const r = 2.2;
    for (let i = 0; i <= steps; i++) {
      const t = i / steps, ang = 2 * Math.PI * turns * t;
      const c = axisAt(h, t);
      // a frame that follows the axis, so the coil winds around it
      const tan = V.unit(V.sub(axisAt(h, Math.min(1, t + 0.01)), axisAt(h, Math.max(0, t - 0.01))));
      let n1 = V.sub(p1, V.mul(tan, V.dot(p1, tan)));
      if (V.norm(n1) < 1e-6) n1 = p2;
      n1 = V.unit(n1);
      const n2 = V.unit(V.cross(tan, n1));
      const p = V.add(V.add(c, V.mul(n1, r * Math.cos(ang))), V.mul(n2, r * Math.sin(ang)));
      pts.push({ x: p[0], y: p[1], z: p[2] });
    }
    return pts;
  }

  // flexible: a few broad waves on top of the bulged axis
  const slack = targetLen / Math.max(chord, 1);
  const waves = Math.max(1.2, Math.min(3.2, 0.6 * slack + 0.8));
  const amp = Math.min(0.28 * targetLen, Math.max(1.5, 0.22 * targetLen));
  for (let i = 0; i <= steps; i++) {
    const t = i / steps;
    const taper = Math.sin(Math.PI * t);
    const c = axisAt(h, t);
    const w2 = amp * 0.7 * taper * Math.sin(2 * Math.PI * waves * t);
    const w3 = amp * 0.45 * taper * Math.cos(2 * Math.PI * waves * t * 0.8);
    const p = V.add(V.add(c, V.mul(p2, w2)), V.mul(p1, w3 * 0.5));
    pts.push({ x: p[0], y: p[1], z: p[2] });
  }
  return pts;
}

// Write the partner out at its placed position, under chain names the host
// does not use, so the viewer can show both at once.
function partnerPDB(partner, pose, usedChains) {
  const alphabet = 'ZYXWVUTSRQPONMLKJIHGFEDCBA';
  const remap = {};
  let n = 0;
  for (const cid of partner.chains.keys()) {
    while (usedChains.has(alphabet[n]) && n < alphabet.length - 1) n++;
    remap[cid] = alphabet[n]; n++;
  }
  const out = [];
  let serial = 1;
  for (const a of partner.atoms) {
    const p = pose.map(a.xyz);
    let nm = a.name; if (nm.length < 4) nm = ' ' + nm.padEnd(3);
    out.push((a.het ? 'HETATM' : 'ATOM  ') + String(serial++).padStart(5) + ' ' + nm.padEnd(4) + ' ' +
      a.resn.padStart(3) + ' ' + (remap[a.chain] || 'Z') + String(a.resi).padStart(4) + '    ' +
      p[0].toFixed(3).padStart(8) + p[1].toFixed(3).padStart(8) + p[2].toFixed(3).padStart(8) +
      '  1.00' + (a.b || 0).toFixed(2).padStart(6) + '          ' + (a.elem || 'C').toUpperCase().padStart(2));
    if (serial > 99999) break;
  }
  out.push('END');
  return { text: out.join('\n'), chains: Object.values(remap) };
}

/* A site-directed rigid search.

   This is not docking. Docking searches six dimensions with an energy
   function and lets side chains move; this holds both molecules rigid and
   searches only the orientations that keep two named patches facing each
   other, then slides them together until they touch. It answers one narrow
   question: if these two surfaces are the ones that meet, what would the
   contact look like. Everything it reports (buried area, salt bridges,
   clashes) is measured on that arrangement, so the measurements are exact
   even though the arrangement is a guess.

   It is worth something only because the sites are given, not found. Told the
   wrong patch, it will dutifully bring the wrong patch together. */
function searchPoses(hostGridCA, hostSite, partner, partnerSite, opts) {
  opts = opts || {};
  const spins = opts.spins || 24, tilts = opts.tilts || 5;
  const tiltMax = opts.tiltMax == null ? 0.44 : opts.tiltMax;   // about 25 degrees
  const nH = hostSite.normal, anchorH = hostSite.anchor;
  const nP = partnerSite.normal, anchorP = partnerSite.anchor;
  const base = alignRotation(nP, V.mul(nH, -1));
  let partnerCA = partner.atoms.filter((a) => a.name === 'CA').map((a) => a.xyz);
  // A blind scan runs this thousands of times, and the slide only needs enough
  // points to find the contact, not every one.
  const stride = Math.max(1, opts.stride || 1);
  if (stride > 1) partnerCA = partnerCA.filter((_, i) => i % stride === 0);
  if (!partnerCA.length) return [];
  const seed = Math.abs(nH[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
  const perp = V.unit(V.cross(seed, nH));
  const CUT = 5.2;
  const out = [];
  for (let ti = 0; ti < tilts; ti++) {
    const phi = tilts === 1 ? 0 : (-tiltMax + (2 * tiltMax * ti) / (tilts - 1));
    for (let i = 0; i < spins; i++) {
      const theta = (2 * Math.PI * i) / spins;
      const rot = (p) => {
        let v = V.sub(p, anchorP);
        v = rotateAbout(v, base.k, base.a);
        v = rotateAbout(v, perp, phi);
        v = rotateAbout(v, nH, theta);
        return v;
      };
      const rotated = partnerCA.map(rot);
      const field = opts.field || null;
      const ok = field
        ? (d) => {
            const ox = anchorH[0] + nH[0] * d, oy = anchorH[1] + nH[1] * d, oz = anchorH[2] + nH[2] * d;
            for (const v of rotated) if (field.blocked(ox + v[0], oy + v[1], oz + v[2])) return false;
            return true;
          }
        : (d) => {
            const off = V.add(anchorH, V.mul(nH, d));
            for (const v of rotated) if (hostGridCA.near(V.add(off, v), CUT).length) return false;
            return true;
          };
      let lo = 0, hi = 12;
      while (!ok(hi) && hi < 600) hi *= 1.6;
      if (hi >= 600) continue;
      for (let k = 0; k < 16; k++) { const mid = (lo + hi) / 2; if (ok(mid)) hi = mid; else lo = mid; }
      const off = V.add(anchorH, V.mul(nH, hi));
      out.push({ gap: hi, theta: theta, phi: phi, map: (p) => V.add(off, rot(p)) });
    }
  }
  return out;
}

// Centroid of a set of residues and the direction pointing away from the body
// there: the patch a search is told to bring to the other molecule.
function siteFrame(residues, allXyz) {
  const pts = [];
  for (const r of residues) for (const a of r.list) pts.push(a.xyz);
  if (!pts.length) return null;
  let c = [0, 0, 0];
  for (const p of pts) c = V.add(c, p);
  c = V.mul(c, 1 / pts.length);
  const body = centroidOf(allXyz);
  const v = V.sub(c, body);
  return { anchor: c, normal: V.norm(v) < 1e-6 ? [0, 0, 1] : V.unit(v) };
}


/* A voxel field over one molecule, built once and read millions of times.

   A blind scan asks the same question over and over: is this point inside the
   other protein, and how much of that protein is near it. Answering it with a
   neighbour search allocates an array per call, and at a few million calls
   that cost dominated everything else — a scan took three minutes. Here the
   answers are painted into a grid once, by splatting each atom into the
   voxels around it, after which every query is two integer multiplications
   and an array read. */
function occupancyField(points, spacing, rBlock, rTouch) {
  spacing = spacing || 1.5;
  let lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (const p of points) for (let k = 0; k < 3; k++) {
    if (p[k] < lo[k]) lo[k] = p[k];
    if (p[k] > hi[k]) hi[k] = p[k];
  }
  const pad = rTouch + spacing * 2;
  for (let k = 0; k < 3; k++) { lo[k] -= pad; hi[k] += pad; }
  const nx = Math.max(1, Math.ceil((hi[0] - lo[0]) / spacing));
  const ny = Math.max(1, Math.ceil((hi[1] - lo[1]) / spacing));
  const nz = Math.max(1, Math.ceil((hi[2] - lo[2]) / spacing));
  const block = new Uint8Array(nx * ny * nz);
  const touch = new Uint8Array(nx * ny * nz);
  const idx = (i, j, k) => (i * ny + j) * nz + k;

  const splat = (arr, r, inc) => {
    const span = Math.ceil(r / spacing), r2 = r * r;
    for (const p of points) {
      const ci = Math.floor((p[0] - lo[0]) / spacing);
      const cj = Math.floor((p[1] - lo[1]) / spacing);
      const ck = Math.floor((p[2] - lo[2]) / spacing);
      for (let i = Math.max(0, ci - span); i <= Math.min(nx - 1, ci + span); i++) {
        const dx = lo[0] + (i + 0.5) * spacing - p[0];
        for (let j = Math.max(0, cj - span); j <= Math.min(ny - 1, cj + span); j++) {
          const dy = lo[1] + (j + 0.5) * spacing - p[1];
          const d2xy = dx * dx + dy * dy;
          if (d2xy > r2) continue;
          for (let k = Math.max(0, ck - span); k <= Math.min(nz - 1, ck + span); k++) {
            const dz = lo[2] + (k + 0.5) * spacing - p[2];
            if (d2xy + dz * dz > r2) continue;
            const n = idx(i, j, k);
            if (inc) { if (arr[n] < 255) arr[n]++; } else arr[n] = 1;
          }
        }
      }
    }
  };
  splat(block, rBlock, false);
  splat(touch, rTouch, true);

  const at = (arr, x, y, z) => {
    const i = ((x - lo[0]) / spacing) | 0;
    if (i < 0 || i >= nx) return 0;
    const j = ((y - lo[1]) / spacing) | 0;
    if (j < 0 || j >= ny) return 0;
    const k = ((z - lo[2]) / spacing) | 0;
    if (k < 0 || k >= nz) return 0;
    return arr[(i * ny + j) * nz + k];
  };
  return {
    blocked: (x, y, z) => at(block, x, y, z) !== 0,
    touch: (x, y, z) => at(touch, x, y, z),
    voxels: nx * ny * nz
  };
}
