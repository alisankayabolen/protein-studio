'use strict';
/* superpose.js — putting a long protein back together.

   AlphaFold DB does not model a protein longer than about 2,700 residues in
   one piece. It predicts overlapping fragments instead, each with its own
   coordinate frame, and leaves them that way: the database makes no claim
   about how the fragments sit relative to each other, and neither does this.

   What is done here is the one thing that can be done honestly. Consecutive
   fragments share a stretch of residues, predicted twice. Superposing the
   second fragment onto the first through that shared stretch puts them into a
   single frame, after which the chain runs continuously from one into the
   next. Inside each fragment the geometry is AlphaFold's. Across a joint it is
   this superposition, and how well it holds is reported as the RMSD over the
   shared residues: a joint that fits within an angstrom or so is one the two
   predictions agree about, and a large one is a warning that the fragments
   disagree and the overall shape should not be trusted.

   The alignment is Horn's quaternion method, which gives the rotation that
   minimises the squared distance between two matched point sets. */

const SUPERPOSE = (function () {

  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];

  function centroid(pts) {
    let c = [0, 0, 0];
    for (const p of pts) c = add(c, p);
    return [c[0] / pts.length, c[1] / pts.length, c[2] / pts.length];
  }

  // Largest-eigenvalue eigenvector of a symmetric 4x4, by cyclic Jacobi.
  function topEigenVector(Ain) {
    const A = Ain.map((r) => r.slice());
    let V = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
    for (let sweep = 0; sweep < 60; sweep++) {
      let off = 0;
      for (let i = 0; i < 4; i++) for (let j = i + 1; j < 4; j++) off += A[i][j] * A[i][j];
      if (off < 1e-14) break;
      for (let p = 0; p < 4; p++) for (let q = p + 1; q < 4; q++) {
        if (Math.abs(A[p][q]) < 1e-15) continue;
        const theta = (A[q][q] - A[p][p]) / (2 * A[p][q]);
        const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
        const c = 1 / Math.sqrt(t * t + 1), s = t * c;
        for (let k = 0; k < 4; k++) {
          const akp = A[k][p], akq = A[k][q];
          A[k][p] = c * akp - s * akq; A[k][q] = s * akp + c * akq;
        }
        for (let k = 0; k < 4; k++) {
          const apk = A[p][k], aqk = A[q][k];
          A[p][k] = c * apk - s * aqk; A[q][k] = s * apk + c * aqk;
        }
        for (let k = 0; k < 4; k++) {
          const vkp = V[k][p], vkq = V[k][q];
          V[k][p] = c * vkp - s * vkq; V[k][q] = s * vkp + c * vkq;
        }
      }
    }
    let best = 0;
    for (let i = 1; i < 4; i++) if (A[i][i] > A[best][best]) best = i;
    return [V[0][best], V[1][best], V[2][best], V[3][best]];
  }

  /* The rotation and shift that bring `mob` onto `ref`, matched point for
     point, plus the RMSD that remains. */
  function fit(mob, ref) {
    const n = Math.min(mob.length, ref.length);
    if (n < 3) return null;
    const cm = centroid(mob.slice(0, n)), cr = centroid(ref.slice(0, n));
    let Sxx = 0, Sxy = 0, Sxz = 0, Syx = 0, Syy = 0, Syz = 0, Szx = 0, Szy = 0, Szz = 0;
    for (let i = 0; i < n; i++) {
      const a = sub(mob[i], cm), b = sub(ref[i], cr);
      Sxx += a[0] * b[0]; Sxy += a[0] * b[1]; Sxz += a[0] * b[2];
      Syx += a[1] * b[0]; Syy += a[1] * b[1]; Syz += a[1] * b[2];
      Szx += a[2] * b[0]; Szy += a[2] * b[1]; Szz += a[2] * b[2];
    }
    const K = [
      [Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx],
      [Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz],
      [Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy],
      [Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz]
    ];
    const q = topEigenVector(K);
    const nq = Math.hypot(q[0], q[1], q[2], q[3]) || 1;
    const [w, x, y, z] = [q[0] / nq, q[1] / nq, q[2] / nq, q[3] / nq];
    const R = [
      [w * w + x * x - y * y - z * z, 2 * (x * y - w * z), 2 * (x * z + w * y)],
      [2 * (x * y + w * z), w * w - x * x + y * y - z * z, 2 * (y * z - w * x)],
      [2 * (x * z - w * y), 2 * (y * z + w * x), w * w - x * x - y * y + z * z]
    ];
    const apply = (p) => {
      const v = sub(p, cm);
      return [R[0][0] * v[0] + R[0][1] * v[1] + R[0][2] * v[2] + cr[0],
              R[1][0] * v[0] + R[1][1] * v[1] + R[1][2] * v[2] + cr[1],
              R[2][0] * v[0] + R[2][1] * v[1] + R[2][2] * v[2] + cr[2]];
    };
    let ss = 0;
    for (let i = 0; i < n; i++) {
      const d = sub(apply(mob[i]), ref[i]);
      ss += d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    }
    return { apply: apply, rmsd: Math.sqrt(ss / n), n: n };
  }

  /* Join AlphaFold fragments into one chain.

     `parts` is [{atoms, start, end}] in order along the sequence, where start
     and end are the UniProt positions the fragment covers. Fragment files are
     numbered from 1, so the numbering is shifted into UniProt positions first;
     a file that already carries UniProt numbering is detected and left alone. */
  function joinFragments(parts) {
    const out = [];
    const joints = [];
    let placed = null;              // residue number -> CA position, in the joined frame

    for (let k = 0; k < parts.length; k++) {
      const part = parts[k];
      const nums = part.atoms.map((a) => a.resi);
      const lo = Math.min.apply(null, nums), hi = Math.max.apply(null, nums);
      const span = (part.end - part.start + 1);
      // local numbering starts near 1 and runs the length of the fragment
      const shift = (lo <= 2 && Math.abs((hi - lo + 1) - span) <= 2) ? (part.start - lo) : 0;

      const atoms = part.atoms.map((a) => ({
        name: a.name, elem: a.elem, resn: a.resn, resi: a.resi + shift,
        chain: 'A', xyz: a.xyz.slice(), b: a.b, het: a.het, alt: a.alt
      }));

      if (!placed) {
        placed = new Map();
        for (const a of atoms) if (a.name === 'CA') placed.set(a.resi, a.xyz);
        for (const a of atoms) out.push(a);
        continue;
      }

      // residues this fragment shares with what is already placed
      const mine = new Map();
      for (const a of atoms) if (a.name === 'CA') mine.set(a.resi, a.xyz);
      const shared = [...mine.keys()].filter((r) => placed.has(r)).sort((x, y) => x - y);
      if (shared.length < 3) {
        joints.push({ at: part.start, shared: shared.length, rmsd: null });
        for (const a of atoms) if (!placed.has(a.resi)) out.push(a);
        for (const [r, p] of mine) if (!placed.has(r)) placed.set(r, p);
        continue;
      }
      const f = fit(shared.map((r) => mine.get(r)), shared.map((r) => placed.get(r)));
      if (!f) { joints.push({ at: part.start, shared: shared.length, rmsd: null }); continue; }
      joints.push({ at: part.start, shared: shared.length, rmsd: f.rmsd });

      // keep the earlier fragment through the shared stretch, then switch over
      const cut = shared[Math.floor(shared.length / 2)];
      for (const a of atoms) {
        if (a.resi <= cut) continue;
        a.xyz = f.apply(a.xyz);
        out.push(a);
        if (a.name === 'CA') placed.set(a.resi, a.xyz);
      }
    }
    out.sort((a, b) => a.resi - b.resi);
    return { atoms: out, joints: joints };
  }

  return { fit: fit, joinFragments: joinFragments };
})();
