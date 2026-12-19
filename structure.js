// structure.js — parsing, geometry, side-chain building, burial and contacts.
// Geometry tables and validation: see rotamer-data.js header.

(function (global) {
  'use strict';

  // ---------------------------------------------------------------- vectors
  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
  const mul = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const norm = (a) => Math.sqrt(dot(a, a));
  const unit = (a) => { const n = norm(a) || 1; return [a[0] / n, a[1] / n, a[2] / n]; };
  const dist = (a, b) => norm(sub(a, b));
  const DEG = 180 / Math.PI, RAD = Math.PI / 180;

  function wrap(x) { while (x > 180) x -= 360; while (x <= -180) x += 360; return x; }

  function dihedral(p0, p1, p2, p3) {
    const b0 = sub(p0, p1), b1 = sub(p2, p1), b2 = sub(p3, p2);
    const b1n = unit(b1);
    const v = sub(b0, mul(b1n, dot(b0, b1n)));
    const w = sub(b2, mul(b1n, dot(b2, b1n)));
    return Math.atan2(dot(cross(b1n, v), w), dot(v, w)) * DEG;
  }

  function angleDeg(a, b, c) {
    const v1 = sub(a, b), v2 = sub(c, b);
    let cs = dot(v1, v2) / ((norm(v1) * norm(v2)) || 1);
    cs = Math.max(-1, Math.min(1, cs));
    return Math.acos(cs) * DEG;
  }

  // NeRF: place D so that |D-C| = bond, angle(D,C,B) = theta, dihedral(A,B,C,D) = phi
  function place(A, B, C, bond, theta, phi) {
    const th = theta * RAD, ph = phi * RAD;
    const d2 = [-bond * Math.cos(th), bond * Math.sin(th) * Math.cos(ph), bond * Math.sin(th) * Math.sin(ph)];
    const bc = unit(sub(C, B));
    let n = cross(sub(B, A), bc);
    if (norm(n) < 1e-8) n = cross([1, 0, 0], bc);
    n = unit(n);
    const m2 = cross(n, bc);
    return [
      C[0] + bc[0] * d2[0] + m2[0] * d2[1] + n[0] * d2[2],
      C[1] + bc[1] * d2[0] + m2[1] * d2[1] + n[1] * d2[2],
      C[2] + bc[2] * d2[0] + m2[2] * d2[1] + n[2] * d2[2]
    ];
  }

  // ---------------------------------------------------------------- parsing
  const AA3to1 = {
    ALA: 'A', ARG: 'R', ASN: 'N', ASP: 'D', CYS: 'C', GLN: 'Q', GLU: 'E', GLY: 'G',
    HIS: 'H', ILE: 'I', LEU: 'L', LYS: 'K', MET: 'M', PHE: 'F', PRO: 'P', SER: 'S',
    THR: 'T', TRP: 'W', TYR: 'Y', VAL: 'V',
    // common modified residues, mapped to the parent for sequence display
    MSE: 'M', CSO: 'C', SEP: 'S', TPO: 'T', PTR: 'Y', HYP: 'P', PCA: 'E', MLY: 'K', KCX: 'K'
  };
  const AA1to3 = {};
  for (const k of ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
    'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL']) AA1to3[AA3to1[k]] = k;

  function elementOf(name, rawElem) {
    if (rawElem && rawElem.trim()) {
      const e = rawElem.trim();
      return e.charAt(0).toUpperCase() + e.slice(1).toLowerCase();
    }
    const n = name.replace(/[^A-Za-z]/g, '');
    if (!n) return 'C';
    const two = n.slice(0, 2).toUpperCase();
    if (two === 'SE' || two === 'FE' || two === 'ZN' || two === 'MG' || two === 'MN' ||
      two === 'CA' && name.trim() === 'CA' && false) return two.charAt(0) + two.charAt(1).toLowerCase();
    return n.charAt(0).toUpperCase();
  }

  function parsePDB(text) {
    const atoms = [];
    const lines = text.split('\n');
    for (const line of lines) {
      if (line.startsWith('ENDMDL')) break;
      const isAtom = line.startsWith('ATOM');
      const isHet = line.startsWith('HETATM');
      if (!isAtom && !isHet) continue;
      const alt = line.charAt(16);
      if (alt !== ' ' && alt !== 'A') continue;
      const name = line.substring(12, 16).trim();
      const resn = line.substring(17, 20).trim();
      const chain = line.substring(21, 22).trim() || 'A';
      const resi = parseInt(line.substring(22, 26), 10);
      const icode = line.charAt(26).trim();
      const x = parseFloat(line.substring(30, 38));
      const y = parseFloat(line.substring(38, 46));
      const z = parseFloat(line.substring(46, 54));
      if (!isFinite(x) || !isFinite(y) || !isFinite(z)) continue;
      const elem = elementOf(name, line.substring(76, 78));
      if (elem === 'H' || elem === 'D') continue;   // heavy atoms only, throughout
      const b = parseFloat(line.substring(60, 66));
      atoms.push({
        name, resn, chain, resi, icode, xyz: [x, y, z],
        b: isFinite(b) ? b : 0, het: isHet, elem
      });
    }
    return atoms;
  }

  function parseCIF(text) {
    const atoms = [];
    const lines = text.split('\n');
    let i = 0;
    while (i < lines.length) {
      if (!/^loop_/.test(lines[i].trim())) { i++; continue; }
      let j = i + 1;
      const cols = [];
      while (j < lines.length && lines[j].trim().startsWith('_')) { cols.push(lines[j].trim()); j++; }
      if (!cols.length || !cols[0].startsWith('_atom_site.')) { i = j; continue; }
      const idx = {};
      cols.forEach((c, k) => { idx[c.replace('_atom_site.', '')] = k; });
      const need = ['Cartn_x', 'Cartn_y', 'Cartn_z'];
      if (!need.every((n) => n in idx)) { i = j; continue; }
      const pick = (f, alt) => (f in idx ? f : alt);
      const fName = pick('auth_atom_id', 'label_atom_id');
      const fResn = pick('auth_comp_id', 'label_comp_id');
      const fChain = pick('auth_asym_id', 'label_asym_id');
      const fResi = pick('auth_seq_id', 'label_seq_id');
      while (j < lines.length) {
        const raw = lines[j].trim();
        if (!raw || raw.startsWith('#') || raw.startsWith('loop_') || raw.startsWith('_')) break;
        const tok = raw.match(/'[^']*'|"[^"]*"|\S+/g);
        j++;
        if (!tok || tok.length < cols.length) continue;
        const get = (f) => (f in idx ? tok[idx[f]].replace(/^['"]|['"]$/g, '') : '');
        const alt = get('label_alt_id');
        if (alt && alt !== '.' && alt !== '?' && alt !== 'A') continue;
        if ((get('pdbx_PDB_model_num') || '1') !== '1') continue;
        const x = parseFloat(tok[idx.Cartn_x]), y = parseFloat(tok[idx.Cartn_y]), z = parseFloat(tok[idx.Cartn_z]);
        if (!isFinite(x)) continue;
        const bf = parseFloat(get('B_iso_or_equiv'));
        const elem = elementOf(get(fName), get('type_symbol'));
        if (elem === 'H' || elem === 'D') continue;
        atoms.push({
          name: get(fName), resn: get(fResn), chain: get(fChain) || 'A',
          resi: parseInt(get(fResi), 10), icode: '',
          xyz: [x, y, z], b: isFinite(bf) ? bf : 0,
          het: get('group_PDB') === 'HETATM', elem
        });
      }
      i = j;
    }
    return atoms;
  }

  function parseStructure(text) {
    const atoms = /^data_|_atom_site\./m.test(text) && !/^ATOM\s{2}\d/m.test(text)
      ? parseCIF(text) : parsePDB(text);
    return atoms.length ? atoms : parseCIF(text);
  }

  // ------------------------------------------------------- residue indexing
  function key(a) { return a.chain + '|' + a.resi + (a.icode || ''); }

  function buildResidues(atoms) {
    const map = new Map();
    const order = [];
    for (const a of atoms) {
      const k = key(a);
      if (!map.has(k)) {
        const r = { key: k, chain: a.chain, resi: a.resi, icode: a.icode, resn: a.resn, het: a.het, atoms: {}, list: [] };
        map.set(k, r); order.push(r);
      }
      const r = map.get(k);
      r.atoms[a.name] = a.xyz;
      r.list.push(a);
      a.res = r;
    }
    for (const r of order) {
      r.isAA = !!AA3to1[r.resn] && !!r.atoms.CA && !!r.atoms.N && !!r.atoms.C;
      r.one = AA3to1[r.resn] || 'X';
      // pLDDT lives in the B-factor column of AlphaFold models
      let s = 0, n = 0;
      for (const a of r.list) { s += a.b; n++; }
      r.bmean = n ? s / n : 0;
    }
    return { map, order };
  }

  function chainsOf(residues) {
    const ch = new Map();
    for (const r of residues.order) {
      if (!ch.has(r.chain)) ch.set(r.chain, []);
      ch.get(r.chain).push(r);
    }
    return ch;
  }

  // ------------------------------------------------------------ spatial grid
  const VDW = { C: 1.70, N: 1.55, O: 1.52, S: 1.80, P: 1.80, SE: 1.90, F: 1.47, CL: 1.75, BR: 1.85, I: 1.98, H: 1.10 };
  function vdw(elem) { return VDW[(elem || 'C').toUpperCase()] || 1.70; }

  function Grid(atoms, cell) {
    this.cell = cell || 5.0;
    this.bins = new Map();
    this.atoms = atoms;
    for (let i = 0; i < atoms.length; i++) {
      const k = this._k(atoms[i].xyz);
      let b = this.bins.get(k);
      if (!b) { b = []; this.bins.set(k, b); }
      b.push(i);
    }
  }
  Grid.prototype._k = function (p) {
    return Math.floor(p[0] / this.cell) + ',' + Math.floor(p[1] / this.cell) + ',' + Math.floor(p[2] / this.cell);
  };
  Grid.prototype.near = function (p, radius) {
    const c = this.cell, span = Math.ceil(radius / c);
    const ix = Math.floor(p[0] / c), iy = Math.floor(p[1] / c), iz = Math.floor(p[2] / c);
    const out = [];
    const r2 = radius * radius;
    for (let dx = -span; dx <= span; dx++)
      for (let dy = -span; dy <= span; dy++)
        for (let dz = -span; dz <= span; dz++) {
          const b = this.bins.get((ix + dx) + ',' + (iy + dy) + ',' + (iz + dz));
          if (!b) continue;
          for (const i of b) {
            const q = this.atoms[i].xyz;
            const d0 = q[0] - p[0], d1 = q[1] - p[1], d2 = q[2] - p[2];
            if (d0 * d0 + d1 * d1 + d2 * d2 <= r2) out.push(i);
          }
        }
    return out;
  };

  // --------------------------------------------------- side-chain building
  const D = () => global.ROTAMER_DATA;

  function sidechainAtomNames(resn) {
    const b = D().build[resn];
    return b ? b.map((e) => e[0]) : [];
  }

  function measureChis(res) {
    const defs = D().chiAtoms[res.resn];
    const out = {};
    if (!defs) return out;
    defs.forEach((quad, i) => {
      if (quad.every((q) => res.atoms[q])) out[i + 1] = dihedral.apply(null, quad.map((q) => res.atoms[q]));
    });
    return out;
  }

  // bb: {N, CA, C}; chis: {1: deg, ...}
  function buildSidechain(resn, bb, chis) {
    const tree = D().build[resn];
    if (!tree) return {};
    const geo = D().geo[resn];
    const pos = { N: bb.N, CA: bb.CA, C: bb.C };
    const out = {};
    for (const [atom, p, b, a, g] of tree) {
      const G = geo[atom];
      const tor = g ? wrap(G.tor + (chis[g] !== undefined ? chis[g] : 180)) : G.tor;
      const xyz = place(pos[a], pos[b], pos[p], G.b, G.ang, tor);
      pos[atom] = xyz; out[atom] = xyz;
    }
    return out;
  }

  // Clash energy of a candidate side chain against its environment.
  // tol: polar-polar pairs are allowed to approach closer (hydrogen bonding).
  function clashEnergy(built, grid, excludeKeys, opts) {
    opts = opts || {};
    const skipBackboneOwn = opts.skipBackboneOwn !== false;
    let E = 0; const contacts = [];
    for (const nm in built) {
      const p = built[nm];
      const e1 = nm.charAt(0) === 'S' ? 'S' : nm.charAt(0);
      const r1 = vdw(e1), pol1 = e1 === 'N' || e1 === 'O';
      const isNearBB = nm === 'CB' || nm === 'CG' || nm === 'CG1' || nm === 'CG2' || nm === 'OG' || nm === 'OG1' || nm === 'SG';
      for (const i of grid.near(p, 4.6)) {
        const a = grid.atoms[i];
        if (excludeKeys.has(key(a))) {
          if (!(skipBackboneOwn && isNearBB)) {
            // own residue: only count backbone clashes for atoms further out than CG
            if (!(a.name === 'N' || a.name === 'CA' || a.name === 'C' || a.name === 'O')) continue;
          } else continue;
        }
        const d = dist(p, a.xyz);
        const pol2 = a.elem === 'N' || a.elem === 'O';
        const tol = (pol1 && pol2) ? 1.0 : 0.4;
        const lim = r1 + vdw(a.elem) - tol;
        if (d < lim) E += (lim - d) * (lim - d);
        if (d < 4.5) contacts.push({ atom: a, d: d, from: nm });
      }
    }
    return { E, contacts };
  }

  function chiCombos(resn) {
    const space = D().chiSpace[resn];
    if (!space || !space.length) return [{}];
    let out = [{}];
    space.forEach((vals, i) => {
      const next = [];
      for (const base of out) for (const v of vals) { const c = Object.assign({}, base); c[i + 1] = v; next.push(c); }
      out = next;
    });
    return out;
  }

  // Returns rotamers sorted best-first.
  function rotamers(resn, bb, grid, excludeKeys, wPrior) {
    wPrior = wPrior === undefined ? 0.6 : wPrior;
    const prior = (D().chi1Prior[resn]) || {};
    const combos = chiCombos(resn);
    const scored = [];
    for (const chis of combos) {
      const built = buildSidechain(resn, bb, chis);
      if (!Object.keys(built).length) { scored.push({ chis, built, E: 0, clash: 0 }); continue; }
      const { E } = clashEnergy(built, grid, excludeKeys);
      const p = prior[String(Math.round(chis[1]))] || (1 / 3);
      scored.push({ chis, built, clash: E, E: E - wPrior * Math.log(p) });
    }
    scored.sort((a, b) => a.E - b.E);
    // keep a readable number of distinct options
    return scored.slice(0, 24);
  }

  // ------------------------------------------------------------------ SASA
  // Shrake–Rupley, 92-point sphere, probe 1.4 A. Computed for selected atoms only.
  const SPHERE = (function (n) {
    const pts = [], inc = Math.PI * (3 - Math.sqrt(5));
    for (let i = 0; i < n; i++) {
      const y = 1 - (i / (n - 1)) * 2, r = Math.sqrt(Math.max(0, 1 - y * y)), phi = i * inc;
      pts.push([Math.cos(phi) * r, y, Math.sin(phi) * r]);
    }
    return pts;
  })(92);

  function atomSASA(atomsSel, grid, probe) {
    probe = probe === undefined ? 1.4 : probe;
    let total = 0;
    const per = [];
    for (const a of atomsSel) {
      const R = vdw(a.elem) + probe;
      const nb = grid.near(a.xyz, R + 3.6).map((i) => grid.atoms[i]).filter((o) => o !== a);
      let acc = 0;
      for (const s of SPHERE) {
        const p = [a.xyz[0] + s[0] * R, a.xyz[1] + s[1] * R, a.xyz[2] + s[2] * R];
        let buried = false;
        for (const o of nb) {
          const Ro = vdw(o.elem) + probe;
          const dx = p[0] - o.xyz[0], dy = p[1] - o.xyz[1], dz = p[2] - o.xyz[2];
          if (dx * dx + dy * dy + dz * dz < Ro * Ro) { buried = true; break; }
        }
        if (!buried) acc++;
      }
      const area = 4 * Math.PI * R * R * (acc / SPHERE.length);
      per.push({ atom: a, area });
      total += area;
    }
    return { total, per };
  }

  // Tien et al. 2013, theoretical maximum accessible area per residue (A^2)
  const MAXASA = {
    ALA: 129, ARG: 274, ASN: 195, ASP: 193, CYS: 167, GLN: 225, GLU: 223, GLY: 104,
    HIS: 224, ILE: 197, LEU: 201, LYS: 236, MET: 224, PHE: 240, PRO: 159, SER: 155,
    THR: 172, TRP: 285, TYR: 263, VAL: 174
  };

  // ------------------------------------------------- residue property table
  // Volume: Zamyatnin 1972 (A^3). Hydropathy: Kyte & Doolittle 1982.
  const AAPROPS = {
    ALA: { vol: 88.6, kd: 1.8, charge: 0, cls: 'nonpolar' },
    ARG: { vol: 173.4, kd: -4.5, charge: 1, cls: 'basic' },
    ASN: { vol: 114.1, kd: -3.5, charge: 0, cls: 'polar' },
    ASP: { vol: 111.1, kd: -3.5, charge: -1, cls: 'acidic' },
    CYS: { vol: 108.5, kd: 2.5, charge: 0, cls: 'polar' },
    GLN: { vol: 143.8, kd: -3.5, charge: 0, cls: 'polar' },
    GLU: { vol: 138.4, kd: -3.5, charge: -1, cls: 'acidic' },
    GLY: { vol: 60.1, kd: -0.4, charge: 0, cls: 'special' },
    HIS: { vol: 153.2, kd: -3.2, charge: 0.1, cls: 'basic' },
    ILE: { vol: 166.7, kd: 4.5, charge: 0, cls: 'nonpolar' },
    LEU: { vol: 166.7, kd: 3.8, charge: 0, cls: 'nonpolar' },
    LYS: { vol: 168.6, kd: -3.9, charge: 1, cls: 'basic' },
    MET: { vol: 162.9, kd: 1.9, charge: 0, cls: 'nonpolar' },
    PHE: { vol: 189.9, kd: 2.8, charge: 0, cls: 'aromatic' },
    PRO: { vol: 112.7, kd: -1.6, charge: 0, cls: 'special' },
    SER: { vol: 89.0, kd: -0.8, charge: 0, cls: 'polar' },
    THR: { vol: 116.1, kd: -0.7, charge: 0, cls: 'polar' },
    TRP: { vol: 227.8, kd: -0.9, charge: 0, cls: 'aromatic' },
    TYR: { vol: 193.6, kd: -1.3, charge: 0, cls: 'aromatic' },
    VAL: { vol: 140.0, kd: 4.2, charge: 0, cls: 'nonpolar' }
  };

  // ------------------------------------------------------------- interfaces
  // Residues of one chain with any heavy atom within `cut` of another chain.
  function interfaceResidues(atoms, grid, cut) {
    cut = cut || 5.0;
    const hits = new Map();
    for (const a of atoms) {
      if (a.elem === 'H') continue;
      for (const i of grid.near(a.xyz, cut)) {
        const o = grid.atoms[i];
        if (o.chain === a.chain) continue;
        if (!hits.has(key(a))) hits.set(key(a), { res: a.res, partners: new Set(), minD: 99 });
        const h = hits.get(key(a));
        h.partners.add(key(o));
        h.minD = Math.min(h.minD, dist(a.xyz, o.xyz));
      }
    }
    return hits;
  }

  // ------------------------------------------- approach / clearance geometry
  // Fraction of a sphere of radius R around `p` that is not occupied by protein.
  // A residue on a flat surface sits near 0.5; one on a protruding loop goes higher.
  function freeFraction(p, grid, R) {
    const near = grid.near(p, R + 3).map((i) => grid.atoms[i]);
    let free = 0, n = 0;
    const steps = 10;
    for (let i = 1; i <= steps; i++) {
      const r = R * Math.cbrt(i / steps);
      for (const s of SPHERE) {
        const q = [p[0] + s[0] * r, p[1] + s[1] * r, p[2] + s[2] * r];
        n++;
        let hit = false;
        for (const o of near) {
          const dx = q[0] - o.xyz[0], dy = q[1] - o.xyz[1], dz = q[2] - o.xyz[2];
          const rr = vdw(o.elem);
          if (dx * dx + dy * dy + dz * dz < rr * rr) { hit = true; break; }
        }
        if (!hit) free++;
      }
    }
    return n ? free / n : 0;
  }

  // A ray-cast "open approach direction" measure was tried here and removed:
  // against 40 residues of adenylate kinase it tracked relative SASA at only
  // r = +0.26 and was zero for 9 residues out of 10, so it told nothing.
  // Large-probe SASA (r = +0.89) and freeFraction (r = +0.87) are kept instead.

  // Crude three-state secondary structure from backbone geometry:
  // CA(i)-CA(i+3) distance plus the CA(i-1..i+2) virtual torsion.
  function secondaryStructure(chainRes) {
    const aa = chainRes.filter((r) => r.isAA);
    const ss = new Map();
    for (let i = 0; i < aa.length; i++) ss.set(aa[i].key, 'C');
    for (let i = 1; i + 2 < aa.length; i++) {
      const c = [aa[i - 1], aa[i], aa[i + 1], aa[i + 2]];
      if (c.some((r) => !r.atoms.CA)) continue;
      if (Math.abs(c[3].resi - c[0].resi) !== 3) continue;
      const d13 = dist(c[0].atoms.CA, c[2].atoms.CA);
      const d14 = dist(c[0].atoms.CA, c[3].atoms.CA);
      const tau = dihedral(c[0].atoms.CA, c[1].atoms.CA, c[2].atoms.CA, c[3].atoms.CA);
      let s = 'C';
      if (d14 > 4.5 && d14 < 6.6 && tau > 30 && tau < 80) s = 'H';
      else if (d14 > 9.5 && (tau > 150 || tau < -150 || Math.abs(tau) > 140) && d13 > 6.2) s = 'E';
      for (const r of c) if (s !== 'C') ss.set(r.key, s);
    }
    return ss;
  }

  global.PL = {
    freeFraction, secondaryStructure,
    sub, add, mul, dot, cross, norm, unit, dist, wrap, dihedral, angleDeg, place,
    AA3to1, AA1to3, AAPROPS, MAXASA, VDW, vdw,
    parseStructure, parsePDB, parseCIF, buildResidues, chainsOf, key,
    Grid, buildSidechain, measureChis, rotamers, clashEnergy, chiCombos,
    atomSASA, interfaceResidues, sidechainAtomNames
  };
})(window);
