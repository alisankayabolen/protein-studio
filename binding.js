'use strict';
/* binding.js — what holds two chains together, and what a mutation does to it.

   There is no docking here and no free-energy function. What there is, is the
   set of things that can be measured exactly from coordinates and that
   actually decide whether an interface survives a substitution:

     buried surface area   SASA(A alone) + SASA(B alone) - SASA(AB), the
                           standard measure of how much surface the two
                           partners hide from water by sitting together.
     per-residue share     the same subtraction done one residue at a time,
                           which ranks who is actually holding the interface.
     contacts              salt bridges (carboxyl oxygen to Arg/Lys/His
                           nitrogen within 4.0 A), polar contacts (N or O to
                           N or O within 3.5 A) and hydrophobic contacts
                           (carbon to carbon within 4.5 A), counted only
                           across the interface, never within one chain.
     clashes               atoms closer than the sum of their van der Waals
                           radii minus 0.4 A, again only across the interface.

   Mutate, and all of it is recomputed and shown against the unmutated state.
   A smaller buried area, a lost salt bridge or a new clash across the
   interface is a real structural statement about that substitution. It is not
   a dissociation constant and not a ddG, and the app says so where it reports
   the numbers.

   Where no complex structure is loaded there is nothing to measure, and the
   tab says that plainly instead of inventing a number. It then shows the
   binding regions UniProt annotates for the protein — fetched, not stored
   here — and can search the PDB for an entry that holds this protein together
   with a named partner. */

const BINDING = (function () {

  const SALT_D = 4.0, POLAR_D = 3.5, APOLAR_D = 4.5, CLASH_SLACK = 0.4;
  const POS_N = { ARG: ['NE', 'NH1', 'NH2'], LYS: ['NZ'], HIS: ['ND1', 'NE2'] };
  const NEG_O = { ASP: ['OD1', 'OD2'], GLU: ['OE1', 'OE2'] };

  const sasaOf = (atoms, grid, probe) => P.atomSASA(atoms, grid, probe == null ? 1.4 : probe).total;

  function atomsOfChains(res, set) {
    const out = [];
    for (const r of res.order) if (set.has(r.chain)) for (const a of r.list) out.push(a);
    return out;
  }
  function residuesOfChains(res, set) {
    return res.order.filter((r) => set.has(r.chain));
  }

  function isPos(a) { const l = POS_N[a.resn]; return !!(l && l.indexOf(a.name) >= 0); }
  function isNeg(a) { const l = NEG_O[a.resn]; return !!(l && l.indexOf(a.name) >= 0); }
  const isPolar = (a) => a.elem === 'N' || a.elem === 'O';
  const isC = (a) => a.elem === 'C';

  /* Measure one interface. `A` and `B` are sets of chain ids. */
  function measure(res, A, B) {
    const nm = (set) => [...set].map((c) => moleculeName(c, true)).join(' + ');
    return measureSets(residuesOfChains(res, A), residuesOfChains(res, B), nm(A), nm(B));
  }

  /* The same measurement over two explicit residue lists, so a pose produced
     by the search can be measured exactly like a deposited complex. */
  function measureSets(resA, resB, labelA, labelB) {
    const atomsA = [], atomsB = [];
    for (const r of resA) for (const a of r.list) atomsA.push(a);
    for (const r of resB) for (const a of r.list) atomsB.push(a);
    if (!atomsA.length || !atomsB.length) return null;
    const all = atomsA.concat(atomsB);

    const gA = new P.Grid(atomsA, 8), gB = new P.Grid(atomsB, 8), gAB = new P.Grid(all, 8);
    const freeA = sasaOf(atomsA, gA), freeB = sasaOf(atomsB, gB);
    const boundA = sasaOf(atomsA, gAB), boundB = sasaOf(atomsB, gAB);
    const bsa = (freeA + freeB) - (boundA + boundB);

    // who holds it: the same subtraction, residue by residue
    const share = [];
    for (const [side, list, gFree] of [['A', resA, gA], ['B', resB, gB]]) {
      for (const r of list) {
        if (!r.isAA) continue;
        const d = P.atomSASA(r.list, gFree, 1.4).total - P.atomSASA(r.list, gAB, 1.4).total;
        if (d > 1) share.push({ side: side, r: r, d: d });
      }
    }
    share.sort((x, y) => y.d - x.d);

    // contacts, counted only across the interface
    const gridB = new P.Grid(atomsB, APOLAR_D + 1);
    const salt = [], polar = [], apolar = [], clash = [];
    for (const a of atomsA) {
      for (const bi of gridB.near(a.xyz, APOLAR_D)) {
        const b = gridB.atoms[bi];
        const d = P.dist(a.xyz, b.xyz);
        const lim = (P.vdw(a.elem) + P.vdw(b.elem)) - CLASH_SLACK;
        if (d < lim) clash.push({ a: a, b: b, d: d, over: lim - d });
        if (d <= SALT_D && ((isPos(a) && isNeg(b)) || (isNeg(a) && isPos(b)))) salt.push({ a: a, b: b, d: d });
        else if (d <= POLAR_D && isPolar(a) && isPolar(b)) polar.push({ a: a, b: b, d: d });
        else if (d <= APOLAR_D && isC(a) && isC(b)) apolar.push({ a: a, b: b, d: d });
      }
    }
    // Key a contact by position only. Keying it by residue name too would make
    // every contact of a mutated residue look lost and re-gained, since the
    // name is exactly what a substitution changes.
    const pairKey = (c) => c.a.chain + c.a.resi + '|' + c.b.chain + c.b.resi;
    const pairLabel = (c) => c.a.resn + c.a.resi + ' ' + c.a.chain + ' ↔ ' + c.b.resn + c.b.resi + ' ' + c.b.chain;
    const uniqPairs = (list) => { const m = new Map(); for (const c of list) if (!m.has(pairKey(c))) m.set(pairKey(c), pairLabel(c)); return m; };

    return {
      bsa: bsa, perSide: { A: freeA - boundA, B: freeB - boundB },
      share: share, nIface: share.length,
      salt: salt, polar: polar, apolar: apolar, clash: clash,
      saltPairs: uniqPairs(salt), polarPairs: uniqPairs(polar), clashPairs: uniqPairs(clash),
      chainsA: labelA, chainsB: labelB
    };
  }


  /* ------------------------------------------- site-directed rough placing */

  const CHARGE = { ASP: -1, GLU: -1, LYS: 1, ARG: 1, HIS: 0.5 };

  function chargedPoints(residues) {
    const out = [];
    for (const r of residues) {
      const q = CHARGE[r.resn]; if (!q) continue;
      const names = POS_N[r.resn] || NEG_O[r.resn] || [];
      let pts = r.list.filter((a) => names.indexOf(a.name) >= 0);
      if (!pts.length && r.atoms.CB) pts = r.list.filter((a) => a.name === 'CB');
      for (const a of pts) out.push({ xyz: a.xyz, q: q });
    }
    return out;
  }

  // A moved copy of the partner's residues, so a pose can be measured exactly
  // like a deposited complex. The originals are untouched.
  function movedResidues(partnerRes, pose) {
    return partnerRes.map((r) => ({
      resn: r.resn, resi: r.resi, chain: 'Z', key: 'Z|' + r.resi, isAA: r.isAA, bmean: r.bmean,
      atoms: r.atoms,
      list: r.list.map((a) => ({ name: a.name, elem: a.elem, resn: a.resn, resi: a.resi, chain: 'Z', xyz: pose.map(a.xyz) }))
    }));
  }

  /* Bring two named patches together and measure what the contact would be.
     The cheap pass ranks every orientation by how much surface comes into
     range and whether the charges across it complement each other; only the
     best handful are measured properly, since the exact measurement is the
     expensive part. */
  function dock(hostRes, hostSite, partner, partnerRes, partnerSite, opts) {
    opts = opts || {};
    const hostAtoms = [];
    for (const r of hostRes) for (const a of r.list) hostAtoms.push(a);
    const hostCA = hostAtoms.filter((a) => a.name === 'CA');
    if (!hostCA.length) return null;
    const gCA = new P.Grid(hostCA, 6);
    const fH = siteFrame(hostSite, hostAtoms.map((a) => a.xyz));
    const fP = siteFrame(partnerSite, partner.atoms.map((a) => a.xyz));
    if (!fH || !fP) return null;

    const poses = searchPoses(gCA, fH, partner, fP, { spins: opts.spins || 24, tilts: opts.tilts || 5 });
    if (!poses.length) return null;

    const pCA = partner.atoms.filter((a) => a.name === 'CA').map((a) => a.xyz);
    const hostQ = chargedPoints(hostRes);
    const gQ = hostQ.length ? new P.Grid(hostQ, 10) : null;
    const pQ = chargedPoints(partnerRes);

    for (const pose of poses) {
      let touch = 0, clash = 0, good = 0, bad = 0;
      for (const p of pCA) {
        const q = pose.map(p);
        touch += gCA.near(q, 9).length;
        clash += gCA.near(q, 4.2).length;
      }
      if (gQ) for (const c of pQ) {
        const q = pose.map(c.xyz);
        for (const i of gQ.near(q, 8)) {
          const h = gQ.atoms[i];
          if (h.q * c.q < 0) good++; else bad++;
        }
      }
      pose.cheap = touch + 6 * (good - bad) - 20 * clash;
      pose.touch = touch;
    }
    poses.sort((a, b) => b.cheap - a.cheap);

    const tried = [];
    for (const pose of poses.slice(0, opts.exact || 5)) {
      const moved = movedResidues(partnerRes, pose);
      const m = measureSets(hostRes, moved, t('thisProtein'), t('partnerLbl'));
      if (!m) continue;
      m.score = m.bsa - 40 * m.clashPairs.size + 80 * m.saltPairs.size;
      tried.push({ pose: pose, m: m });
    }
    if (!tried.length) return null;
    tried.sort((a, b) => b.m.score - a.m.score);
    return { best: tried[0], tried: tried, nPoses: poses.length };
  }

  /* ------------------------------------------------------- known complexes */

  // Does the PDB hold an entry with both of these proteins in it? Asked of
  // RCSB rather than answered from a stored list, so the answer stays right
  // as the PDB grows.
  async function findComplexes(accA, accB) {
    const node = (acc) => ({
      type: 'terminal', service: 'text',
      parameters: {
        attribute: 'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession',
        operator: 'exact_match', value: acc.toUpperCase()
      }
    });
    const q = {
      query: { type: 'group', logical_operator: 'and', nodes: [node(accA), node(accB)] },
      return_type: 'entry',
      request_options: { paginate: { start: 0, rows: 25 }, results_content_type: ['experimental'] }
    };
    const r = await fetch('https://search.rcsb.org/rcsbsearch/v2/query', {
      method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(q)
    });
    if (r.status === 204) return [];                 // RCSB answers 204 for "no hits"
    if (!r.ok) throw new Error('HTTP ' + r.status);
    const d = await r.json();
    return (d.result_set || []).map((x) => x.identifier);
  }

  /* A hit that contains both proteins is not necessarily a complex. A chimera
     carries both in ONE chain, and measuring an "interface" there would be
     meaningless — that is a fusion, and it belongs in the Fusion tab. So each
     hit is opened far enough to see whether the two accessions sit on separate
     polymer entities or on the same one. */
  async function classifyEntry(id, accA, accB) {
    const base = 'https://data.rcsb.org/rest/v1/core/';
    const entry = await NET.json(base + 'entry/' + id);
    const title = ((entry.struct || {}).title) || '';
    const eids = ((entry.rcsb_entry_container_identifiers || {}).polymer_entity_ids) || [];
    const ents = [];
    for (const eid of eids) {
      let e = null;
      try { e = await NET.json(base + 'polymer_entity/' + id + '/' + eid); } catch (_) { continue; }
      const accs = new Set();
      for (const al of (e.rcsb_polymer_entity_align || [])) {
        if (/uniprot/i.test(al.reference_database_name || '') && al.reference_database_accession)
          accs.add(String(al.reference_database_accession).toUpperCase());
      }
      for (const r of ((e.rcsb_polymer_entity_container_identifiers || {}).reference_sequence_identifiers || [])) {
        if (/uniprot/i.test(r.database_name || '') && r.database_accession)
          accs.add(String(r.database_accession).toUpperCase());
      }
      ents.push({
        eid: eid, accs: accs,
        chains: ((e.rcsb_polymer_entity_container_identifiers || {}).auth_asym_ids) || [],
        name: ((e.rcsb_polymer_entity || {}).pdbx_description) || ''
      });
    }
    const A = String(accA).toUpperCase(), B = String(accB).toUpperCase();
    const onlyA = ents.filter((e) => e.accs.has(A) && !e.accs.has(B));
    const onlyB = ents.filter((e) => e.accs.has(B) && !e.accs.has(A));
    const both = ents.filter((e) => e.accs.has(A) && e.accs.has(B));
    let kind = 'unclear';
    if (onlyA.length && onlyB.length) kind = 'complex';
    else if (both.length) kind = 'fusion';
    return {
      id: id, title: title, kind: kind,
      chainA: (onlyA[0] || {}).chains ? onlyA[0].chains[0] : null,
      chainB: (onlyB[0] || {}).chains ? onlyB[0].chains[0] : null,
      fusionName: (both[0] || {}).name || ''
    };
  }

  // A gene symbol or name to a reviewed human accession, through UniProt.
  async function resolveAccession(q) {
    q = (q || '').trim();
    if (!q) return null;
    if (/^[OPQ][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}$/i.test(q)) {
      return { acc: q.toUpperCase(), label: q.toUpperCase() };
    }
    const d = await NET.json('https://rest.uniprot.org/uniprotkb/search?query=' +
      encodeURIComponent('(gene:' + q + ' OR protein_name:' + q + ') AND reviewed:true AND organism_id:9606') +
      '&fields=accession,id,gene_names,protein_name&size=5');
    const hit = (d.results || [])[0];
    if (!hit) return null;
    const gene = ((hit.genes || [])[0] || {});
    return {
      acc: hit.primaryAccession,
      label: ((gene.geneName || {}).value || hit.uniProtkbId || hit.primaryAccession)
    };
  }



  /* ------------------------------------------------- scanning both surfaces */

  /* Patches spread over a surface, to be tried against each other.

     Exposure is judged by how crowded a residue's neighbourhood is rather
     than by computing its accessible surface: the scan tries thousands of
     arrangements and a full SASA for every residue first would cost more than
     the search. The seeds are then chosen farthest-point: each new one is the
     exposed residue furthest from those already taken, so a handful of patches
     covers the whole surface instead of clustering in one open region. */
  function surfacePatches(residues, grid, n) {
    const aa = residues.filter((r) => r.isAA && r.atoms.CA);
    if (!aa.length) return [];
    const crowd = aa.map((r) => ({ r: r, c: grid.near(r.atoms.CA, 10).length }));
    crowd.sort((a, b) => a.c - b.c);
    const open = crowd.slice(0, Math.max(n * 4, Math.ceil(crowd.length * 0.45))).map((x) => x.r);
    if (!open.length) return [];

    const seeds = [open[0]];
    while (seeds.length < Math.min(n, open.length)) {
      let best = null, bestD = -1;
      for (const r of open) {
        if (seeds.indexOf(r) >= 0) continue;
        let d = Infinity;
        for (const s2 of seeds) d = Math.min(d, P.dist(r.atoms.CA, s2.atoms.CA));
        if (d > bestD) { bestD = d; best = r; }
      }
      if (!best) break;
      seeds.push(best);
    }
    return seeds.map((s2) => ({
      seed: s2,
      res: aa.filter((r) => P.dist(r.atoms.CA, s2.atoms.CA) <= 10)
    })).filter((p2) => p2.res.length >= 3);
  }

  /* A scan with no site given.

     Every patch on one surface is brought against every patch on the other and
     the orientations around that pairing are tried, which is a coarse stand-in
     for the six-dimensional search real docking does with Fourier methods. It
     is coarser in every way: the sampling is sparse, both molecules are rigid,
     and the ranking has no desolvation term, which is where a real scoring
     function gets most of its discrimination. What comes out is a short list
     of places worth looking at, not a prediction. */
  async function scanSites(hostRes, partner, partnerRes, opts, onProgress) {
    opts = opts || {};
    const nSeeds = opts.seeds || 8, spins = opts.spins || 12, tilts = opts.tilts || 3;
    const hostAtoms = [];
    for (const r of hostRes) for (const a of r.list) hostAtoms.push(a);
    const hostCA = hostAtoms.filter((a) => a.name === 'CA');
    if (!hostCA.length) return null;
    const gCA = new P.Grid(hostCA, 6);
    const gHost = new P.Grid(hostAtoms, 8);
    const gPart = new P.Grid(partner.atoms, 8);
    // painted once; the search reads it a few million times
    const field = occupancyField(hostCA.map((a) => a.xyz), 1.5, 5.2, 9);

    const hostPatches = surfacePatches(hostRes, gHost, nSeeds);
    const partPatches = surfacePatches(partnerRes, gPart, nSeeds);
    if (!hostPatches.length || !partPatches.length) return null;

    const pCA = partner.atoms.filter((a) => a.name === 'CA').map((a) => a.xyz);
    const hostQ = chargedPoints(hostRes);
    const gQ = hostQ.length ? new P.Grid(hostQ, 10) : null;
    const pQ = chargedPoints(partnerRes);
    const stride = pCA.length > 300 ? 3 : 2;

    const cands = [];
    let done = 0;
    const total = hostPatches.length * partPatches.length;
    for (const hp of hostPatches) {
      const fH = siteFrame(hp.res, hostAtoms.map((a) => a.xyz));
      for (const pp of partPatches) {
        const fP = siteFrame(pp.res, partner.atoms.map((a) => a.xyz));
        done++;
        if (!fH || !fP) continue;
        const poses = searchPoses(gCA, fH, partner, fP, { spins: spins, tilts: tilts, stride: stride, field: field });
        let best = null;
        for (const pose of poses) {
          let touch = 0, clash = 0, good = 0, bad = 0;
          for (let i = 0; i < pCA.length; i += stride) {
            const q = pose.map(pCA[i]);
            touch += field.touch(q[0], q[1], q[2]);
            if (field.blocked(q[0], q[1], q[2])) clash++;
          }
          if (gQ) for (const c of pQ) {
            const q = pose.map(c.xyz);
            for (const i of gQ.near(q, 8)) {
              const h = gQ.atoms[i];
              if (h.q * c.q < 0) good++; else bad++;
            }
          }
          const sc = touch * stride + 6 * (good - bad) - 20 * clash * stride;
          if (!best || sc > best.cheap) best = { pose: pose, cheap: sc, hp: hp, pp: pp };
        }
        if (best) cands.push(best);
        if (onProgress && (done % 4 === 0)) {
          onProgress(done, total);
          await new Promise((r) => setTimeout(r, 0));     // let the page breathe
          if (opts.alive && !opts.alive()) return null;   // a newer scan took over
        }
      }
    }
    if (!cands.length) return null;
    cands.sort((a, b) => b.cheap - a.cheap);

    const exact = [];
    const take = Math.min(opts.exact || 10, cands.length);
    for (let i = 0; i < take; i++) {
      const c = cands[i];
      const moved = movedResidues(partnerRes, c.pose);
      const m = measureSets(hostRes, moved, hostName(), partnerName());
      if (!m) continue;
      m.score = m.bsa - 40 * m.clashPairs.size + 80 * m.saltPairs.size;
      exact.push({ pose: c.pose, m: m, hostSeed: c.hp.seed, partnerSeed: c.pp.seed });
      if (onProgress) {
        onProgress(total, total, i + 1, take);
        await new Promise((r) => setTimeout(r, 0));
        if (opts.alive && !opts.alive()) return null;
      }
    }
    if (!exact.length) return null;
    exact.sort((a, b) => b.m.score - a.m.score);
    return { list: exact, tried: cands.length, patches: [hostPatches.length, partPatches.length] };
  }

  /* ------------------------------------------------------------------ UI */
  /* The rough-placing panel. It appears only when a partner has been fetched
     in the Fusion tab, because without a second molecule there is nothing to
     bring together. */
  function renderDockPanel(box) {
    const pr = state.partner;
    box.appendChild(el('h3', null, t('dockTitle')));
    box.appendChild(el('p', 'muted small', t('dockWhat')));
    if (!pr) {
      // Fetching the partner used to mean a trip to the Fusion tab, which is a
      // different question from this one. The same search lives here now.
      box.appendChild(el('p', 'muted small', t('dockPickPartner')));
      const row = el('div', 'row gap');
      const inp = document.createElement('input');
      inp.id = 'bnPartnerSearch'; inp.type = 'search'; inp.spellcheck = false;
      inp.placeholder = 'LDLR, GFP, P01130…';
      inp.addEventListener('keydown', (e) => { if (e.key === 'Enter') searchPartner(inp.value); });
      const go = el('button', null, t('fetchExpr'));
      go.onclick = () => searchPartner(inp.value);
      row.appendChild(inp); row.appendChild(go);
      box.appendChild(row);
      const alt = el('div', 'row gap');
      const off = el('button', 'ghost sm', t('qLocal'));
      off.onclick = () => loadLocalPartner('adk');
      alt.appendChild(off);
      box.appendChild(alt);
      return;
    }
    const swap = el('div', 'row gap');
    const other = el('button', 'ghost sm', t('dockChangePartner'));
    other.onclick = () => { clearPartner(); render(); };
    swap.appendChild(other);
    box.appendChild(swap);

    /* Two number boxes rather than one "158-168" field: a phone opens the
       numeric keypad for a numeric field, and that keypad has no hyphen, so
       the range could not be typed at all. */
    const mkPair = (idA, idB, label, from, to) => {
      const wrap = el('div', 'fld rangefld');
      wrap.appendChild(el('span', null, label));
      const pair = el('span', 'rangepair');
      const a = document.createElement('input'), b2 = document.createElement('input');
      for (const [i, id, v] of [[a, idA, from], [b2, idB, to]]) {
        i.id = id; i.type = 'number'; i.min = '1'; i.value = (v == null ? '' : v);
        i.setAttribute('inputmode', 'numeric');
      }
      pair.appendChild(a); pair.appendChild(el('span', 'rangedash', '–')); pair.appendChild(b2);
      wrap.appendChild(pair);
      return wrap;
    };

    const hs = defaultHostSite();
    const row = el('div', 'row wrap gap');
    row.appendChild(mkPair('dkHostA', 'dkHostB', t('dockHostSite'), hs ? hs[0] : '', hs ? hs[1] : ''));
    row.appendChild(mkPair('dkPartA', 'dkPartB', t('dockPartnerSite'), '', ''));
    box.appendChild(row);

    // Known regions, pickable, so the numbers need not be typed at all.
    const picks = el('div', 'row wrap gap');
    const hostSel = regionSelect(annotRegions(state.annot), t('dockHostRegions'), (f) => {
      $('dkHostA').value = f.start; $('dkHostB').value = f.end;
      try { zoomToRange(f.start, f.end); } catch (_) { }
    });
    if (hostSel) picks.appendChild(hostSel);
    const pSel = regionSelect(annotRegions(pr.annot), t('dockPartnerRegions'), (f) => {
      $('dkPartA').value = f.start; $('dkPartB').value = f.end;
    });
    if (pSel) picks.appendChild(pSel);
    else if (pr.acc && !pr.annot) {
      const b3 = el('button', 'ghost sm', t('dockLoadPartnerRegions'));
      b3.onclick = async () => {
        b3.disabled = true;
        try { pr.annot = await fetchUniProtAnnotations(pr.acc); } catch (_) { pr.annot = { features: [] }; }
        render();
      };
      picks.appendChild(b3);
    }
    if (state.sel && state.sel.length) {
      const b4 = el('button', 'ghost sm', t('dockUseSelection'));
      b4.onclick = () => {
        const hs2 = defaultHostSite();
        if (hs2) { $('dkHostA').value = hs2[0]; $('dkHostB').value = hs2[1]; }
      };
      picks.appendChild(b4);
    }
    if (picks.childElementCount) box.appendChild(picks);

    const go = el('button', null, t('dockGo'));
    go.id = 'dkGo';
    go.onclick = () => runDock();
    box.appendChild(go);

    box.appendChild(el('h3', null, t('scanTitle')));
    box.appendChild(el('p', 'muted small', t('scanWhat')));
    const srow = el('div', 'row wrap gap');
    const sgo = el('button', 'ghost', t('scanGo'));
    sgo.id = 'dkScan';
    sgo.onclick = () => runScan();
    srow.appendChild(sgo);
    const lab = el('label', 'fld');
    const cb = document.createElement('input');
    cb.type = 'checkbox'; cb.id = 'dkThorough';
    // the panel is rebuilt whenever a partner arrives, which used to throw
    // this setting away between loading the partner and pressing scan
    cb.checked = !!state.scanThorough;
    cb.onchange = () => { state.scanThorough = cb.checked; };
    lab.appendChild(cb); lab.appendChild(el('span', null, t('scanThorough')));
    srow.appendChild(lab);
    box.appendChild(srow);
    box.appendChild(el('p', 'muted small', t('dockSiteHelp', pr.label || '', pr.first + '–' + pr.last)));
    box.appendChild(el('div', null)).id = 'dkOut';
  }

  // A sensible starting guess for the patch on this protein: whatever is
  // selected, else the region UniProt calls a binding region.
  function defaultHostSite() {
    const sel = state.sel || [];
    if (sel.length) {
      const ns = [...sel].map((k) => (state.res.map.get(k) || {}).resi).filter((x) => x != null);
      if (ns.length) return [Math.min.apply(null, ns), Math.max.apply(null, ns)];
    }
    const f = annotRegions(state.annot)[0];
    return f ? [f.start, f.end] : null;
  }

  // Regions a UniProt record calls binding, interaction or receptor regions.
  function annotRegions(annot) {
    return ((annot && annot.features) || []).filter((x) =>
      x.type === 'Binding site' ||
      (x.type === 'Region' && /bind|receptor|interact/i.test(x.desc || '')));
  }
  function regionSelect(feats, label, onPick) {
    if (!feats.length) return null;
    const l = el('label', 'fld');
    l.appendChild(el('span', null, label));
    const sel = document.createElement('select');
    const o0 = document.createElement('option');
    o0.value = ''; o0.textContent = t('dockPickRegion');
    sel.appendChild(o0);
    feats.forEach((f, i) => {
      const o = document.createElement('option');
      o.value = String(i);
      o.textContent = f.start + '–' + f.end + '  ' + (f.desc || f.type);
      sel.appendChild(o);
    });
    sel.onchange = () => { const f = feats[parseInt(sel.value, 10)]; if (f) onPick(f); };
    l.appendChild(sel);
    return l;
  }

  function parseRange(v) {
    const m = /^\s*(\d+)\s*[-–]\s*(\d+)\s*$/.exec(v || '');
    if (m) return [parseInt(m[1], 10), parseInt(m[2], 10)];
    const n = parseInt(v, 10);
    return isFinite(n) ? [n, n] : null;
  }

  function runDock() {
    const pr = state.partner;
    const out = $('dkOut'); if (!out) return;
    out.innerHTML = '';
    const pair = (a, b) => {
      const x = parseInt($(a).value, 10), y = parseInt($(b).value, 10);
      if (!isFinite(x) || !isFinite(y)) return null;
      return [Math.min(x, y), Math.max(x, y)];
    };
    const hr = pair('dkHostA', 'dkHostB'), prr = pair('dkPartA', 'dkPartB');
    if (!hr || !prr) { out.appendChild(el('p', 'warn', t('dockNeedSites'))); return; }
    const chain = [...state.chains.keys()][0];
    const hostRes = state.res.order.filter((r) => r.isAA && r.chain === chain);
    const hostSite = hostRes.filter((r) => r.resi >= hr[0] && r.resi <= hr[1]);
    const partnerRes = [...pr.res.map.values()].filter((r) => r.isAA);
    const partnerSite = partnerRes.filter((r) => r.resi >= prr[0] && r.resi <= prr[1]);
    if (!hostSite.length || !partnerSite.length) { out.appendChild(el('p', 'warn', t('dockEmptySite'))); return; }
    busy(true);
    setTimeout(() => {
      try {
        const r = dock(hostRes, hostSite, pr, partnerRes, partnerSite, {});
        if (!r) { out.appendChild(el('p', 'warn', t('dockFailed'))); busy(false); return; }
        pr.pose = r.best.pose;
        pr.dock = r.best.m;
        try { drawPartner(); } catch (_) { }
        drawDock(out, r, hr, prr);
      } catch (e) {
        out.appendChild(el('p', 'warn', String(e.message)));
      }
      busy(false);
    }, 10);
  }

  function drawDock(out, r, hr, prr) {
    const m = r.best.m;
    out.innerHTML = '';
    out.appendChild(el('p', 'small', t('dockFound', r.nPoses, hr[0] + '–' + hr[1], prr[0] + '–' + prr[1])));
    const tb = el('table', 'kv');
    const add = (k, v) => { const tr = el('tr'); const a = el('td'); a.innerHTML = k; tr.appendChild(a); const b = el('td'); b.innerHTML = v; tr.appendChild(b); tb.appendChild(tr); };
    add(term('bsa', t('bsaLbl')), fmt0(m.bsa) + ' Å²');
    add(t('ifaceResidues'), m.nIface);
    add(t('saltBridges'), m.saltPairs.size);
    add(t('polarContacts'), m.polarPairs.size);
    add(t('ifaceClashes'), m.clashPairs.size);
    out.appendChild(tb);
    contactToggle(out, m);
    if (m.saltPairs.size) {
      out.appendChild(el('p', 'small', t('saltBridges') + ': ' + [...m.saltPairs.values()].slice(0, 6).join(', ')));
    }
    out.appendChild(el('h3', null, t('bindHolders')));
    const tb2 = el('table', 'data');
    tb2.innerHTML = '<tr><th>' + t('residue') + '</th><th>' + t('side') + '</th><th>' + t('buriedHere') + '</th></tr>';
    for (const x of m.share.slice(0, 10)) {
      const tr = el('tr');
      tr.innerHTML = '<td>' + x.r.resn + x.r.resi + '</td><td>' + (x.side === 'A' ? m.chainsA : m.chainsB) + '</td><td>' + fmt0(x.d) + ' Å²</td>';
      tb2.appendChild(tr);
    }
    out.appendChild(tb2);
    // what the alternatives looked like: a single standout pose means more
    // than a best-of-many that barely beat the rest
    if (r.tried.length > 1) {
      // Ordered by score, not by area alone, so show what the score was made
      // of; otherwise a smaller area sitting above a larger one looks wrong.
      const vals = r.tried.map((x) => Math.round(x.m.bsa) + ' Å² (' +
        x.m.saltPairs.size + '×' + t('saltShort') + ', ' + x.m.clashPairs.size + '×' + t('clashShort') + ')');
      out.appendChild(el('p', 'muted small', t('dockAlts', r.tried.length, vals.join(' · '))));
    }
    out.appendChild(el('p', 'note', t('dockCaveat')));
  }



  const fmt0 = (x) => Math.round(x).toLocaleString();
  // Molecules are named, not lettered: "A" says nothing, "APOE" does.
  const hostName = () => {
    const cid = [...(state.chains ? state.chains.keys() : ['A'])][0];
    return moleculeName(cid, false) || t('thisProtein');
  };
  const partnerName = () => {
    const pr = state.partner; if (!pr) return t('partnerLbl');
    if (pr.short) return pr.short;
    const l = pr.label || '';
    const dash = l.indexOf(' — ');
    const short = dash > 0 ? l.slice(0, dash) : l;
    return (short || pr.acc || t('partnerLbl')).slice(0, 22);
  };
  const resLabel = (r) => r.resn + r.resi + ' ' + r.chain;

  function chainBoxes() {
    const a = $('bnA'), b = $('bnB');
    if (!a || !b || !state.chains) return;
    const ids = [...state.chains.keys()];
    for (const sel of [a, b]) {
      const keep = sel.value;
      sel.innerHTML = '';
      for (const c of ids) {
        const o = document.createElement('option');
        o.value = c; o.textContent = c;
        sel.appendChild(o);
      }
      if (ids.indexOf(keep) >= 0) sel.value = keep;
    }
    if (!a.value || a.value === b.value) { a.value = ids[0]; b.value = ids[1] || ids[0]; }
  }

  function deltaPill(now, was, biggerIsBetter) {
    const d = now - was;
    if (Math.abs(d) < 0.5) return '<span class="pill">=</span>';
    const good = biggerIsBetter ? d > 0 : d < 0;
    return '<span class="pill ' + (good ? 'good' : 'bad') + '">' +
      (d > 0 ? '+' : '') + fmt0(d) + '</span>';
  }


  /* Showing the contacts on the structure, not only in a table. A salt bridge
     between two residues is far easier to judge when you can see which way the
     side chains point. Cylinders are drawn between the atom pairs that were
     counted, so what is on screen is exactly what was measured. */
  function clearContacts() {
    const v = state.viewer; if (!v) return;
    for (const sh of (state.contactShapes || [])) { try { v.removeShape(sh); } catch (_) { } }
    state.contactShapes = [];
    if (state.contactStyled && v) {
      for (const sel of state.contactStyled) { try { v.setStyle(sel, { cartoon: {} }); } catch (_) { } }
      state.contactStyled = null;
    }
  }

  function drawContacts(m, opts) {
    const v = state.viewer; if (!v || !m) return;
    clearContacts();
    opts = opts || {};
    const shapes = [];
    const pt = (xyz) => ({ x: xyz[0], y: xyz[1], z: xyz[2] });
    const add = (c, color, radius, dashed) => {
      try {
        shapes.push(v.addCylinder({
          start: pt(c.a.xyz), end: pt(c.b.xyz),
          radius: radius, color: color, dashed: !!dashed, fromCap: 1, toCap: 1
        }));
      } catch (_) { }
    };
    const seen = new Set();
    for (const c of m.salt.slice(0, 60)) {
      const k = c.a.chain + c.a.resi + '|' + c.b.chain + c.b.resi;
      if (seen.has('s' + k)) continue; seen.add('s' + k);
      add(c, '#d35400', 0.16);
    }
    for (const c of m.polar.slice(0, 120)) {
      const k = c.a.chain + c.a.resi + '|' + c.b.chain + c.b.resi;
      if (seen.has('s' + k) || seen.has('p' + k)) continue; seen.add('p' + k);
      add(c, '#1b8ab5', 0.1, true);
    }
    for (const c of m.clash.slice(0, 40)) add(c, '#c0392b', 0.2);
    state.contactShapes = shapes;

    // side chains of the residues that carry the interface, so the contacts
    // are attached to something visible
    if (opts.sticks !== false) {
      const top = m.share.slice(0, 14);
      const byChain = {};
      for (const x of top) (byChain[x.r.chain] = byChain[x.r.chain] || []).push(x.r.resi);
      const styled = [];
      for (const cid of Object.keys(byChain)) {
        const sel = { chain: cid, resi: byChain[cid] };
        try { v.addStyle(sel, { stick: { radius: 0.16 } }); styled.push(sel); } catch (_) { }
      }
      state.contactStyled = styled;
    }
    v.render();
  }

  function contactToggle(box, m) {
    const row = el('div', 'row gap');
    const b = el('button', 'ghost sm', t('showContacts'));
    let on = false;
    b.onclick = () => {
      on = !on;
      if (on) drawContacts(m); else clearContacts();
      if (state.viewer) state.viewer.render();
      b.textContent = on ? t('hideContacts') : t('showContacts');
    };
    row.appendChild(b);
    box.appendChild(row);
  }


  /* The scan's own panel: a button, a progress line, and the shortlist. Each
     row can be shown on the structure, so the candidates are looked at rather
     than read. */
  let scanRun = 0;
  function runScan() {
    const pr = state.partner;
    const out = $('dkOut'); if (!out || !pr) return;
    /* Starting a second scan while the first was still going left two of them
       writing into the same panel: whichever finished last won, so a finer
       scan's results could be replaced by the earlier, coarser ones. Each run
       now carries a number and only the newest may draw. */
    const mine = ++scanRun;
    const sgo = $('dkScan');
    if (sgo) { sgo.disabled = true; }
    out.innerHTML = '';
    const line = el('p', 'small', t('scanStarting'));
    out.appendChild(line);
    const chain = [...state.chains.keys()][0];
    const hostRes = state.res.order.filter((r) => r.isAA && r.chain === chain);
    const partnerRes = [...pr.res.map.values()].filter((r) => r.isAA);
    const thorough = ($('dkThorough') && $('dkThorough').checked) || !!state.scanThorough;
    busy(true);
    const t0 = Date.now();
    scanSites(hostRes, pr, partnerRes,
      Object.assign({ alive: () => mine === scanRun },
        thorough ? { seeds: 16, spins: 18, tilts: 5, exact: 14 } : { seeds: 8, spins: 12, tilts: 3, exact: 8 }),
      (done, total, ex, exTotal) => {
        if (mine !== scanRun) return;
        line.textContent = ex
          ? t('scanMeasuring', ex, exTotal)
          : t('scanProgress', done, total);
      }
    ).then((r) => {
      if (mine !== scanRun) return;            // a newer scan is in charge now
      busy(false);
      if (sgo) sgo.disabled = false;
      if (!r) { out.innerHTML = ''; out.appendChild(el('p', 'warn', t('dockFailed'))); return; }
      drawScan(out, r, Math.round((Date.now() - t0) / 1000));
    }).catch((e) => {
      if (mine !== scanRun) return;
      busy(false);
      if (sgo) sgo.disabled = false;
      out.innerHTML = '';
      out.appendChild(el('p', 'warn', String(e.message)));
    });
  }

  function drawScan(out, r, secs) {
    out.innerHTML = '';
    out.appendChild(el('p', 'small',
      t('scanDone', r.patches[0], r.patches[1], r.tried, r.list.length, secs)));
    const tb = el('table', 'data');
    tb.innerHTML = '<tr><th>#</th><th>' + t('bsaLbl') + '</th><th>' + t('saltBridges') +
      '</th><th>' + t('ifaceClashes') + '</th><th>' + t('whereLbl') + '</th></tr>';
    r.list.forEach((x, i) => {
      const tr = el('tr', 'click');
      tr.innerHTML = '<td>' + (i + 1) + '</td><td>' + fmt0(x.m.bsa) + ' Å²</td>' +
        '<td>' + x.m.saltPairs.size + '</td><td>' + x.m.clashPairs.size + '</td>' +
        '<td class="muted small">' + x.hostSeed.resn + x.hostSeed.resi + ' / ' +
        x.partnerSeed.resn + x.partnerSeed.resi + '</td>';
      tr.onclick = () => {
        state.partner.pose = x.pose;
        state.partner.dock = x.m;
        try { drawPartner(); } catch (_) { }
        clearContacts();
        drawContacts(x.m);
        banner(t('scanShowing', i + 1, fmt0(x.m.bsa)));
        const hb = $('handoffBox');
        if (hb) { hb.innerHTML = ''; handoff(hb); }
      };
      tb.appendChild(tr);
    });
    out.appendChild(tb);

    // whether anything actually stood out, or the list is a flat field
    // the restraints and the hand-off describe the top arrangement unless the
    // reader picks another row, so make that the one on offer straight away
    if (state.partner) state.partner.dock = r.list[0].m;

    /* Where does the list stop being interesting? Not necessarily after the
       first row: a protein can have more than one real binding site, and a
       scan that puts three arrangements well clear of the rest is saying
       something different from one that puts a single arrangement clear. So
       the biggest drop in the first few rows is found, rather than only
       comparing first against second. */
    const sc = r.list.map((x) => x.m.score);
    let cut = 0, gap = 0;
    for (let i = 0; i < Math.min(5, sc.length - 1); i++) {
      const g = (sc[i] - sc[i + 1]) / Math.max(1, Math.abs(sc[0]));
      if (g > gap) { gap = g; cut = i + 1; }
    }
    const standout = gap >= 0.2 ? cut : 0;
    for (let i = 0; i < standout; i++) {
      const tr = tb.rows[i + 1];
      if (tr) tr.classList.add('standout');
    }
    out.appendChild(el('p', 'note',
      standout === 0 ? t('scanFlat')
        : standout === 1 ? t('scanStandout')
          : t('scanStandoutN', standout)));
    out.appendChild(el('p', 'note', t('scanCaveat')));
    const hb = el('div');
    hb.id = 'handoffBox';
    out.appendChild(hb);
    handoff(hb);
  }

  /* Handing the question to something that can really answer it.

     Everything a real docking server needs is already here: the two
     structures, and the residues this app thinks matter. Rather than describe
     that, the panel writes the files and the restraint lists out ready to
     paste, so the step from here to HADDOCK or ClusPro is a download and an
     upload, not an afternoon of reformatting. */
  function handoff(box) {
    const pr = state.partner;
    box.appendChild(el('h3', null, t('handoffTitle')));
    box.appendChild(el('p', 'muted small', t('handoffWhy')));

    const row = el('div', 'row wrap gap');
    const dl = (name, text, label) => {
      const b = el('button', 'ghost sm', label);
      b.onclick = () => {
        const blob = new Blob([text], { type: 'text/plain' });
        const a = document.createElement('a');
        a.href = URL.createObjectURL(blob); a.download = name;
        document.body.appendChild(a); a.click();
        setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 1000);
      };
      row.appendChild(b);
    };
    const hostChain = [...state.chains.keys()][0];
    const safe = (x, fallback) => {
      const v = String(x || '').trim().split(/[\s,]+/)[0].replace(/[^A-Za-z0-9_-]/g, '');
      return v || fallback;
    };
    const hostName2 = safe(hostShortName(), 'protein');
    const partName = safe(partnerName(), 'partner');
    dl(hostName2 + '.pdb', toPDB(state.atoms.filter((a) => a.chain === hostChain)), t('dlHostPdb', hostName2));
    if (pr) dl(partName + '.pdb', toPDB(pr.atoms), t('dlPartnerPdb', partName));

    // the residues to hand over as restraints, from whatever is on screen
    const act = activeResidues();
    if (act.host.length) {
      const b = el('button', 'ghost sm', t('copyRestraints'));
      b.onclick = () => {
        const txt = t('restraintHost', hostName2) + '\n' + act.host.join(',') + '\n\n' +
                    t('restraintPartner', partName) + '\n' + act.partner.join(',');
        copyText(txt, b);
      };
      row.appendChild(b);
    }
    box.appendChild(row);
    if (act.host.length) {
      box.appendChild(el('p', 'muted small',
        t('restraintSummary', act.host.length, act.partner.length)));
    }

    const links = el('p', 'small');
    links.innerHTML =
      '<a href="https://wenmr.science.uu.nl/haddock2.4/" target="_blank" rel="noopener">HADDOCK 2.4</a>' +
      ' <span class="muted">' + t('haddockNote') + '</span><br>' +
      '<a href="https://cluspro.bu.edu/" target="_blank" rel="noopener">ClusPro</a>' +
      ' <span class="muted">' + t('clusproNote') + '</span><br>' +
      '<a href="https://alphafoldserver.com/" target="_blank" rel="noopener">AlphaFold Server</a>' +
      ' <span class="muted">' + t('afServerNote') + '</span>';
    box.appendChild(links);
  }

  // Which residues to offer as restraints: the interface of the arrangement on
  // screen if there is one, else the patches that were named.
  function activeResidues() {
    const m = (state.partner && state.partner.dock) || null;
    if (m && m.share) {
      const host = [], partner = [];
      for (const x of m.share.slice(0, 40)) (x.side === 'A' ? host : partner).push(x.r.resi);
      return { host: [...new Set(host)].sort((a, b) => a - b),
               partner: [...new Set(partner)].sort((a, b) => a - b) };
    }
    const hr = $('dkHostA') && parseInt($('dkHostA').value, 10);
    const hr2 = $('dkHostB') && parseInt($('dkHostB').value, 10);
    const pa = $('dkPartA') && parseInt($('dkPartA').value, 10);
    const pb = $('dkPartB') && parseInt($('dkPartB').value, 10);
    const span = (a, b) => {
      if (!isFinite(a) || !isFinite(b)) return [];
      const out = [];
      for (let i = Math.min(a, b); i <= Math.max(a, b); i++) out.push(i);
      return out;
    };
    return { host: span(hr, hr2), partner: span(pa, pb) };
  }

  function copyText(txt, btn) {
    const done = () => {
      const was = btn.textContent;
      btn.textContent = t('copied');
      setTimeout(() => { btn.textContent = was; }, 1500);
    };
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(txt).then(done, () => fallback());
    } else fallback();
    function fallback() {
      const ta = document.createElement('textarea');
      ta.value = txt; document.body.appendChild(ta); ta.select();
      try { document.execCommand('copy'); done(); } catch (_) { }
      ta.remove();
    }
  }

  function render() {
    const box = $('bnBody'); if (!box) return;
    box.innerHTML = '';
    if (!state.atoms) { box.appendChild(el('p', 'muted small', t('bindNoStructure'))); return; }
    chainBoxes();
    if (state.bindPending) {
      const q = state.bindPending; state.bindPending = null;
      const ids = [...state.chains.keys()];
      if (q.a && ids.indexOf(q.a) >= 0) $('bnA').value = q.a;
      if (q.b && ids.indexOf(q.b) >= 0) $('bnB').value = q.b;
    }
    const multi = state.chains.size > 1;
    $('bnControls').hidden = !multi;
    if (!multi) { renderSingle(box); renderDockPanel(box); return; }
    box.appendChild(el('p', 'muted small', t('bindHint')));
    renderDockPanel(box);
  }

  // One chain only: nothing to measure, so show where binding is annotated and
  // offer to go and find a real complex.
  function renderSingle(box) {
    box.appendChild(el('p', 'warn', t('bindOneChain')));
    const feats = ((state.annot && state.annot.features) || []).filter((f) =>
      (f.type === 'Binding site') ||
      (f.type === 'Region' && /bind|receptor|interact/i.test(f.desc || '')));
    if (feats.length) {
      box.appendChild(el('h3', null, t('bindAnnotated')));
      box.appendChild(el('p', 'muted small', t('bindAnnotatedHelp')));
      const tb = el('table', 'data');
      tb.innerHTML = '<tr><th>' + t('positions') + '</th><th>' + t('whatItIs') + '</th></tr>';
      for (const f of feats) {
        const tr = el('tr', 'click');
        tr.innerHTML = '<td>' + f.start + (f.end !== f.start ? '–' + f.end : '') + '</td>' +
          '<td>' + (f.desc || f.type) + '</td>';
        tr.onclick = () => { try { zoomToRange(f.start, f.end); } catch (_) { } };
        tb.appendChild(tr);
      }
      box.appendChild(tb);
      box.appendChild(el('p', 'note', t('bindNumberingNote')));
    } else {
      box.appendChild(el('p', 'muted small', t('bindNoAnnot')));
    }
    box.appendChild(el('h3', null, t('bindFindComplex')));
    box.appendChild(el('p', 'muted small', t('bindFindHelp')));
    $('bnFind').hidden = false;
  }

  async function findWith(qs) {
    const out = $('bnFound');
    const acc = state.meta && state.meta.accession;
    out.innerHTML = '';
    if (!acc) { out.appendChild(el('p', 'muted small', t('bindNoAcc'))); return; }
    busy(true);
    try {
      const partner = await resolveAccession(qs);
      if (!partner) { out.appendChild(el('p', 'warn', t('bindNoPartner', qs))); busy(false); return; }
      const self = await resolveAccession(acc);
      const ids = await findComplexes((self && self.acc) || acc, partner.acc);
      const head = el('p', 'small');
      head.innerHTML = t('bindSearched', (self && self.label) || acc, partner.label + ' (' + partner.acc + ')');
      out.appendChild(head);
      if (!ids.length) {
        out.appendChild(el('p', 'warn', t('bindNoComplex')));
        out.appendChild(el('p', 'note', t('bindNoComplexNote')));
      } else {
        const note = el('p', 'small', t('bindSorting', ids.length));
        out.appendChild(note);
        const look = ids.slice(0, 10);
        const groups = { complex: [], fusion: [], unclear: [] };
        for (const id of look) {
          try { const c = await classifyEntry(id, (self && self.acc) || acc, partner.acc); groups[c.kind].push(c); }
          catch (_) { groups.unclear.push({ id: id, title: '', kind: 'unclear' }); }
        }
        note.textContent = t('bindFoundN', ids.length) +
          (ids.length > look.length ? ' ' + t('bindFirstN', look.length) : '');

        const section = (kind, head, help, onPick) => {
          const list = groups[kind];
          if (!list.length) return;
          out.appendChild(el('h3', null, head));
          out.appendChild(el('p', 'muted small', help));
          const tb = el('table', 'data');
          for (const c of list) {
            const tr = el('tr', 'click');
            tr.innerHTML = '<td><b>' + c.id + '</b>' +
              (c.chainA && c.chainB ? ' <span class="muted small">' + c.chainA + ' / ' + c.chainB + '</span>' : '') +
              '<br><span class="muted small">' + (c.title || c.fusionName || '') + '</span></td>';
            tr.onclick = () => onPick(c);
            tb.appendChild(tr);
          }
          out.appendChild(tb);
        };
        section('complex', t('bindGrpComplex'), t('bindGrpComplexHelp'), (c) => {
          state.bindPending = { a: c.chainA, b: c.chainB };
          $('q').value = c.id; loadPDBID(c.id);
        });
        section('fusion', t('bindGrpFusion'), t('bindGrpFusionHelp'), (c) => {
          $('q').value = c.id; loadPDBID(c.id); selectTab('fuse');
        });
        section('unclear', t('bindGrpUnclear'), t('bindGrpUnclearHelp'), (c) => {
          $('q').value = c.id; loadPDBID(c.id);
        });
      }
      out.appendChild(el('p', 'note', t('bindSearchSource')));
    } catch (e) {
      out.appendChild(el('p', 'warn', t('accessError', e.message)));
    }
    busy(false);
  }

  function compute() {
    if (!state.atoms || state.chains.size < 2) return;
    const A = new Set([$('bnA').value]), B = new Set([$('bnB').value]);
    if ($('bnA').value === $('bnB').value) { banner(t('bindSameChain'), true); return; }
    busy(true);
    setTimeout(() => {
      const box = $('bnBody');
      try {
        const m = measure(state.res, A, B);
        if (!m) { box.innerHTML = ''; box.appendChild(el('p', 'warn', t('bindNoIface'))); busy(false); return; }
        const key = m.chainsA + '|' + m.chainsB;
        const nMut = state.muts ? state.muts.size : 0;
        if (nMut === 0) state.bindBase = { key: key, m: m };          // the unmutated state is the baseline
        const base = (state.bindBase && state.bindBase.key === key) ? state.bindBase.m : null;
        draw(box, m, (nMut > 0 ? base : null), nMut);
      } catch (e) {
        box.innerHTML = '';
        box.appendChild(el('p', 'warn', String(e.message)));
      }
      busy(false);
    }, 10);
  }

  function draw(box, m, base, nMut) {
    box.innerHTML = '';
    const head = el('p', 'small');
    head.innerHTML = '<b>' + t('bindBetween', m.chainsA, m.chainsB) + '</b>';
    box.appendChild(head);

    const tb = el('table', 'kv');
    const add = (k, v) => { const tr = el('tr'); const a = el('td'); a.innerHTML = k; tr.appendChild(a); const b2 = el('td'); b2.innerHTML = v; tr.appendChild(b2); tb.appendChild(tr); };
    const cmp = (now, was, better) => base ? ' ' + deltaPill(now, was, better) : '';
    add(term('bsa', t('bsaLbl')), fmt0(m.bsa) + ' Å²' + cmp(m.bsa, base ? base.bsa : 0, true));
    add(t('ifaceResidues'), m.nIface + cmp(m.nIface, base ? base.nIface : 0, true));
    add(t('saltBridges'), m.saltPairs.size + cmp(m.saltPairs.size, base ? base.saltPairs.size : 0, true));
    add(t('polarContacts'), m.polarPairs.size + cmp(m.polarPairs.size, base ? base.polarPairs.size : 0, true));
    add(t('apolarContacts'), m.apolar.length);
    add(t('ifaceClashes'), m.clashPairs.size + cmp(m.clashPairs.size, base ? base.clashPairs.size : 0, false));
    box.appendChild(tb);
    contactToggle(box, m);

    if (base) {
      const lostS = [...base.saltPairs.keys()].filter((x) => !m.saltPairs.has(x));
      const gotS = [...m.saltPairs.keys()].filter((x) => !base.saltPairs.has(x));
      const lostP = [...base.polarPairs.keys()].filter((x) => !m.polarPairs.has(x));
      const newC = [...m.clashPairs.keys()].filter((x) => !base.clashPairs.has(x));
      const name = (k) => m.saltPairs.get(k) || m.polarPairs.get(k) || m.clashPairs.get(k) ||
        base.saltPairs.get(k) || base.polarPairs.get(k) || base.clashPairs.get(k) || k;
      const p = el('div');
      p.appendChild(el('h3', null, t('bindChange', nMut)));
      const lines = [];
      const pretty = name;
      if (lostS.length) lines.push('<span class="pill bad">−</span> ' + t('lostSalt') + ': ' + lostS.map(pretty).join(', '));
      if (gotS.length) lines.push('<span class="pill good">+</span> ' + t('gainedSalt') + ': ' + gotS.map(pretty).join(', '));
      if (lostP.length) lines.push('<span class="pill bad">−</span> ' + t('lostPolar', lostP.length));
      if (newC.length) lines.push('<span class="pill bad">!</span> ' + t('newClash') + ': ' + newC.slice(0, 6).map(pretty).join(', '));
      // The contact lists can be unchanged while the buried area moves a long
      // way, so say which of the two happened rather than "no change".
      const dB = m.bsa - base.bsa, pct = base.bsa ? Math.abs(100 * dB / base.bsa) : 0;
      if (!lines.length) {
        if (Math.abs(dB) >= 20) {
          lines.push('<span class="pill ' + (dB < 0 ? 'bad' : 'good') + '">' +
            (dB > 0 ? '+' : '') + fmt0(dB) + ' Å²</span> ' + t('bindAreaOnly', pct.toFixed(0)));
        } else {
          lines.push(t('bindNoChange'));
        }
      } else if (Math.abs(dB) >= 20) {
        lines.unshift('<span class="pill ' + (dB < 0 ? 'bad' : 'good') + '">' +
          (dB > 0 ? '+' : '') + fmt0(dB) + ' Å²</span> ' + t('bindAreaAlso', pct.toFixed(0)));
      }
      const ul = el('p', 'small');
      ul.innerHTML = lines.join('<br>');
      p.appendChild(ul);
      p.appendChild(el('p', 'note', t('bindDeltaNote')));
      box.appendChild(p);
    }

    box.appendChild(el('h3', null, t('bindHolders')));
    box.appendChild(el('p', 'muted small', t('bindHoldersHelp')));
    const tb2 = el('table', 'data');
    tb2.innerHTML = '<tr><th>' + t('residue') + '</th><th>' + t('side') + '</th><th>' + t('buriedHere') + '</th></tr>';
    for (const x of m.share.slice(0, 12)) {
      const tr = el('tr', 'click');
      tr.innerHTML = '<td>' + resLabel(x.r) + '</td><td>' + (x.side === 'A' ? m.chainsA : m.chainsB) + '</td><td>' + fmt0(x.d) + ' Å²</td>';
      tr.onclick = () => { clearSelection(); focusResidue(x.r.key); };
      tb2.appendChild(tr);
    }
    box.appendChild(tb2);
    box.appendChild(el('p', 'note', t('bindNote')));
  }

  return {
    measure: measure,
    findComplexes: findComplexes, classifyEntry: classifyEntry,
    resolveAccession: resolveAccession,
    render: render, compute: compute, findWith: findWith, dock: dock, runDock: runDock,
    scanSites: scanSites, runScan: runScan,
    drawContacts: drawContacts, clearContacts: clearContacts
  };
})();
