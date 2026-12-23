'use strict';
  /* ----------------------------------------------------------- interfaces */
  function renderIface() {
    const b = $('ifaceBody'); b.innerHTML = '';
    if (!state.chains) { b.appendChild(el('p', 'muted', t('ifaceEmptyNoStruct'))); return; }
    if (state.chains.size < 2) { b.appendChild(el('p', 'muted', t('singleChain'))); return; }
    const byChain = new Map();
    for (const [, h] of state.iface) {
      if (!byChain.has(h.res.chain)) byChain.set(h.res.chain, []);
      byChain.get(h.res.chain).push(h);
    }
    const ii = el('p', 'small muted'); ii.innerHTML = term('interface', t('ifaceIntro')); b.appendChild(ii);

    /* Picking residues off this list used to pile them up with no way back:
       every tap added one more and nothing took them off again. */
    const bar = el('div', 'row wrap gap');
    const clr = el('button', 'ghost sm', t('clearSel'));
    clr.onclick = () => { clearSelection(); renderIface(); };
    bar.appendChild(clr);
    const all = el('button', 'ghost sm', t('selectAllIface'));
    all.onclick = () => {
      clearSelection();
      for (const [, h] of state.iface) state.sel.push(h.res.key);
      state.focus = state.sel[0] || null;
      afterSelectionChange(state.focus);
      renderIface();
    };
    bar.appendChild(all);
    const again = el('button', 'ghost sm', t('recalcIface'));
    again.onclick = () => {
      state.iface = P.interfaceResidues(state.atoms.filter((a) => !a.het), state.grid, 5.0);
      renderIface();
      banner(t('ifaceRecalculated'));
    };
    bar.appendChild(again);
    if (state.sel && state.sel.length) bar.appendChild(el('span', 'muted small', t('nSelected', state.sel.length)));
    b.appendChild(bar);

    /* Two chains make two sides of one interface, and each side is a
       different set of residues. When the chains are copies of each other the
       two lists are mirror images, so the second is folded away rather than
       repeated. */
    const ids = [...byChain.keys()];
    const same = ids.length === 2 && sameSequence(ids[0], ids[1]);
    ids.forEach((cid, i) => {
      const list = byChain.get(cid);
      const head = el('h3', null, t('chainResidues', moleculeName(cid, true), list.length));
      b.appendChild(head);
      if (same && i === 1) {
        const note = el('p', 'muted small', t('mirrorSide', moleculeName(ids[0], true)));
        b.appendChild(note);
      }
      list.sort((a, c) => a.res.resi - c.res.resi);
      const tt = el('table', 'data');
      if (same && i === 1) tt.hidden = true;
      tt.innerHTML = '<tr><th>' + t('residue') + '</th><th>' + t('nearest') + '</th><th>' + t('contacts') + '</th></tr>';
      for (const h of list) {
        const on = state.sel && state.sel.indexOf(h.res.key) >= 0;
        const tr = el('tr', 'click' + (on ? ' on' : ''));
        tr.innerHTML = '<td>' + h.res.resn + ' ' + h.res.resi + '</td><td>' + fmt(h.minD, 2) + ' Å</td><td>' + h.partners.size + '</td>';
        // a tap adds, a second tap on the same row takes it off again
        tr.onclick = () => { toggleResidue(h.res.key); renderIface(); };
        tt.appendChild(tr);
      }
      b.appendChild(tt);
      if (same && i === 1) {
        const show = el('button', 'ghost sm', t('showAnyway'));
        show.onclick = () => { tt.hidden = !tt.hidden; show.textContent = tt.hidden ? t('showAnyway') : t('hideAgain'); };
        b.appendChild(show);
      }
    });
  }

  // Do two chains carry the same sequence? Then they are copies and their
  // interface lists mirror each other.
  function sameSequence(a, b2) {
    const seq = (cid) => (state.chains.get(cid) || []).filter((r) => r.isAA)
      .map((r) => P.AA3to1[r.resn] || 'X').join('');
    const sa = seq(a), sb = seq(b2);
    return sa.length > 10 && sa === sb;
  }

  /* ------------------------------------------- cleavage-site accessibility */
  function setupLinker() {
    const sel = $('lkChain'); sel.innerHTML = '';
    if (state.chains) {
      for (const [cid, list] of state.chains) {
        const aa = list.filter((r) => r.isAA);
        if (!aa.length) continue;
        const o = el('option', null, cid + '  (' + aa[0].resi + '–' + aa[aa.length - 1].resi + ')');
        o.value = cid; sel.appendChild(o);
      }
      const first = [...state.chains.values()][0].filter((r) => r.isAA);
      if (first.length) { $('lkFrom').value = first[0].resi; $('lkTo').value = Math.min(first[first.length - 1].resi, first[0].resi + 7); }
    }
    const ps = $('lkPreset');
    if (!ps.options.length || ps.dataset.lang !== LANG) {
      ps.innerHTML = ''; ps.dataset.lang = LANG;
      const o0 = el('option', null, t('ownSequence')); o0.value = ''; ps.appendChild(o0);
      for (const L of window.LINKER_LIBRARY) {
        const o = el('option', null, (L[LANG] || L.en) + '  ·  ' + L.seq.length + ' aa');
        o.value = L.id; ps.appendChild(o);
      }
    }
    $('linkBody').innerHTML = '';
    renderLinkerProps(); renderFusion();
  }

  const AA1 = 'ACDEFGHIKLMNPQRSTVWY';
  function cleanSeq(x) { return (x || '').toUpperCase().replace(/[^A-Z]/g, '').split('').filter((c) => AA1.indexOf(c) >= 0).join(''); }

  // Dimensions of a linker. Extended length uses 3.5 Å per residue; the
  // random-coil size uses Rg = 2.54·N^0.522 Å (Kohn et al. 2004) with
  // end-to-end ≈ √6·Rg; a helix rises 1.5 Å per residue.
  function linkerGeometry(seq) {
    const n = seq.length;
    if (!n) return null;
    const frac = (set) => seq.split('').filter((c) => set.indexOf(c) >= 0).length / n;
    const gs = frac('GS'), pro = frac('P');
    const helical = /(EAAAK){2,}/.test(seq);
    const kind = helical || pro > 0.25 ? 'rigid' : (gs > 0.5 ? 'flex' : 'mid');
    const rg = 2.54 * Math.pow(n, 0.522);
    return {
      n: n, gs: gs, pro: pro, kind: kind,
      extended: 3.5 * n, helix: 1.5 * n, rg: rg, ree: Math.sqrt(6) * rg,
      charge: seq.split('').reduce((a, c) => a + ('DE'.indexOf(c) >= 0 ? -1 : 'KR'.indexOf(c) >= 0 ? 1 : 0), 0),
      reach: (helical || pro > 0.25) ? 1.5 * n : Math.sqrt(6) * rg,
      maxReach: 3.5 * n
    };
  }

  function currentLinkerSeq() { return cleanSeq($('lkSeq').value); }

  function renderLinkerProps() {
    const box = $('lkProps'); box.innerHTML = '';
    const seq = currentLinkerSeq();
    const g = linkerGeometry(seq);
    if (!g) { box.appendChild(el('p', 'muted small', t('noLinkerSeq'))); renderSpan(); return; }
    const tb = el('table', 'kv');
    const add = (k, v) => { const tr = el('tr'); const kc = el('td'); kc.innerHTML = k; tr.appendChild(kc); const td = el('td'); td.innerHTML = v; tr.appendChild(td); tb.appendChild(tr); };
    add(t('length'), g.n + ' aa');
    add(t('linkerKind'), t(g.kind === 'rigid' ? 'kindRigid' : g.kind === 'flex' ? 'kindFlex' : 'kindMid'));
    add(term('extended', t('maxExtended')), fmt(g.extended, 0) + ' Å');
    if (g.kind === 'rigid') add(term('helixrise', t('helixLength')), fmt(g.helix, 0) + ' Å');
    else add(term('coil', t('typicalEnd')), fmt(g.ree, 0) + ' Å');
    add(t('glySer'), Math.round(g.gs * 100) + '%  ·  Pro ' + Math.round(g.pro * 100) + '%');
    add(t('netCharge'), (g.charge > 0 ? '+' : '') + g.charge);
    box.appendChild(tb);

    // which protease sites the sequence itself carries
    const hits = (window.PROTEASES || []).filter((pr) => pr.re && pr.re.test(seq));
    const p2 = el('p', 'small');
    p2.innerHTML = hits.length
      ? t('motifsFound') + ': <b>' + hits.map((h) => (h[LANG] || h.en)[0]).join(', ') + '</b>'
      : '<span class="muted">' + t('noMotifs') + '</span>';
    box.appendChild(p2);
    renderSpan(); renderFusion();
  }

  function renderSpan() {
    const box = $('lkSpan'); box.innerHTML = '';
    const g = linkerGeometry(currentLinkerSeq());
    if (state.sel.length < 2) { box.appendChild(el('p', 'muted small', t('pickTwoResidues'))); return; }
    const a = state.res.map.get(state.sel[state.sel.length - 2]);
    const b = state.res.map.get(state.sel[state.sel.length - 1]);
    if (!a || !b || !a.atoms.CA || !b.atoms.CA) { box.appendChild(el('p', 'muted small', t('pickTwoResidues'))); return; }
    const d = P.dist(a.atoms.CA, b.atoms.CA);
    const p = el('p', 'small');
    let line = t('betweenRes', a.resn + a.resi + (state.chains.size > 1 ? ' ' + a.chain : ''),
      b.resn + b.resi + (state.chains.size > 1 ? ' ' + b.chain : ''), fmt(d, 1));
    if (g) {
      let verd, cls;
      if (d > g.reach) { cls = 'bad'; verd = t('tooShort', Math.ceil(d / 3.5)); }
      else if (d > 0.8 * g.reach) { cls = ''; verd = t('taut'); }
      else { cls = 'good'; verd = t('spansWell'); }
      line += ' <span class="pill ' + cls + '">' + verd + '</span>';
    }
    p.innerHTML = line;
    box.appendChild(p);
  }


  // Show the chosen stretch before any number is computed, so you can see
  // whether it is a sensible place to cut or to insert something.
  function showRange(zoom) {
    if (!state.chains) return;
    const cid = $('lkChain').value;
    const a = parseInt($('lkFrom').value, 10), z = parseInt($('lkTo').value, 10);
    if (!isFinite(a) || !isFinite(z) || z < a) { state.rangeHi = null; applyStyle(); return; }
    state.rangeHi = { chain: cid, from: a, to: z };
    applyStyle();
    if (zoom !== false && state.viewer) {
      const rr = (state.chains.get(cid) || []).filter((r) => r.isAA && r.resi >= a && r.resi <= z);
      if (rr.length) { state.viewer.zoomTo({ chain: cid, resi: rr.map((r) => r.resi) }); state.viewer.render(); }
    }
  }

  /* ----------------------------------------------------------- fusion fit */
  const QUICK_PARTNERS = [
    { local: 'adk', key: 'qLocal' },
    { q: 'P42212', key: 'qGFP' }, { q: 'P06956', key: 'qCre' },
    { q: 'Q99ZW2', key: 'qCas9' }, { q: 'P01308', key: 'qInsulin' }
  ];

  async function fetchStructureText(q) {
    q = (q || '').trim();
    if (PDB_RE.test(q)) return { text: await NET.text('https://files.rcsb.org/download/' + q.toUpperCase() + '.pdb'), label: q.toUpperCase() };
    let acc = q, label = q;
    if (!ACC_RE.test(q)) {
      const d = await NET.json('https://rest.uniprot.org/uniprotkb/search?query=' +
        encodeURIComponent(q + ' AND reviewed:true') +
        '&fields=accession,protein_name,gene_names,organism_name,length&size=60&format=json');
      let hits = (d.results || []).map((r) => ({
        acc: r.primaryAccession,
        name: (((r.proteinDescription || {}).recommendedName || {}).fullName || {}).value || r.primaryAccession,
        gene: ((r.genes || [])[0] || {}).geneName ? r.genes[0].geneName.value : '',
        org: (r.organism || {}).scientificName || '', len: (r.sequence || {}).length
      }));
      if (!hits.length) throw new Error(t('noResults', q));
      hits = rankHits(hits, q);
      acc = hits[0].acc; label = (hits[0].gene || acc) + ' — ' + hits[0].name;
    }
    let url = 'https://alphafold.ebi.ac.uk/files/AF-' + acc.toUpperCase() + '-F1-model_v4.pdb';
    try {
      const d = await NET.json('https://alphafold.ebi.ac.uk/api/prediction/' + acc.toUpperCase());
      const e = Array.isArray(d) ? d[0] : d;
      if (e && (e.pdbUrl || e.cifUrl)) { url = e.pdbUrl || e.cifUrl; if (e.uniprotDescription) label = e.uniprotDescription; }
    } catch (_) { }
    return { text: await NET.text(url), label: label, acc: acc.toUpperCase() };
  }

  /* A protein's full name does not fit anywhere it has to sit beside
     something else. "Apolipoprotein E" cut to ten characters reads
     "Apolipopro"; the gene symbol in the label reads APOE. */
  // What to call the structure on screen: its gene symbol where one is known,
  // else its accession.
  function hostShortName() {
    const ids = state.chains ? [...state.chains.keys()] : [];
    const names = [...new Set(ids.map((c) => moleculeName(c, false)))].filter((x) => x && ids.indexOf(x) < 0);
    if (names.length === 1 && names[0] !== ids[0]) return names[0];
    if (state.annot && state.annot.gene) return state.annot.gene;
    return (state.meta && state.meta.accession) || t('loadedStructure');
  }

  function shortName(label, acc) {
    const l = String(label || '').trim();
    if (!l) return acc || '';
    const gene = /\(([A-Z0-9][A-Z0-9-]{1,9})\)/.exec(l);        // "... (APOE)"
    if (gene) return gene[1];
    const dash = l.split(/\s+[—–-]\s+/)[0].trim();
    if (dash && dash.length <= 14) return dash;
    const first = dash.split(/\s+/)[0];
    return first.length <= 14 ? first : (acc || first.slice(0, 12));
  }

  function setPartnerFromText(text, label, acc, local) {
    const atoms = P.parseStructure(text);
    if (!atoms.length) throw new Error(t('noAtoms'));
    const res = P.buildResidues(atoms);
    const chains = P.chainsOf(res);
    const aa = res.order.filter((r) => r.isAA);
    state.partner = {
      atoms: atoms, res: res, chains: chains, label: label, acc: acc,
      short: shortName(label, acc), local: local || null,
      first: aa.length ? aa[0].resi : 1, last: aa.length ? aa[aa.length - 1].resi : 1,
      n: aa.length, pose: null, resKey: null
    };
    $('fuRes').value = state.partner.first;
    renderSeq(); renderFusion();
    // the binding tab is built from the partner, so it has to be rebuilt when
    // one arrives; it used to wait until the tab was left and come back
    if (typeof BINDING !== 'undefined') { try { BINDING.render(); } catch (_) { } }
    if (typeof SESSION !== 'undefined') SESSION.mark();
  }

  async function loadLocalPartner(name) {
    busy(true);
    try {
      const txt = (window.DEMO_FILES && window.DEMO_FILES[name]) || await NET.text('demo/' + name + '.pdb');
      setPartnerFromText(txt, t(name === 'adk' ? 'demoAdk' : 'demo1hvr'), null, name);
      banner('');
    } catch (e) { banner(t('demoFailed', e.message), true); }
    busy(false);
  }

  async function loadPartner(q) {
    busy(true); banner(t('fetchingPartner', q));
    try {
      const got = await fetchStructureText(q);
      setPartnerFromText(got.text, got.label, got.acc);
      banner('');
    } catch (e) {
      if (/HTTP 404/.test(e.message || '')) banner(t('noAfModel', q), true); else netError(e);
    }
    busy(false);
  }

  function clearPartner() {
    if (state.viewer) {
      if (state.partnerModel) { try { state.viewer.removeModel(state.partnerModel); } catch (_) { } state.partnerModel = null; }
      if (state.viewer.removeAllShapes) state.viewer.removeAllShapes();
      state.viewer.render();
    }
    state.partner = null;
    renderSeq(); renderFusion();
  }

  // Draw the placed partner and the linker path. Called again after any edit
  // that rebuilds the host model.
  /* Anything drawn for the previous structure has to go when a new one comes
     in. The partner model was being removed but the linker curve was not, so
     it hung in space over the new protein until Remove was pressed. */
  function clearPartnerDrawing() {
    const v = state.viewer; if (!v) return;
    if (state.partnerModel) { try { v.removeModel(state.partnerModel); } catch (_) { } }
    state.partnerModel = null;
    if (v.removeAllShapes) { try { v.removeAllShapes(); } catch (_) { } }
    state.contactShapes = [];
    try { v.render(); } catch (_) { }
  }

  function drawPartner() {
    const pr = state.partner;
    if (!pr || !pr.pose || !state.viewer) return;
    const v = state.viewer;
    if (state.partnerModel) { try { v.removeModel(state.partnerModel); } catch (_) { } }
    if (v.removeAllShapes) v.removeAllShapes();
    const used = new Set([...state.chains.keys()]);
    const out = partnerPDB(pr, pr.pose, used);
    state.partnerModel = v.addModel(out.text, 'pdb');
    for (const c of out.chains) v.setStyle({ model: state.partnerModel, chain: c }, { cartoon: { color: '#8d6e63' } });
    const geo = linkerGeometry(currentLinkerSeq());
    const target = geo ? geo.reach : P.dist(pr.pose.anchorHost, pr.pose.anchorPartner);
    // drawn as the kind of chain it is: a rigid one as the helix it forms, a
    // flexible one meandering, because at a glance they should not look alike
    const pts = linkerPath(pr.pose.anchorHost, pr.pose.anchorPartner, pr.pose.normal,
                           target, 48, geo ? geo.kind : 'flex');
    try {
      // a flexible chain is drawn thinner than a rigid helix, so the two read
      // differently even before you look at the shape
      const geoKind = geo ? geo.kind : 'flex';
      const rad = geoKind === 'rigid' ? 0.55 : 0.35;
      if (v.addCurve) v.addCurve({ points: pts, radius: rad, color: '#00b894', fromCap: 2, toCap: 2 });
      else for (let i = 1; i < pts.length; i++)
        v.addCylinder({ start: pts[i - 1], end: pts[i], radius: rad, color: '#00b894' });
    } catch (_) { }
    // Frame the whole assembly. The camera was left wherever the chosen
    // residue had put it, which on a close zoom meant the partner and the
    // linker that were just placed were off screen.
    try { v.zoomTo(); } catch (_) { }
    v.render();
  }

  function placeFusion() {
    const pr = state.partner;
    const host = state.focus ? state.res.map.get(state.focus) : null;
    if (!pr || !host) return;
    const pres = [...pr.res.map.values()].find((r) => r.isAA && r.resi === parseInt($('fuRes').value, 10));
    if (!pres) { banner(t('badPartnerResidue'), true); return; }
    busy(true);
    setTimeout(() => {
      try {
        const hostCA = state.atoms.filter((a) => a.name === 'CA');
        const gridCA = new P.Grid(hostCA, 6.0);
        // leave from the peptide bond the linker is spliced into, not the side chain
        const hj = junctionOf(hostContext(), host, state.fuWhere);
        const pj = junctionOf(partnerContext(), pres, state.fuPartnerWhere);
        const pose = placePartner(state.atoms, gridCA, host, pr, pres, {
          spins: 12,
          hostJunction: junctionAnchor(hj.a, hj.b, state.atoms.map((a) => a.xyz)),
          partnerJunction: junctionAnchor(pj.a, pj.b, pr.atoms.map((a) => a.xyz))
        });
        if (!pose) { banner(t('placeFailed'), true); busy(false); return; }
        pr.pose = pose; pr.resKey = pres.key; pr.hostKey = host.key;
        pr.hostJ = hj; pr.partnerJ = pj;
        pr.gap = P.dist(pose.anchorHost, pose.anchorPartner);
        drawPartner();
        if (typeof SESSION !== 'undefined') SESSION.mark();
        state.viewer.zoomTo(); state.viewer.render();
        renderFusion();
      } catch (e) { banner(t('placeFailed') + ' ' + e.message, true); }
      busy(false);
    }, 10);
  }

  // Context for scoring: whichever molecule the residue belongs to.
  function hostContext() {
    return { grid: state.grid, ss: state.ss, chains: state.chains, isAF: state.isAF, res: state.res };
  }
  function partnerContext() {
    const pr = state.partner; if (!pr) return null;
    if (!pr.ctx) {
      const grid = new P.Grid(pr.atoms, 5.0);
      const ss = new Map();
      for (const [, list] of pr.chains) for (const [k, v] of P.secondaryStructure(list)) ss.set(k, v);
      const aa = pr.res.order.filter((r) => r.isAA);
      const mb = aa.reduce((a, r) => a + r.bmean, 0) / Math.max(1, aa.length);
      pr.ctx = { grid: grid, ss: ss, chains: pr.chains, res: pr.res,
                 isAF: mb > 45 && mb <= 100 && pr.atoms.every((a) => a.b <= 100) };
    }
    return pr.ctx;
  }

  function burialIn(r, ctx) {
    const side = P.sidechainAtomNames(r.resn);
    const sasa = P.atomSASA(r.list, ctx.grid, 1.4);
    const max = P.MAXASA[r.resn];
    return {
      total: sasa.total, rel: max ? sasa.total / max : null,
      bb: sasa.per.filter((x) => ['N', 'CA', 'C', 'O'].indexOf(x.atom.name) >= 0).reduce((a, x) => a + x.area, 0)
    };
  }

  /* A fusion does not hang the partner off a side chain. It cuts the backbone
     between two residues and splices the linker into that peptide bond, so
     what gets scored is the junction, not one residue. `where` says which bond
     the chosen residue names: 'after' is the bond between it and the next
     residue, 'before' the bond behind it. */
  function junctionOf(ctx, r, where) {
    const chain = (ctx.chains.get(r.chain) || []).filter((x) => x.isAA);
    const i = chain.indexOf(r);
    if (i < 0) return { a: r, b: null, where: where || 'after' };
    return (where === 'before')
      ? { a: i > 0 ? chain[i - 1] : null, b: r, where: 'before' }
      : { a: r, b: i < chain.length - 1 ? chain[i + 1] : null, where: 'after' };
  }
  function junctionLabel(j, many) {
    const nm = (r) => r.resn + r.resi + (many ? ' ' + r.chain : '');
    if (j.a && j.b) return nm(j.a) + '–' + nm(j.b);
    return j.a ? nm(j.a) + '–' + t('cTerm') : t('nTerm') + '–' + nm(j.b);
  }
  // The four backbone atoms the linker is spliced between.
  function junctionAtoms(j) {
    const out = [];
    if (j.a) for (const n of ['C', 'O']) { const at = j.a.list.find((x) => x.name === n); if (at) out.push(at); }
    if (j.b) for (const n of ['N', 'CA']) { const at = j.b.list.find((x) => x.name === n); if (at) out.push(at); }
    return out;
  }
  function junctionPair(j) { return [j.a, j.b].filter(Boolean); }

  /* R is the radius of what will hang off this junction; gap, when known, is
     the measured distance the linker must cover.

     The backbone threshold here was measured rather than guessed. Over 403
     junctions of adenylate kinase and HIV protease, water-probe accessibility
     of C(i), O(i), N(i+1), CA(i+1) tracks residue exposure at r = +0.60 and
     runs about 21 Å² at exposed junctions against 0 Å² at buried ones (90th
     percentile 2.6 Å²), so 20 Å² is taken as fully open. A protein-sized probe
     on those same four atoms says almost nothing — its median is 0 Å² even
     where the residues are exposed — so the room term keeps using the whole
     residues, where it was calibrated against relative SASA at r = +0.89. */
  function junctionScore(j, ctx, R, geo, gap) {
    const pair = junctionPair(j);
    if (!pair.length) return null;
    const rels = pair.map((r) => burialIn(r, ctx).rel).filter((x) => x != null);
    const relMean = rels.length ? rels.reduce((a, b) => a + b, 0) / rels.length : 0;
    const exposure = Math.min(1, relMean / 0.35);

    const bbOpen = P.atomSASA(junctionAtoms(j), ctx.grid, 1.4).total;
    const bbTerm = Math.min(1, bbOpen / 20);

    const chain = (ctx.chains.get(pair[0].chain) || []).filter((x) => x.isAA);
    const lo = Math.min.apply(null, pair.map((r) => r.resi));
    const hi = Math.max.apply(null, pair.map((r) => r.resi));
    const near = chain.filter((x) => x.resi >= lo - 3 && x.resi <= hi + 3);
    const loop = near.filter((x) => (ctx.ss.get(x.key) || 'C') === 'C').length / Math.max(1, near.length);
    let soft = loop;
    const bmean = pair.reduce((a, r) => a + r.bmean, 0) / pair.length;
    if (ctx.isAF) soft = 0.5 * loop + 0.5 * Math.min(1, Math.max(0, (85 - bmean) / 35));

    const fromEnd = chain.length
      ? Math.min(Math.abs(lo - chain[0].resi), Math.abs(chain[chain.length - 1].resi - hi)) : 0;
    const terminal = (!j.a || !j.b) ? 1 : fromEnd <= 5 ? 1 : fromEnd <= 15 ? 0.7 : 0.45;

    const probe = Math.min(R, 12);
    const atoms = pair.reduce((a, r) => a.concat(r.list), []);
    const open = P.atomSASA(atoms, ctx.grid, Math.max(5, probe)).total;
    const room = Math.min(1, open / (probe >= 10 ? 160 : 110));   // two residues, so ~2x the single-residue scale

    const needed = (gap != null) ? gap : (R + 5);
    const span = !geo ? 0 : Math.min(1, geo.reach / Math.max(1, needed));

    const score = 100 * (0.20 * exposure + 0.22 * bbTerm + 0.18 * soft +
      0.12 * terminal + 0.13 * room + 0.15 * span);
    return { R: R, score: score, exposure: exposure, bbOpen: bbOpen, bbTerm: bbTerm, soft: soft,
             terminal: terminal, room: room, span: span, rel: relMean, loop: loop, open: open,
             needed: needed, reach: geo ? geo.reach : 0, fromEnd: fromEnd, placed: gap != null, j: j };
  }
  function fusionScore(j, R, geo, gap) { return junctionScore(j, hostContext(), R, geo, gap); }

  // Rank every residue of a molecule as a place to attach the other one. A
  // cheap neighbour count narrows the field first, because the full measure
  // needs a solvent-accessible surface for each candidate.
  function suggestSites(ctx, R, hidden) {
    const aa = ctx.res.order.filter((r) => r.isAA && !(hidden && hidden.has(r.chain)));
    const coarse = [];
    for (const r of aa) {
      const ca = r.atoms.CA; if (!ca) continue;
      coarse.push({ r: r, n: ctx.grid.near(ca, 10).length, loop: (ctx.ss.get(r.key) || 'C') === 'C' ? 1 : 0 });
    }
    coarse.sort((a, b) => (b.loop - a.loop) || (a.n - b.n));
    const geo = linkerGeometry(currentLinkerSeq());
    const scored = [];
    for (const c of coarse.slice(0, Math.min(70, coarse.length))) {
      const j = junctionOf(ctx, c.r, 'after');
      const f = junctionScore(j, ctx, R, geo, null);
      if (f) scored.push({ r: c.r, j: j, f: f });
    }
    scored.sort((a, b) => b.f.score - a.f.score);
    return scored.slice(0, 10);
  }

  function suggestTable(top, ctx, onPick) {
    const tb = el('table', 'data');
    tb.innerHTML = '<tr><th>' + t('junction') + '</th><th>' + t('secStructure') + '</th><th>' +
      t('bbOpenShort') + '</th><th>' + t('preScore') + '</th></tr>';
    for (const x of top) {
      const tr = el('tr', 'click');
      tr.innerHTML = '<td>' + junctionLabel(x.j, ctx.chains.size > 1) + '</td>' +
        '<td>' + t({ H: 'helix', E: 'sheet', C: 'coil' }[ctx.ss.get(x.r.key) || 'C']) + '</td>' +
        '<td>' + fmt(x.f.bbOpen, 0) + ' Å²</td>' +
        '<td><span class="pill ' + (x.f.score >= 65 ? 'good' : x.f.score >= 40 ? '' : 'bad') + '">' +
        Math.round(x.f.score) + '</span></td>';
      tr.onclick = () => onPick(x.r, x.j);
      tb.appendChild(tr);
    }
    return tb;
  }

  function renderSuggestions() {
    const box = $('fuSuggest');
    if (box.childElementCount) { box.innerHTML = ''; state.suggestOpen = false; return; }   // a toggle
    if (!state.atoms) return;
    state.suggestOpen = true;
    const pr = state.partner;
    busy(true);
    setTimeout(() => {
      try {
        const partnerKDa = pr ? pr.n * 0.11 : 27;
        const hostKDa = state.res.order.filter((r) => r.isAA).length * 0.11;
        box.appendChild(el('h3', null, t('suggestHost', hostShortName())));
        box.appendChild(suggestTable(suggestSites(hostContext(), enzymeRadius(partnerKDa), state.hiddenChains),
          hostContext(), (r) => {
            state.fuWhere = 'after'; if ($('fuWhere')) $('fuWhere').value = 'after';
            clearSelection(); focusResidue(r.key); selectTab('fuse');
          }));
        if (pr) {
          const pctx = partnerContext();
          box.appendChild(el('h3', null, t('suggestPartner', pr.short || pr.label || '')));
          box.appendChild(suggestTable(suggestSites(pctx, enzymeRadius(hostKDa), null), pctx,
            (r) => {
              state.fuPartnerWhere = 'after'; if ($('fuPartnerWhere')) $('fuPartnerWhere').value = 'after';
              $('fuRes').value = r.resi; renderSeq(); renderFusion();
            }));
        }
        box.appendChild(el('p', 'note', t('suggestNote')));
      } catch (e) { box.appendChild(el('p', 'muted small', String(e.message))); }
      busy(false);
    }, 10);
  }

  function renderFusion() {
    const box = $('lkFusion'); if (!box) return;
    box.innerHTML = '';
    const quick = $('fuQuick');
    if (quick && !quick.childElementCount) {
      for (const qp of QUICK_PARTNERS) {
        const c = el('button', 'chip' + (qp.local ? ' local' : ''), t(qp.key));
        c.onclick = () => {
          if (qp.local) { loadLocalPartner(qp.local); return; }
          $('fuSearch').value = qp.q; loadPartner(qp.q);
        };
        quick.appendChild(c);
      }
    }
    const pr = state.partner;
    const info = $('fuInfo'); info.innerHTML = '';
    $('fuControls').hidden = !pr;
    if (!pr) { box.appendChild(el('p', 'muted small', t('noPartnerYet'))); return; }
    const kDa = pr.n * 0.11;
    info.innerHTML = '<p class="small"><b>' + pr.label + '</b><br><span class="muted">' +
      pr.n + ' aa  ·  ~' + Math.round(kDa) + ' kDa  ·  ' + t('residueRange') + ' ' + pr.first + '–' + pr.last + '</span></p>';

    const host = state.focus ? state.res.map.get(state.focus) : null;
    if (!host || !host.isAA) { box.appendChild(el('p', 'muted small', t('pickAttachPoint'))); return; }
    const geo = linkerGeometry(currentLinkerSeq());
    const R = enzymeRadius(kDa);
    const hj = junctionOf(hostContext(), host, state.fuWhere);
    const f = fusionScore(hj, R, geo, pr.gap);
    if (!f) { box.appendChild(el('p', 'muted small', t('pickAttachPoint'))); return; }

    const head = el('p', 'small');
    const cls = f.score >= 65 ? 'good' : f.score >= 40 ? '' : 'bad';
    head.innerHTML = '<span class="pill ' + cls + '">' + Math.round(f.score) + ' / 100</span> ' +
      '<span class="muted small">' + t(f.placed ? 'scorePlaced' : 'scorePre') + '</span><br>' +
      t('atJunction', junctionLabel(hj, state.chains.size > 1));
    box.appendChild(head);
    box.appendChild(el('p', 'note', t('junctionNote')));

    if (pr.gap != null) {
      const g = el('p', 'small');
      const need = Math.ceil(pr.gap / 3.5);
      let verd, vcls;
      if (!geo) { verd = t('pickLinker'); vcls = ''; }
      else if (geo.maxReach < pr.gap) { verd = t('cannotSpan', need); vcls = 'bad'; }
      else if (geo.reach < pr.gap) { verd = t('onlyStretched', need); vcls = ''; }
      else { verd = t('spansWell'); vcls = 'good'; }
      g.innerHTML = t('closestGap', fmt(pr.gap, 1)) + ' <span class="pill ' + vcls + '">' + verd + '</span>';
      box.appendChild(g);
    }

    const tb = el('table', 'kv');
    const add = (k, v) => { const tr = el('tr'); const kc = el('td'); kc.innerHTML = k; tr.appendChild(kc); const td = el('td'); td.innerHTML = v; tr.appendChild(td); tb.appendChild(tr); };
    const bar = (x) => '<span class="pill ' + (x >= 0.66 ? 'good' : x >= 0.4 ? '' : 'bad') + '">' + Math.round(x * 100) + '%</span>';
    add(term('burialstate', t('fExposure')), bar(f.exposure) + ' · ' + (f.rel == null ? '—' : Math.round(f.rel * 100) + '% ' + t('relative')));
    add(t('fBackbone'), bar(f.bbTerm) + ' · ' + fmt(f.bbOpen, 0) + ' / 20 Å²');
    add(term('ss', t('fFlex')), bar(f.soft) + ' · ' + t('loopFraction') + ' ' + Math.round(f.loop * 100) + '%');
    add(t('fTerminal'), bar(f.terminal) + ' · ' + t('fromTerminus', f.fromEnd));
    add(term('probe', t('fRoom')), bar(f.room) + ' · ' + fmt(f.open, 0) + ' Å²');
    add(term('extended', t('fReach')), bar(f.span) + ' · ' + fmt(f.reach, 0) + ' / ' + fmt(f.needed, 0) + ' Å');
    box.appendChild(tb);

    const advice = [];
    if (f.rel != null && f.rel < 0.25) advice.push(t('advBuried'));
    if (f.loop < 0.5) advice.push(t('advStructured'));
    if (geo && pr.gap != null && geo.reach < pr.gap) advice.push(t('advShort', Math.ceil((pr.gap - geo.reach) / 3.5)));
    if (f.room < 0.4) advice.push(t('advCrowded'));
    if (!advice.length) advice.push(t('advGood'));
    const ul = el('p', 'small'); ul.innerHTML = advice.join('<br>');
    box.appendChild(ul);
    box.appendChild(el('p', 'note', t('fusionNote')));
  }

  /* --------------------------------------------------- protease geometry */
  // R(nm) = 0.066·M^(1/3) is the radius of a sphere of the same volume as a
  // protein of mass M (Erickson 2009). It is a size, not a shape.
  function enzymeRadius(kDa) { return 0.66 * Math.pow(kDa * 1000, 1 / 3); }

  // How reachable the site is for an object the size of this enzyme. Free
  // volume in a 20 Å sphere turned out to be useless on a small protein, where
  // most of that sphere is empty whatever the site: what discriminates is
  // whether a probe of protein size can touch the site at all.
  function proteaseTable(site, rangeSeq, linkerSeq, res) {
    // the median over the window, not the mean: a protease has to engage the
    // whole stretch, so one open residue must not carry a closed site
    const med = (xs) => { const v = xs.slice().sort((a, b) => a - b); return v[Math.floor(v.length / 2)]; };
    const s5 = med(res.map((r) => P.atomSASA(r.list, state.grid, 5.0).total));
    const s12 = med(res.map((r) => P.atomSASA(r.list, state.grid, 12.0).total));
    const wrap = el('div');
    const tb = el('table', 'data');
    tb.innerHTML = '<tr><th>' + t('protease') + '</th><th>' + t('motif') + '</th><th>' + t('sizeLbl') +
      '</th><th>' + t('reachLbl') + '</th><th>' + t('verdictLbl') + '</th></tr>';
    for (const pr of (window.PROTEASES || [])) {
      const nm = (pr[LANG] || pr.en);
      const R = enzymeRadius(pr.kDa);
      const big = R >= 20;               // a domain-sized enzyme needs more room
      const open = big ? s12 : s5;
      // thresholds measured over 409 residues of adenylate kinase and HIV
      // protease: exposed residues sit near 90 Å² at 5 Å and 120 Å² at 12 Å,
      // while buried ones are almost always zero
      const room = open >= (big ? 120 : 80) ? 2 : open >= (big ? 30 : 20) ? 1 : 0;
      const hit = pr.re ? (pr.re.test(linkerSeq) || pr.re.test(rangeSeq)) : false;
      let verd, cls;
      if (!pr.re) { verd = t('needsDomain'); cls = ''; }
      else if (!hit) { verd = t('noSiteHere'); cls = ''; }
      else if (room === 2) { verd = t('canReach'); cls = 'good'; }
      else if (room === 1) { verd = t('tight'); cls = ''; }
      else { verd = t('cannotReach'); cls = 'bad'; }
      const tr = el('tr', 'click');
      tr.innerHTML = '<td>' + nm[0] + '</td><td class="mono">' + (pr.motif || '—') + (pr.motif ? ' ' + pr.cut : '') +
        (hit ? ' <span class="pill good">✓</span>' : '') + '</td><td>' + pr.kDa + ' kDa · r≈' + fmt(R, 0) + ' Å</td>' +
        '<td>' + fmt(open, 0) + ' Å²</td><td><span class="pill ' + cls + '">' + verd + '</span></td>';
      tr.onclick = () => showTerm(nm[0], nm[1], null);
      tb.appendChild(tr);
    }
    wrap.appendChild(tb);
    wrap.appendChild(el('p', 'note', t('proteaseNote')));
    return wrap;
  }

  function verdict(v, good, mid) {
    if (v >= good) return '  <span class="pill good">' + t('good') + '</span>';
    if (v >= mid) return '  <span class="pill">' + t('borderlineShort') + '</span>';
    return '  <span class="pill bad">' + t('weak') + '</span>';
  }

  function renderLinker() {
    if (!state.chains) return;
    const cid = $('lkChain').value;
    const a = parseInt($('lkFrom').value, 10), z = parseInt($('lkTo').value, 10);
    const body = $('linkBody'); body.innerHTML = '';
    if (!isFinite(a) || !isFinite(z) || z < a) { body.appendChild(el('p', 'muted', t('badRange'))); return; }
    const list = (state.chains.get(cid) || []).filter((r) => r.isAA && r.resi >= a && r.resi <= z);
    if (!list.length) { body.appendChild(el('p', 'muted', t('noAAinRange'))); return; }
    busy(true);
    setTimeout(() => {
      const rows = list.map((r) => {
        const bur = burialOf(r), ca = r.atoms.CA || r.list[0].xyz;
        return {
          r, rel: bur.rel,
          big5: P.atomSASA(r.list, state.grid, 5.0).total,
          big10: P.atomSASA(r.list, state.grid, 10.0).total,
          ff: P.freeFraction(ca, state.grid, 12),
          ss: state.ss.get(r.key) || 'C'
        };
      });
      const mean = (f) => rows.reduce((s, x) => s + f(x), 0) / rows.length;
      const mRel = mean((x) => x.rel || 0), mFF = mean((x) => x.ff);
      const m5 = mean((x) => x.big5), m10 = mean((x) => x.big10);
      const loopFrac = rows.filter((x) => x.ss === 'C').length / rows.length;
      const mB = mean((x) => x.r.bmean);
      const score = [mRel >= 0.30, m5 >= 120, m10 >= 200, mFF >= 0.78, loopFrac >= 0.6].filter(Boolean).length;

      body.appendChild(el('h3', null, t('summaryFor', cid, a, z)));
      const head = el('p', 'small');
      head.innerHTML = score >= 4
        ? '<span class="pill good">' + t('accessibleLooks') + '</span> — ' + t('ofFive', score)
        : score >= 2
          ? '<span class="pill">' + t('borderlineV') + '</span> — ' + t('ofFive', score) + ' ' + t('extendHint')
          : '<span class="pill bad">' + t('poorAccess') + '</span> — ' + t('ofFive', score) + ' ' + t('proteaseNoFit');
      body.appendChild(head);

      const tb = el('table', 'kv');
      const add = (k, v) => { const tr = el('tr'); const kc = el('td'); kc.innerHTML = k; tr.appendChild(kc); const td = el('td'); td.innerHTML = v; tr.appendChild(td); tb.appendChild(tr); };
      add(term('probe', t('waterProbe')), Math.round(mRel * 100) + '%' + verdict(mRel, 0.30, 0.15));
      add(term('probe', t('proteinProbe')), fmt(m5, 0) + ' Å²' + verdict(m5, 120, 40));
      add(term('probe', t('domainProbe')), fmt(m10, 0) + ' Å²' + verdict(m10, 200, 50));
      add(term('probe', t('freeVolume')), Math.round(mFF * 100) + '%' + verdict(mFF, 0.78, 0.68));
      add(term('ss', t('loopFraction')), Math.round(loopFrac * 100) + '%' + verdict(loopFrac, 0.6, 0.3));
      add(state.isAF ? term('plddt', t('meanPlddt')) : term('bfactor', t('meanB')), fmt(mB, 1) +
        (state.isAF ? (mB < 60 ? '  <span class="pill good">' + t('disorderedGood') + '</span>' : mB > 85 ? '  <span class="pill bad">' + t('rigidBad') + '</span>' : '') : ''));
      body.appendChild(tb);

      body.appendChild(el('h3', null, t('perResidueLbl')));
      const tt = el('table', 'data');
      tt.innerHTML = '<tr><th>' + t('residue') + '</th><th>' + t('water') + '</th><th>5 Å</th><th>10 Å</th><th>' + t('free') + '</th><th>' + t('ssShort') + '</th></tr>';
      for (const x of rows) {
        const tr = el('tr', 'click');
        tr.innerHTML = '<td>' + x.r.resn + ' ' + x.r.resi + '</td><td>' + (x.rel == null ? '—' : Math.round(x.rel * 100) + '%') +
          '</td><td>' + fmt(x.big5, 0) + '</td><td>' + fmt(x.big10, 0) + '</td><td>' + Math.round(x.ff * 100) + '%</td><td>' +
          t({ H: 'helix', E: 'sheet', C: 'coil' }[x.ss]) + '</td>';
        tr.onclick = () => focusResidue(x.r.key);
        tt.appendChild(tr);
      }
      body.appendChild(tt);
      // can a protease of each size actually get here?
      const mid = rows[Math.floor(rows.length / 2)].r;
      const site = mid.atoms.CA || mid.list[0].xyz;
      const rangeSeq = rows.map((x) => x.r.one).join('');
      body.appendChild(el('h3', null, t('whichProtease')));
      body.appendChild(proteaseTable(site, rangeSeq, currentLinkerSeq(), list));
      body.appendChild(el('p', 'note', t('linkNote')));
      busy(false);
    }, 10);
  }

  /* --------------------------------------------------------------- remote */
  const NET = {
    async json(url) { const r = await fetch(url); if (!r.ok) throw new Error('HTTP ' + r.status); return r.json(); },
    async text(url) { const r = await fetch(url); if (!r.ok) throw new Error('HTTP ' + r.status); return r.text(); }
  };
  const ACC_RE = /^[OPQ][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}$/i;
  const PDB_RE = /^[0-9][A-Za-z0-9]{3}$/;
  const INSIDE_CLAUDE = typeof window.claude !== 'undefined';

  function netError(e) {
    const offline = /Failed to fetch|NetworkError|load failed/i.test(e.message || '');
    banner(offline ? t(INSIDE_CLAUDE ? 'netInside' : 'netOutside') : t('accessError', e.message), true);
  }

  // UniProt's own ordering buried human APOE under a dozen other mammals, so
  // ask for a wide set and rank it here: an exact gene match first, then the
  // organisms this is usually used for.
  const ORG_RANK = { 'Homo sapiens': 6, 'Mus musculus': 5, 'Rattus norvegicus': 4, 'Danio rerio': 2, 'Drosophila melanogaster': 2, 'Caenorhabditis elegans': 2, 'Saccharomyces cerevisiae': 2, 'Escherichia coli': 1.5 };
  function rankHits(hits, q) {
    const Q = q.trim().toLowerCase();
    for (const h of hits) {
      let sc = 0;
      const g = (h.gene || '').toLowerCase(), n = (h.name || '').toLowerCase();
      if (g === Q) sc += 10;
      else if (g.indexOf(Q) === 0) sc += 5;
      if (n === Q) sc += 6; else if (n.indexOf(Q) === 0) sc += 2;
      sc += ORG_RANK[h.org] || 0;
      h.score = sc;
    }
    hits.sort((a, b) => b.score - a.score);
    return hits;
  }

  async function doSearch(q) {
    q = (q || '').trim(); if (!q) return;
    busy(true); banner(t('searching', q));
    try {
      if (PDB_RE.test(q)) { await loadPDBID(q.toUpperCase()); return; }
      if (ACC_RE.test(q)) { await loadAlphaFold(q.toUpperCase()); return; }
      const url = 'https://rest.uniprot.org/uniprotkb/search?query=' + encodeURIComponent(q + ' AND reviewed:true') +
        '&fields=accession,id,protein_name,gene_names,organism_name,length&size=100&format=json';
      const d = await NET.json(url);
      let hits = (d.results || []).map((r) => ({
        acc: r.primaryAccession,
        name: (((r.proteinDescription || {}).recommendedName || {}).fullName || {}).value || r.uniProtkbId,
        gene: ((r.genes || [])[0] || {}).geneName ? r.genes[0].geneName.value : '',
        org: (r.organism || {}).scientificName || '', len: (r.sequence || {}).length
      }));
      if (!hits.length) { banner(t('noResults', q), true); busy(false); return; }
      hits = rankHits(hits, q);
      if (hits.length === 1) { await loadAlphaFold(hits[0].acc, hits[0]); return; }
      showPicker(hits, q); busy(false); banner('');
    } catch (e) { busy(false); netError(e); }
  }

  let pickerHits = [], pickerFilter = 'all';

  let pickerTarget = 'main';
  // The same UniProt search behind the main box and the partner box.
  async function uniprotSearch(q) {
    const url = 'https://rest.uniprot.org/uniprotkb/search?query=' + encodeURIComponent(q + ' AND reviewed:true') +
      '&fields=accession,id,protein_name,gene_names,organism_name,length&size=100&format=json';
    const d = await NET.json(url);
    const hits = (d.results || []).map((r) => ({
      acc: r.primaryAccession,
      name: (((r.proteinDescription || {}).recommendedName || {}).fullName || {}).value || r.uniProtkbId,
      gene: ((r.genes || [])[0] || {}).geneName ? r.genes[0].geneName.value : '',
      org: (r.organism || {}).scientificName || '', len: (r.sequence || {}).length
    }));
    return rankHits(hits, q);
  }

  /* Searching for a fusion partner used to take the top hit without asking,
     which silently picked one organism's protein over another's. It now goes
     through the same list the main search uses. */
  async function searchPartner(q) {
    q = (q || '').trim(); if (!q) return;
    if (PDB_RE.test(q) || ACC_RE.test(q)) { loadPartner(q); return; }
    busy(true); banner(t('searching', q));
    try {
      const hits = await uniprotSearch(q);
      if (!hits.length) { banner(t('noResults', q), true); busy(false); return; }
      if (hits.length === 1) { busy(false); banner(''); loadPartner(hits[0].acc); return; }
      showPicker(hits, q, 'partner'); busy(false); banner('');
    } catch (e) { busy(false); netError(e); }
  }

  function showPicker(hits, q, target) {
    pickerTarget = target || 'main';
    pickerHits = hits; pickerFilter = 'all';
    $('pickTitle').textContent = t('whichRecordFor', q, hits.length);
    drawPicker();
    $('pickDlg').showModal();
  }
  function drawPicker() {
    const chips = $('pickFilter'); chips.innerHTML = '';
    const counts = {
      all: pickerHits.length,
      human: pickerHits.filter((h) => h.org === 'Homo sapiens').length,
      mouse: pickerHits.filter((h) => h.org === 'Mus musculus').length
    };
    for (const k of ['all', 'human', 'mouse']) {
      if (k !== 'all' && !counts[k]) continue;
      const c = el('button', 'chip' + (pickerFilter === k ? ' on' : ''), t('filt_' + k) + ' (' + counts[k] + ')');
      c.onclick = () => { pickerFilter = k; drawPicker(); };
      chips.appendChild(c);
    }
    const list = $('pickList'); list.innerHTML = '';
    const shown = pickerHits.filter((h) => pickerFilter === 'all' ||
      (pickerFilter === 'human' && h.org === 'Homo sapiens') ||
      (pickerFilter === 'mouse' && h.org === 'Mus musculus')).slice(0, 40);
    for (const h of shown) {
      const d = el('div', 'hit');
      d.innerHTML = '<b>' + (h.gene || h.acc) + '</b> — ' + h.name + '<br><span class="muted small">' +
        h.acc + '  ·  ' + h.org + (h.len ? '  ·  ' + h.len + ' aa' : '') + '</span>';
      d.onclick = () => {
        $('pickDlg').close();
        if (pickerTarget === 'partner') loadPartner(h.acc); else loadAlphaFold(h.acc, h);
      };
      list.appendChild(d);
    }
    if (!shown.length) list.appendChild(el('p', 'muted small', t('noneForFilter')));
  }

  async function loadAlphaFold(acc, hit) {
    busy(true); banner(t('afLoading', acc));
    try {
      let entries = [], meta = { accession: acc, source: 'alphafold', sourceLabel: 'AlphaFold DB (EMBL-EBI)' };
      try {
        const d = await NET.json('https://alphafold.ebi.ac.uk/api/prediction/' + acc);
        entries = Array.isArray(d) ? d : (d ? [d] : []);
        const e = entries[0];
        if (e) {
          meta.title = (e.uniprotDescription || '') + (e.gene ? '  (' + e.gene + ')' : '');
          meta.sourceLabel = 'AlphaFold DB v' + (e.latestVersion || '?') + ' · EMBL-EBI';
        }
      } catch (_) { }
      if (hit && !meta.title) meta.title = hit.name + (hit.gene ? '  (' + hit.gene + ')' : '');

      /* A protein longer than about 2,700 residues is not modelled in one
         piece; the database returns overlapping fragments, each in its own
         frame. Fetching only the first was why a long protein came back as a
         stub, or as nothing at all. */
      if (entries.length > 1) {
        entries.sort((a, b) => (a.uniprotStart || 0) - (b.uniprotStart || 0));
        banner(t('afFragments', entries.length));
        const parts = [];
        for (const e of entries) {
          const u = e.pdbUrl || e.cifUrl;
          if (!u) continue;
          const txt = await NET.text(u);
          parts.push({ atoms: P.parseStructure(txt), start: e.uniprotStart || 1, end: e.uniprotEnd || 0 });
        }
        if (!parts.length) throw new Error(t('noAtoms'));
        const joined = SUPERPOSE.joinFragments(parts);
        meta.fragments = entries.length;
        meta.joints = joined.joints;
        ingestAtoms(joined.atoms, meta);
        banner(joinNote(joined.joints, entries.length));
        busy(false);
        return;
      }

      const url = (entries[0] && (entries[0].pdbUrl || entries[0].cifUrl)) ||
        ('https://alphafold.ebi.ac.uk/files/AF-' + acc + '-F1-model_v4.pdb');
      ingest(await NET.text(url), meta);
    } catch (e) {
      if (/HTTP 404/.test(e.message || '')) banner(t('noAfModel', acc), true);
      else netError(e);
    }
    busy(false);
  }

  // How well the fragments agreed where they overlap: the one number that says
  // whether the joined shape is worth looking at.
  function joinNote(joints, n) {
    const good = joints.filter((j) => j.rmsd != null);
    if (!good.length) return t('afJoinedNoOverlap', n);
    const worst = Math.max.apply(null, good.map((j) => j.rmsd));
    return t(worst <= 2 ? 'afJoinedWell' : 'afJoinedLoose', n, worst.toFixed(1));
  }

  async function loadPDBID(id) {
    busy(true); banner(t('pdbLoading', id));
    try { ingest(await NET.text('https://files.rcsb.org/download/' + id + '.pdb'), { accession: id, source: 'pdb', sourceLabel: 'RCSB PDB', title: id }); }
    catch (e) { netError(e); }
    busy(false);
  }

  /* ----------------------------------------------------------------- tabs */
  function currentTab() { const b = document.querySelector('#tabs button.on'); return b ? b.dataset.tab : 'info'; }
  function selectTab(name) {
    state.tab = name;
    if (typeof SESSION !== 'undefined') SESSION.mark();
    for (const b of document.querySelectorAll('#tabs button')) b.classList.toggle('on', b.dataset.tab === name);
    for (const d of document.querySelectorAll('.tabbody')) d.hidden = d.id !== 'tab-' + name;
    if (name === 'cut') echoLinker();
    if (name === 'exp') prefillGene();
    if (name === 'bind') BINDING.render();
    frameForTab(name);
  }

  // Put on screen whatever the open tab is about.
  function frameForTab(name) {
    const v = state.viewer; if (!v || !state.atoms) return;
    try {
      if (name === 'res' || name === 'mut') {
        if (state.focus) { const r = state.res.map.get(state.focus); if (r) { v.zoomTo({ chain: r.chain, resi: r.resi }, 400); return; } }
      } else if (name === 'iface' && state.iface && state.iface.size) {
        const byChain = new Map();
        for (const [, h] of state.iface) {
          if (!byChain.has(h.res.chain)) byChain.set(h.res.chain, []);
          byChain.get(h.res.chain).push(h.res.resi);
        }
        const first = [...byChain.entries()][0];
        if (first) { v.zoomTo({ chain: first[0], resi: first[1] }, 400); return; }
      } else if (name === 'cut' && state.rangeHi) {
        const rr = (state.chains.get(state.rangeHi.chain) || [])
          .filter((r) => r.isAA && r.resi >= state.rangeHi.from && r.resi <= state.rangeHi.to);
        if (rr.length) { v.zoomTo({ chain: state.rangeHi.chain, resi: rr.map((r) => r.resi) }, 400); return; }
      }
      v.zoomTo({}, 400);
    } catch (_) { }
  }

  function echoLinker() {
    const box = $('lkSeqEcho'); if (!box) return;
    const sq = currentLinkerSeq();
    box.innerHTML = sq ? t('currentLinker') + ': <span class="mono">' + sq + '</span> (' + sq.length + ' aa)'
                       : t('noLinkerPicked');
  }
  // A hetero group is a "residue" only because the PDB format calls every
  // group one; the tab says Ligand while one is in focus.
  function retitleResidueTab() {
    const r = state.focus && state.res ? state.res.map.get(state.focus) : null;
    const b = document.querySelector('#tabs button[data-tab="res"]');
    if (b) b.textContent = (r && r.het) ? t('tabLigand') : t('tabRes');
  }

  /* --------------------------------------------------------- panel height */
  // The panel is a sheet: drag the grip to size it, or tap to snap between a
  // small and a normal viewer.
  const SMALL_H = 130;
  let normalH = 0, dragging = null;

  function viewerH() { return $('viewerWrap').getBoundingClientRect().height; }
  function setViewerH(px, animate) {
    const w = $('viewerWrap');
    w.style.transition = animate ? 'height .18s ease' : 'none';
    w.style.height = Math.round(px) + 'px';
    if (state.viewer) {
      if (animate) setTimeout(() => { state.viewer.resize(); state.viewer.render(); }, 200);
      else { state.viewer.resize(); state.viewer.render(); }
    }
  }
  function toggleSheet() {
    if (!normalH) normalH = Math.round(window.innerHeight * 0.46);
    const h = viewerH();
    setViewerH(h > SMALL_H + 30 ? SMALL_H : normalH, true);
  }
  /* The zoom pad is three stacked buttons, which is taller than the view once
     the panel is dragged up, so it spilled over the strip below. Below a
     height that can hold it, it folds to one button that opens it again. */
  function fitZoomPad() {
    const pad = $('zoomPad'); if (!pad) return;
    const h = viewerH();
    const need = 3 * 32 + 2 * 5 + 16;
    if (h < need && !pad.dataset.open) pad.classList.add('tight');
    else pad.classList.remove('tight');
  }

  /* Long-press, then drag, to slide the structure around the view.

     A plain drag rotates, which is what you want most of the time, but when
     the automatic framing puts the protein somewhere awkward there was no way
     to move it by hand. Holding still for a moment first switches the same
     drag to panning. The handlers run in the capture phase and stop the event
     there, so the viewer's own rotation never sees it. */
  function bindPanGesture() {
    const host = $('viewer'); if (!host) return;
    let press = null;
    const clear = () => {
      if (press && press.timer) clearTimeout(press.timer);
      if (press && press.panning) host.classList.remove('panning');
      press = null;
    };
    host.addEventListener('pointerdown', (e) => {
      if (e.button != null && e.button !== 0) return;
      clear();
      press = { x: e.clientX, y: e.clientY, lx: 0, ly: 0, moved: 0, panning: false };
      press.timer = setTimeout(() => {
        if (press && press.moved < 8) {
          press.panning = true;
          host.classList.add('panning');
          try { if (navigator.vibrate) navigator.vibrate(12); } catch (_) { }
        }
      }, 420);
    }, true);
    host.addEventListener('pointermove', (e) => {
      if (!press) return;
      const dx = e.clientX - press.x, dy = e.clientY - press.y;
      press.moved = Math.max(press.moved, Math.hypot(dx, dy));
      if (!press.panning) return;
      e.stopPropagation(); e.preventDefault();
      const v = state.viewer; if (!v) return;
      // measured against the viewer rather than assumed: x follows the pointer
      // directly, y runs the other way, so this makes the structure track the
      // finger on both axes instead of fleeing it on one
      try { v.translate(dx - press.lx, -(dy - press.ly), 0); v.render(); } catch (_) { }
      press.lx = dx; press.ly = dy;
    }, true);
    for (const ev of ['pointerup', 'pointercancel', 'pointerleave']) {
      host.addEventListener(ev, (e) => {
        if (press && press.panning) { e.stopPropagation(); e.preventDefault(); }
        clear();
      }, true);
    }
  }

  function bindZoomPad() {
    const pad = $('zoomPad'), more = $('zoomMore');
    if (!pad || !more) return;
    more.onclick = () => { pad.dataset.open = '1'; pad.classList.remove('tight'); };
    for (const id of ['resetView', 'zoomIn', 'zoomOut']) {
      const b = $(id);
      if (b) b.addEventListener('click', () => {
        // a deliberate tap keeps it open; it folds again when the view shrinks
        if (viewerH() < 3 * 32 + 26) setTimeout(() => { delete pad.dataset.open; fitZoomPad(); }, 2500);
      });
    }
    if (window.ResizeObserver) new ResizeObserver(() => fitZoomPad()).observe($('viewerWrap'));
    fitZoomPad();
  }

  function bindGrip() {
    const g = $('grip');
    g.addEventListener('pointerdown', (e) => {
      if (!normalH) normalH = Math.round(viewerH() || window.innerHeight * 0.46);
      dragging = { y: e.clientY, h: viewerH(), moved: 0 };
      g.setPointerCapture(e.pointerId);
      e.preventDefault();
    });
    g.addEventListener('pointermove', (e) => {
      if (!dragging) return;
      // pulling the grip up grows the panel, so the viewer above it shrinks
      const dy = e.clientY - dragging.y;
      dragging.moved = Math.max(dragging.moved, Math.abs(dy));
      const lo = 90, hi = Math.max(lo + 40, window.innerHeight * 0.72);
      setViewerH(Math.min(hi, Math.max(lo, dragging.h + dy)), false);
    });
    const end = (e) => {
      if (!dragging) return;
      const tap = dragging.moved < 6;
      dragging = null;
      try { g.releasePointerCapture(e.pointerId); } catch (_) { }
      if (tap) toggleSheet();
      else if (viewerH() > SMALL_H + 30) normalH = viewerH();
    };
    g.addEventListener('pointerup', end);
    g.addEventListener('pointercancel', end);
    bindZoomPad();
    bindPanGesture();
  }

  /* ------------------------------------------------------------ about box */
  function aboutHTML() {
    const prov = (window.ROTAMER_DATA || {}).provenance || {}, v = prov.validation || {};
    return '<h3>' + t('aboutSources') + '</h3><p class="small">' + t('aboutSourcesTxt') + '</p>' +
      '<h3>' + t('aboutMut') + '</h3><p class="small">' + t('aboutMutTxt', prov.geometrySource || '') + '</p>' +
      '<p class="small">' + t('aboutValid', fmt(v.rebuild_own_chi_mean_rmsd_A, 3), fmt(v.rebuild_own_chi_median_rmsd_A, 3),
        fmt(v.chi1_recovery_clash_scoring_pct, 1), v.n_residues_tested || '—') + '</p>' +
      '<h3>' + t('aboutSurf') + '</h3><p class="small">' + t('aboutSurfTxt') + '</p>' +
      '<h3>' + t('aboutNot') + '</h3><p class="small">' + t('aboutNotTxt') + '</p>';
  }

  /* ------------------------------------------------------------- bindings */
  function openLoad() {
    const dl = $('demoList'); dl.innerHTML = ''; dl.appendChild(demoButtons());
    closeMenu(); $('loadDlg').showModal();
  }
  function closeMenu() { $('menu').hidden = true; $('menuBtn').setAttribute('aria-expanded', 'false'); }

  /* ------------------------------------------------------- expression tab */

  // The gene symbol usually comes free with the structure: an AlphaFold model
  // is fetched by UniProt accession and the annotation call already asked for
  // the gene name. For a PDB entry there may be none, and the box stays empty
  // for the user to type into.
  function prefillGene() {
    const box = $('exGene');
    const g = (state.annot && state.annot.gene) || null;
    // The gene of the structure on screen is the one the reader means; another
    // gene is a deliberate act, so it is only typed over, never assumed.
    if (g && !box.dataset.typed) {
      if (box.value.trim() !== g) { box.value = g; state.expr = null; }
      if (!state.expr) loadExpression();
      return;
    }
    if (!box.value.trim() && g) { box.value = g; loadExpression(); }
  }

  function loadExpression() {
    const sym = $('exGene').value.trim();
    const body = $('exBody');
    if (!sym) { EXPR.render(body, null); return; }
    body.innerHTML = '';
    body.appendChild(el('p', 'muted small', t('loadingExpr', sym)));
    busy(true);
    EXPR.load(sym).then((d) => {
      state.expr = d;
      EXPR.render(body, d);
      busy(false);
    }).catch((e) => {
      busy(false);
      body.innerHTML = '';
      body.appendChild(el('p', 'warn', t('accessError', e.message)));
      netError(e);
    });
  }


  function bind() {
    $('searchForm').addEventListener('submit', (e) => { e.preventDefault(); closeMenu(); doSearch($('q').value); });
    $('menuBtn').onclick = (e) => {
      e.stopPropagation();
      const m = $('menu'); m.hidden = !m.hidden;
      $('menuBtn').setAttribute('aria-expanded', m.hidden ? 'false' : 'true');
    };
    document.addEventListener('click', (e) => { if (!$('menu').hidden && !$('menu').contains(e.target)) closeMenu(); });
    for (const b of document.querySelectorAll('#menu button')) {
      b.onclick = () => {
        if (b.dataset.lang) { setLang(b.dataset.lang); return; }
        const a = b.dataset.act;
        if (a === 'load' || a === 'examples') openLoad();
        else if (a === 'close') { closeMenu(); closeStructure(); }
        else if (a === 'about') { closeMenu(); $('aboutBody').innerHTML = aboutHTML(); $('aboutDlg').showModal(); }
        else if (a === 'lessons') { closeMenu(); LESSON.open(); }
      };
    }
    $('loadClose').onclick = () => $('loadDlg').close();
    $('pickClose').onclick = () => $('pickDlg').close();
    $('aboutClose').onclick = () => $('aboutDlg').close();
    $('termClose').onclick = () => $('termDlg').close();
    document.addEventListener('click', (e) => {
      const el2 = e.target.closest && e.target.closest('.term');
      if (!el2) return;
      const g = (window.GLOSSARY || {})[el2.dataset.term];
      if (!g) return;
      const pair = g[LANG] || g.en;
      showTerm(pair[0], pair[1], g.fig, g.use ? (LANG === 'tr' ? g.use[0] : g.use[1]) : null);
    });
    $('fileIn').onchange = (e) => {
      const f = e.target.files[0]; if (!f) return;
      const rd = new FileReader();
      rd.onload = () => { $('loadDlg').close(); ingest(String(rd.result), { title: f.name, sourceLabel: t('uploadedFile', f.name) }); };
      rd.readAsText(f);
    };
    $('pasteGo').onclick = () => {
      const x = $('pasteIn').value;
      if (x.trim()) { $('loadDlg').close(); ingest(x, { sourceLabel: t('pastedText') }); }
    };
    for (const b of document.querySelectorAll('#tabs button')) b.onclick = () => selectTab(b.dataset.tab);
    $('colorMode').onchange = () => applyStyle();
    $('surfMode').onchange = () => applyStyle();
    $('toolsBtn').onclick = () => {
      const tv = $('viewTools'); tv.hidden = !tv.hidden;
      $('toolsBtn').setAttribute('aria-expanded', tv.hidden ? 'false' : 'true');
    };
    $('resetView').onclick = () => { if (state.viewer) { state.rangeHi = null; applyStyle(); state.viewer.zoomTo(); state.viewer.render(); } };
    $('zoomIn').onclick = () => { if (state.viewer) { state.viewer.zoom(1.25, 200); } };
    $('zoomOut').onclick = () => { if (state.viewer) { state.viewer.zoom(0.8, 200); } };
    $('seqToggle').onclick = () => { state.seqCollapsed = !state.seqCollapsed; renderSeq(); };
    $('lkGo').onclick = () => renderLinker();
    $('lkPreset').onchange = () => {
      const L = (window.LINKER_LIBRARY || []).find((x) => x.id === $('lkPreset').value);
      if (L) { $('lkSeq').value = L.seq; renderLinkerProps(); }
    };
    $('lkSeq').oninput = () => renderLinkerProps();
    $('lkShow').onclick = () => {
      if (state.rangeHi) { state.rangeHi = null; applyStyle(); } else showRange(true);
      $('lkShow').textContent = state.rangeHi ? t('hideRange') : t('showRange');
    };
    // the live update only follows a highlight the user has turned on
    for (const id of ['lkChain', 'lkFrom', 'lkTo']) $(id).addEventListener('change', () => { if (state.rangeHi) showRange(false); });
    $('fuGo').onclick = () => searchPartner($('fuSearch').value);
    $('fuSearch').addEventListener('keydown', (e) => { if (e.key === 'Enter') { e.preventDefault(); loadPartner($('fuSearch').value); } });
    $('fuPlace').onclick = () => placeFusion();
    $('fuClear').onclick = () => clearPartner();
    $('fuFileBtn').onclick = () => $('fuFile').click();
    $('fuFile').onchange = (e) => {
      const f = e.target.files[0]; if (!f) return;
      const rd = new FileReader();
      rd.onload = () => { try { setPartnerFromText(String(rd.result), f.name, null); banner(''); } catch (err) { banner(err.message, true); } };
      rd.readAsText(f);
    };
    $('fuSuggestBtn').onclick = () => renderSuggestions();
    $('fuNterm').onclick = () => { if (state.partner) { $('fuRes').value = state.partner.first; } };
    $('fuCterm').onclick = () => { if (state.partner) { $('fuRes').value = state.partner.last; } };
    $('bnGo').onclick = () => BINDING.compute();
    $('bnFindGo').onclick = () => BINDING.findWith($('bnPartner').value);
    $('bnPartner').addEventListener('keydown', (e) => { if (e.key === 'Enter') BINDING.findWith($('bnPartner').value); });
    for (const g of ['LDLR', 'LRP8', 'LRP1', 'APP']) {
      const c = el('button', 'chip', g);
      c.onclick = () => { $('bnPartner').value = g; BINDING.findWith(g); };
      $('bnQuick').appendChild(c);
    }
    $('exGo').onclick = () => loadExpression();
    $('exGene').addEventListener('input', (e) => {
      const g = (state.annot && state.annot.gene) || '';
      if (e.target.value.trim().toUpperCase() === g.toUpperCase()) delete e.target.dataset.typed;
      else e.target.dataset.typed = '1';
    });
    $('exGene').addEventListener('keydown', (e) => { if (e.key === 'Enter') loadExpression(); });
    $('fuWhere').onchange = (e) => { state.fuWhere = e.target.value; renderFusion(); };
    $('fuPartnerWhere').onchange = (e) => { state.fuPartnerWhere = e.target.value; renderFusion(); };
    bindGrip();
    const vw = $('viewer');
    vw.addEventListener('pointerdown', () => { pickedThisClick = false; });
    // 3Dmol picks atoms only, so a tap that lands on a label is a miss; catch
    // it here and send it to the residue the label belongs to.
    vw.addEventListener('click', (ev) => {
      setTimeout(() => {
        if (pickedThisClick) { pickedThisClick = false; return; }
        if (!state.viewer || !labelAnchors.length || !state.viewer.modelToScreen) return;
        const rect = vw.getBoundingClientRect();
        const x = ev.clientX - rect.left, y = ev.clientY - rect.top;
        let best = null;
        for (const la of labelAnchors) {
          let s = null;
          try { s = state.viewer.modelToScreen({ x: la.xyz[0], y: la.xyz[1], z: la.xyz[2] }); } catch (_) { }
          if (!s) continue;
          const d = Math.hypot(s.x - x, s.y - y);
          if (d < 36 && (!best || d < best.d)) best = { d: d, key: la.key };
        }
        if (best) toggleResidue(best.key);
      }, 0);
    });
    window.addEventListener('resize', () => { if (state.viewer) state.viewer.resize(); });
    const mq = window.matchMedia('(prefers-color-scheme: dark)');
    if (mq.addEventListener) mq.addEventListener('change', () => {
      if (state.viewer) { state.viewer.setBackgroundColor(getBg()); state.viewer.render(); }
    });
  }

  window.__PS = state;
  applyStaticText();
  bind();
  showWelcome();
  banner(t('welcome'));
