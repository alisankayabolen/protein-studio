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
    const atomsA = atomsOfChains(res, A), atomsB = atomsOfChains(res, B);
    if (!atomsA.length || !atomsB.length) return null;
    const all = atomsA.concat(atomsB);

    const gA = new P.Grid(atomsA, 8), gB = new P.Grid(atomsB, 8), gAB = new P.Grid(all, 8);
    const freeA = sasaOf(atomsA, gA), freeB = sasaOf(atomsB, gB);
    const boundA = sasaOf(atomsA, gAB), boundB = sasaOf(atomsB, gAB);
    const bsa = (freeA + freeB) - (boundA + boundB);

    // who holds it: the same subtraction, residue by residue
    const share = [];
    for (const [side, set, gFree] of [['A', A, gA], ['B', B, gB]]) {
      for (const r of residuesOfChains(res, set)) {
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
      chainsA: [...A].join('+'), chainsB: [...B].join('+')
    };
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


  /* ------------------------------------------------------------------ UI */

  const fmt0 = (x) => Math.round(x).toLocaleString();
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

  function render() {
    const box = $('bnBody'); if (!box) return;
    box.innerHTML = '';
    if (!state.atoms) { box.appendChild(el('p', 'muted small', t('bindNoStructure'))); return; }
    chainBoxes();
    const multi = state.chains.size > 1;
    $('bnControls').hidden = !multi;
    if (!multi) { renderSingle(box); return; }
    box.appendChild(el('p', 'muted small', t('bindHint')));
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
        const row = el('div', 'pickfilter');
        for (const id of ids) {
          const c = el('button', 'chip', id);
          c.onclick = () => { $('q').value = id; loadPDBID(id); };
          row.appendChild(c);
        }
        out.appendChild(el('p', 'small', t('bindFoundN', ids.length)));
        out.appendChild(row);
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
      tr.innerHTML = '<td>' + resLabel(x.r) + '</td><td>' + x.side + '</td><td>' + fmt0(x.d) + ' Å²</td>';
      tr.onclick = () => { clearSelection(); focusResidue(x.r.key); };
      tb2.appendChild(tr);
    }
    box.appendChild(tb2);
    box.appendChild(el('p', 'note', t('bindNote')));
  }

  return {
    measure: measure,
    findComplexes: findComplexes,
    resolveAccession: resolveAccession,
    render: render, compute: compute, findWith: findWith
  };
})();
