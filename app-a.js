/* app.js — Protein Studio
   Loading, 3D rendering, residue inspection, point mutation, interfaces,
   and cleavage-site accessibility. All numbers come from structure.js. */
/* Shared top-level scope across app-a.js and app-b.js: the file grew past
   what one upload allows, so it is split at a function boundary. */
'use strict';
  const P = window.PL;
  const $ = (id) => document.getElementById(id);
  const el = (tag, cls, txt) => { const e = document.createElement(tag); if (cls) e.className = cls; if (txt != null) e.textContent = txt; return e; };
  const fmt = (x, n) => (x == null || !isFinite(x) ? '—' : x.toFixed(n == null ? 1 : n));

  /* ----------------------------------------------------------- language */
  function savedLang() {
    try { const v = localStorage.getItem('ps.lang'); if (v && window.I18N[v]) return v; } catch (e) { }
    return (navigator.language || '').toLowerCase().startsWith('tr') ? 'tr' : 'en';
  }
  let LANG = savedLang();
  function t(key) {
    let s = (window.I18N[LANG] && window.I18N[LANG][key]);
    if (s == null) s = window.I18N.en[key] != null ? window.I18N.en[key] : key;
    for (let i = 1; i < arguments.length; i++) s = s.split('{' + (i - 1) + '}').join(String(arguments[i]));
    return s;
  }
  function applyStaticText() {
    document.documentElement.lang = LANG;
    for (const e of document.querySelectorAll('[data-i18n]')) e.textContent = t(e.dataset.i18n);
    for (const e of document.querySelectorAll('[data-i18n-ph]')) e.placeholder = t(e.dataset.i18nPh);
    for (const b of document.querySelectorAll('#menu [data-lang]')) b.classList.toggle('on', b.dataset.lang === LANG);
  }
  function setLang(l) {
    LANG = l;
    try { localStorage.setItem('ps.lang', l); } catch (e) { }
    applyStaticText();
    if (state.atoms) { renderInfo(); renderSeq(); renderResidue(); renderMutate(); renderIface(); renderSelBar(); }
    else showWelcome();
    $('linkBody').innerHTML = '';
    if (!state.atoms) banner(t('welcome'));
    if (typeof SESSION !== 'undefined') SESSION.mark();
    try { LESSON.relabel(); } catch (_) { }   // lesson prose lives in lesson.js, not i18n
  }

  /* ------------------------------------------------------------- state */
  const CHAIN_COLORS = ['#3f6fc4', '#c2318f', '#1d9e6b', '#d98324', '#7a4fc0', '#1f9bb5', '#b03b3b', '#5d7a1f'];
  const PLDDT_BANDS = [[90, '#0053d6', 'veryHigh'], [70, '#65cbf3', 'high'], [50, '#ffdb13', 'low'], [-1, '#ff7d45', 'veryLow']];
  const DEMOS = [{ id: '1hvr', key: 'demo1hvr' }, { id: 'adk', key: 'demoAdk' }];

  const state = {
    viewer: null, atoms: null, res: null, chains: null, grid: null, meta: null,
    sel: [], focus: null, muts: new Map(), ss: null, iface: new Map(), isAF: false, chainInfo: null, rangeHi: null, annot: null, chainMeta: null, annotError: null, hiddenChains: new Set(), autoZoom: true, partner: null, partnerModel: null, hostModel: null,
    fuWhere: 'after', fuPartnerWhere: 'after', expr: null, lesson: null
  };

  // screen positions of the labels now drawn, so a tap on a label can reach
  // the residue it belongs to (3Dmol only picks atoms, never labels)
  const labelAnchors = [];
  let pickedThisClick = false;

  function banner(msg, isErr) {
    const b = $('banner');
    if (!msg) { b.hidden = true; b.textContent = ''; return; }
    b.textContent = msg; b.hidden = false; b.className = isErr ? 'err' : '';
  }
  function busy(on) { $('viewerBusy').hidden = !on; }

  /* ------------------------------------------------------------ writing */
  function toPDB(atoms) {
    const out = []; let serial = 1;
    for (const a of atoms) {
      const rec = a.het ? 'HETATM' : 'ATOM  ';
      let nm = a.name; if (nm.length < 4) nm = ' ' + nm.padEnd(3);
      out.push(rec + String(serial++).padStart(5) + ' ' + nm.padEnd(4) + ' ' +
        a.resn.padStart(3) + ' ' + (a.chain || 'A').slice(-1) + String(a.resi).padStart(4) +
        (a.icode || ' ').padEnd(1) + '   ' +
        a.xyz[0].toFixed(3).padStart(8) + a.xyz[1].toFixed(3).padStart(8) + a.xyz[2].toFixed(3).padStart(8) +
        '  1.00' + a.b.toFixed(2).padStart(6) + '          ' + (a.elem || 'C').toUpperCase().padStart(2));
      if (serial > 99999) break;
    }
    out.push('END');
    return out.join('\n');
  }

  /* ------------------------------------------------------------ loading */
  function ingest(text, meta) {
    const atoms = P.parseStructure(text);
    if (!atoms.length) { banner(t('noAtoms'), true); return false; }
    return ingestAtoms(atoms, meta, text);
  }

  // The same path for atoms that were built rather than parsed, such as a long
  // protein joined from its fragments.
  function ingestAtoms(atoms, meta, text) {
    if (!atoms || !atoms.length) { banner(t('noAtoms'), true); return false; }
    state.atoms = atoms;
    state.res = P.buildResidues(atoms);
    state.chains = P.chainsOf(state.res);
    state.grid = new P.Grid(atoms, 5.0);
    state.meta = meta || {};
    state.sourceText = text || null;  // so a file opened from disk can come back after a reload
    state.sel = []; state.focus = null; state.muts = new Map();
    const aa = state.res.order.filter((r) => r.isAA);
    const mb = aa.reduce((s, r) => s + r.bmean, 0) / Math.max(1, aa.length);
    state.isAF = !!(meta && meta.source === 'alphafold') || (mb > 45 && mb <= 100 && aa.length > 20 && atoms.every((a) => a.b <= 100));
    state.ss = new Map();
    for (const [, list] of state.chains) for (const [k, v] of P.secondaryStructure(list)) state.ss.set(k, v);
    state.iface = state.chains.size > 1 ? P.interfaceResidues(atoms.filter((a) => !a.het), state.grid, 5.0) : new Map();
    state.chainInfo = analyseChains();
    $('colorMode').value = defaultColorMode();
    showStructure();
    renderInfo(); renderSeq(); renderIface(); renderResidue(); renderMutate(); renderSelBar(); setupLinker();
    selectTab('info'); banner('');
    state.annot = null; state.chainMeta = null; state.annotError = null; state.expr = null;
    // the pose was measured against the old coordinates, so it is not valid here
    if (state.partner) { state.partner.pose = null; state.partner.gap = null; state.partner.dock = null; }
    state.bindBase = null;
    if (typeof loadAnnotationsFor === 'function') loadAnnotationsFor(state.meta);
    return true;
  }

  function closeStructure() {
    state.atoms = null; state.res = null; state.chains = null; state.grid = null;
    state.sel = []; state.focus = null; state.muts = new Map(); state.iface = new Map(); state.chainInfo = null;
    if (typeof clearPartnerDrawing === 'function') clearPartnerDrawing();
    if (state.viewer) { state.viewer.removeAllModels(); state.viewer.removeAllLabels(); state.viewer.render(); }
    $('seqStrip').hidden = true; $('seqChains').innerHTML = '';
    $('legend').innerHTML = ''; $('legend').classList.remove('on');
    $('linkBody').innerHTML = '';
    showWelcome(); renderIface(); renderResidue(); renderMutate(); renderSelBar();
    selectTab('info'); banner(t('welcome'));
  }

  // Which chains hold the same sequence? That is what makes a homodimer.
  function analyseChains() {
    const seqs = new Map();
    for (const [cid, list] of state.chains) {
      const s = list.filter((r) => r.isAA).map((r) => r.one).join('');
      if (s) seqs.set(cid, s);
    }
    const groups = [];
    for (const [cid, s] of seqs) {
      const g = groups.find((x) => x.seq === s);
      if (g) g.ids.push(cid); else groups.push({ seq: s, ids: [cid] });
    }
    return { seqs, groups };
  }

  function showStructure() {
    if (!state.viewer) state.viewer = $3Dmol.createViewer($('viewer'), { backgroundColor: getBg() });
    state.viewer.removeAllModels();
    state.viewer.removeAllLabels();
    // the previous structure's partner and linker belong to the previous
    // structure; they used to hang in space over the new one
    if (typeof clearPartnerDrawing === 'function') clearPartnerDrawing();
    // Hand the viewer the structure as this app parsed it, not the original
    // text: files with a blank chain column would otherwise leave every
    // chain-based selection empty, and nothing would be drawn.
    state.hostModel = state.viewer.addModel(toPDB(state.atoms), 'pdb');
    applyStyle();
    state.viewer.zoomTo();
    state.viewer.render();
  }
  function getBg() { return getComputedStyle(document.body).backgroundColor || '#ffffff'; }

  function reloadFromAtoms() {
    const v = state.viewer.getView();
    state.viewer.removeAllModels();
    state.viewer.removeAllLabels();
    state.hostModel = state.viewer.addModel(toPDB(state.atoms), 'pdb');
    applyStyle();
    state.viewer.setView(v);
    state.viewer.render();
    if (typeof drawPartner === 'function') drawPartner();
  }

  /* --------------------------------------------------------------- style */
  function applyStyle() {
    if (!state.viewer || !state.atoms) return;
    const v = state.viewer, mode = $('colorMode').value;
    v.setStyle({}, {});
    // labels belong to the current selection; without this they pile up and
    // stay on screen after their residue has been deselected
    v.removeAllLabels();
    labelAnchors.length = 0;
    const legend = $('legend'); legend.innerHTML = ''; legend.classList.remove('on');

    // Every mode paints explicit residue groups. Selecting by chain letter, or
    // by a B-factor comparison, silently matched nothing in some files and the
    // viewer then looked empty.
    const aa = state.res.order.filter((r) => r.isAA && !state.hiddenChains.has(r.chain));
    const paint = (groups) => {
      let drawn = 0;
      for (const g of groups) {
        if (!g.res || !g.res.length) continue;
        const byChain = new Map();
        for (const r of g.res) {
          if (!byChain.has(r.chain)) byChain.set(r.chain, []);
          byChain.get(r.chain).push(r.resi);
        }
        for (const [cid, resis] of byChain) {
          v.addStyle({ chain: cid, resi: resis, hetflag: false }, { cartoon: { color: g.color } });
          drawn += resis.length;
        }
        if (g.label) addLegend(g.label, g.color);
      }
      return drawn;
    };
    const bucket = (value, cuts) => { for (let i = 0; i < cuts.length; i++) if (value > cuts[i]) return i; return cuts.length - 1; };
    $('modeNote').hidden = true;
    let drawn = 0;

    if (mode === 'chain') {
      let i = 0;
      const groups = [];
      for (const [cid, list] of state.chains) {
        if (state.hiddenChains.has(cid)) { i++; continue; }
        groups.push({ color: CHAIN_COLORS[i % CHAIN_COLORS.length], label: t('chain') + ' ' + cid, res: list.filter((r) => r.isAA) });
        i++;
      }
      drawn = paint(groups);
      if (state.chains.size > 1) legend.classList.add('on');
    } else if (mode === 'plddt') {
      const hasData = aa.some((r) => r.bmean > 0);
      if (!hasData) {
        drawn = paint([{ color: '#9aa4ad', res: aa }]);
        showModeNote(t('noPlddt'));
      } else if (state.isAF) {
        const cuts = PLDDT_BANDS.map((x) => x[0]);
        const groups = PLDDT_BANDS.map(([, col, k]) => ({ color: col, label: t(k), res: [] }));
        for (const r of aa) groups[bucket(r.bmean, cuts)].res.push(r);
        drawn = paint(groups);
        legend.classList.add('on');
      } else {
        // A crystallographic B-factor means mobility, not confidence, so it
        // gets its own scale and its own words.
        const vals = aa.map((r) => r.bmean).sort((x, y) => x - y);
        const q = (f) => vals[Math.min(vals.length - 1, Math.floor(vals.length * f))];
        const cuts = [q(0.75), q(0.5), q(0.25), -1];
        const cols = ['#c0392b', '#e8a33d', '#7fa8cf', '#2f5fa0'];
        const labels = [t('mobHigh'), t('mobMid'), t('mobLow'), t('mobVeryLow')];
        const groups = cols.map((c, i) => ({ color: c, label: labels[i], res: [] }));
        for (const r of aa) groups[bucket(r.bmean, cuts)].res.push(r);
        drawn = paint(groups);
        legend.classList.add('on');
        showModeNote(t('bNote'));
      }
    } else if (mode === 'hydro') {
      const cuts = [3, 1.5, 0, -2, -99];
      const cols = ['#c0392b', '#e07b39', '#d8c57a', '#7fa8cf', '#2f5fa0'];
      const names = LANG === 'tr'
        ? ['çok hidrofobik', 'hidrofobik', 'nötr', 'hidrofilik', 'çok hidrofilik']
        : ['very hydrophobic', 'hydrophobic', 'neutral', 'hydrophilic', 'very hydrophilic'];
      const groups = cols.map((c, i) => ({ color: c, label: names[i], res: [] }));
      for (const r of aa) groups[bucket((P.AAPROPS[r.resn] || { kd: 0 }).kd, cuts)].res.push(r);
      drawn = paint(groups);
      legend.classList.add('on');
    } else {
      const cols = { H: '#d94a4a', E: '#e0b429', C: '#9aa4ad' };
      const groups = [
        { color: cols.H, label: t('helix'), res: aa.filter((r) => state.ss.get(r.key) === 'H') },
        { color: cols.E, label: t('sheet'), res: aa.filter((r) => state.ss.get(r.key) === 'E') },
        { color: cols.C, label: t('coil'), res: aa.filter((r) => (state.ss.get(r.key) || 'C') === 'C') }
      ];
      drawn = paint(groups);
      legend.classList.add('on');
    }

    // last resort: if a mode matched nothing, still show the protein
    if (!drawn && aa.length) {
      v.addStyle({ hetflag: false }, { cartoon: { color: '#9aa4ad' } });
      showModeNote(t('modeEmpty'));
    }
    if (!aa.length) {   // ligand-only file: there is no ribbon to draw
      v.addStyle({}, { stick: { radius: 0.2, colorscheme: 'default' } });
      showModeNote(t('noProtein'));
    }

    v.setStyle({ hetflag: true }, { stick: { radius: 0.18, colorscheme: 'default' }, sphere: { scale: 0.26 } });
    for (const cid of state.hiddenChains) v.setStyle({ chain: cid }, {});

    if (state.iface && state.iface.size) {
      const byChain = {};
      for (const [, h] of state.iface) (byChain[h.res.chain] = byChain[h.res.chain] || []).push(h.res.resi);
      for (const cid in byChain) v.addStyle({ chain: cid, resi: byChain[cid], hetflag: false }, { cartoon: { thickness: 1.0 } });
    }

    if (state.rangeHi) {
      const rr = (state.chains.get(state.rangeHi.chain) || [])
        .filter((r) => r.isAA && r.resi >= state.rangeHi.from && r.resi <= state.rangeHi.to);
      if (rr.length) v.addStyle({ chain: state.rangeHi.chain, resi: rr.map((r) => r.resi), hetflag: false },
        { cartoon: { color: '#00b894' }, stick: { radius: 0.14, color: '#00b894' } });
    }

    for (const key of state.sel) {
      const r = state.res.map.get(key);
      if (!r) continue;
      const isFocus = key === state.focus;
      const col = isFocus ? '#ff2d55' : '#ff9500';
      // sticks plus a translucent halo, so a buried residue is still visible
      // through the ribbon
      v.addStyle({ chain: r.chain, resi: r.resi }, { cartoon: { color: col } });
      v.addStyle({ chain: r.chain, resi: r.resi }, { stick: { radius: isFocus ? 0.26 : 0.18, color: col } });
      v.addStyle({ chain: r.chain, resi: r.resi, atom: 'CA' }, { sphere: { scale: isFocus ? 0.55 : 0.4, color: col } });
      const p = r.atoms.CA || r.list[0].xyz;
      v.addLabel(r.resn + r.resi + (state.chains.size > 1 ? ' ' + r.chain : ''), {
        position: { x: p[0], y: p[1], z: p[2] },
        backgroundColor: isFocus ? '#ff2d55' : '#191919', backgroundOpacity: 0.75,
        fontColor: 'white', fontSize: 12, inFront: true
      });
      labelAnchors.push({ key: key, xyz: p });
    }

    if (state.partner && state.partner.pose) { addLegend(t('partnerLbl'), '#8d6e63'); legend.classList.add('on'); }

    // One surface at a time, scoped to the host model: several surfaces with
    // different opacities confuse the renderer.
    try {
      if (v.removeAllSurfaces) v.removeAllSurfaces();
      const sm = $('surfMode') ? $('surfMode').value : 'off';
      const scope = (state.hostModel != null) ? { model: state.hostModel } : {};
      if (sm === 'all') {
        v.addSurface($3Dmol.SurfaceType.VDW, { opacity: 0.6, color: '#9fb6cc' },
          Object.assign({ hetflag: false }, scope), scope);
      } else if (sm === 'sel' && state.sel.length) {
        const byChain = new Map();
        for (const key of state.sel) {
          const r = state.res.map.get(key); if (!r) continue;
          if (!byChain.has(r.chain)) byChain.set(r.chain, []);
          byChain.get(r.chain).push(r.resi);
        }
        for (const [cid, resis] of byChain) {
          const sel = Object.assign({ chain: cid, resi: resis }, scope);
          const pr = v.addSurface($3Dmol.SurfaceType.VDW, { opacity: 0.8, color: '#ff9500' }, sel, scope);
          if (pr && pr.catch) pr.catch(() => { });
        }
      }
    } catch (e) { showModeNote(t('surfFailed')); }

    // setStyle clears the clickable flag, and the pick buffer is only rebuilt
    // on the next render, so both must happen here, in this order.
    v.setClickable({}, true, (atom) => {
      if (atom && atom.resi != null) { pickedThisClick = true; toggleResidue((atom.chain || 'A') + '|' + atom.resi); }
    });
    v.render();
  }

  // A term the panels use, with a short explanation a tap away.
  function term(key, label) {
    if (!(window.GLOSSARY || {})[key]) return label;
    return '<span class="term" data-term="' + key + '">' + label + '</span>';
  }

  function showTerm(title, body, fig, use) {
    $('termTitle').textContent = title;
    $('termBody').textContent = body;
    const f = $('termFig'); f.innerHTML = fig || ''; f.hidden = !fig;
    const u = $('termUse'); u.textContent = use || ''; u.hidden = !use;
    $('termDlg').showModal();
  }

  function showModeNote(msg) {
    const n = $('modeNote'); n.textContent = msg; n.hidden = false;
  }
  // A colouring that says something for this particular file.
  function defaultColorMode() {
    const aa = state.res.order.filter((r) => r.isAA);
    if (state.isAF && aa.some((r) => r.bmean > 0)) return 'plddt';
    if (state.chains.size > 1) return 'chain';
    return 'ss';
  }
  function addLegend(label, color) {
    const d = el('div', 'k'), dot = el('span', 'dot');
    dot.style.background = color; d.appendChild(dot); d.appendChild(el('span', null, label));
    $('legend').appendChild(d);
  }

  /* ----------------------------------------------------------- selection */
  function toggleResidue(key) {
    if (!state.res || !state.res.map.has(key)) return;
    const i = state.sel.indexOf(key);
    if (i >= 0) {
      state.sel.splice(i, 1);
      if (state.focus === key) state.focus = state.sel.length ? state.sel[state.sel.length - 1] : null;
    } else {
      state.sel.push(key); state.focus = key;
    }
    afterSelectionChange(i < 0 ? key : null);
  }
  function focusResidue(key) {
    if (!state.res || !state.res.map.has(key)) return;
    if (state.sel.indexOf(key) < 0) state.sel.push(key);
    state.focus = key;
    afterSelectionChange(key);
  }
  function clearSelection() { state.sel = []; state.focus = null; afterSelectionChange(null); }

  function zoomToResidue(key) {
    const r = state.res.map.get(key);
    if (!r || !state.viewer) return;
    state.viewer.zoomTo({ chain: r.chain, resi: r.resi }, 400);
  }

  function afterSelectionChange(scrollTo) {
    for (const c of document.querySelectorAll('.cell')) {
      c.classList.toggle('sel', state.sel.indexOf(c.dataset.key) >= 0);
      c.classList.toggle('focus', c.dataset.key === state.focus);
    }
    if (scrollTo) {
      const c = document.querySelector('.cell[data-key="' + CSS.escape(scrollTo) + '"]');
      if (c) c.scrollIntoView({ block: 'nearest', inline: 'center' });
    }
    applyStyle(); renderSelBar(); renderResidue(); renderMutate(); retitleResidueTab();
    if (scrollTo && state.autoZoom) zoomToResidue(scrollTo);
    if (document.getElementById('lkSpan')) { renderSpan(); renderFusion(); }
    if (state.focus && ['info', 'iface', 'link'].indexOf(currentTab()) >= 0) selectTab('res');
  }

  function renderSelBar() {
    const bar = $('selBar');
    bar.innerHTML = '';
    if (!state.sel.length) { bar.hidden = true; return; }
    bar.hidden = false;
    bar.appendChild(el('span', 'muted small', t('selected') + ' (' + state.sel.length + ')'));
    for (const key of state.sel) {
      const r = state.res.map.get(key); if (!r) continue;
      const chip = el('button', 'chip' + (key === state.focus ? ' on' : ''),
        r.resn + r.resi + (state.chains.size > 1 ? ' ' + r.chain : '') + '  ×');
      chip.title = t('selHint');
      chip.onclick = () => { if (key === state.focus) toggleResidue(key); else focusResidue(key); };
      bar.appendChild(chip);
    }
    const clr = el('button', 'chip clear', '× ' + t('clearAll'));
    clr.onclick = clearSelection;
    bar.appendChild(clr);
  }

  /* -------------------------------------------------------------- panels */
  function showWelcome() {
    const b = $('infoBody'); b.innerHTML = '';
    b.appendChild(el('p', 'muted', t('openExamples')));
    b.appendChild(demoButtons());
    b.appendChild(el('p', 'muted small', t('demoNote')));
    const row = el('div', 'row wrap gap'); row.style.marginTop = '12px';
    const nw = el('button', null, t('menuLoad')); nw.onclick = openLoad; row.appendChild(nw);
    b.appendChild(row);
  }

  function demoButtons() {
    const wrap = el('div');
    for (const d of DEMOS) {
      const btn = el('button', 'demo', t(d.key));
      btn.onclick = () => loadDemo(d.id);
      wrap.appendChild(btn);
    }
    return wrap;
  }

  async function loadDemo(name) {
    if ($('loadDlg').open) $('loadDlg').close();
    busy(true); banner(t('loadingExample'));
    try {
      const PDBID = { '1hvr': '1HVR', adk: '4AKE' };
      let txt = (window.DEMO_FILES && window.DEMO_FILES[name]) || null;
      if (!txt) {
        // bundled copy first, then the original entry at RCSB
        try { txt = await NET.text('demo/' + name + '.pdb'); }
        catch (_) { txt = await NET.text('https://files.rcsb.org/download/' + PDBID[name] + '.pdb'); }
      }
      ingest(txt, {
        demo: name,
        titleKey: name === '1hvr' ? 'demo1hvr' : 'demoAdk',
        accession: name.toUpperCase(), sourceLabel: 'RCSB PDB'
      });
    } catch (e) { banner(t('demoFailed', e.message), true); }
    busy(false);
  }

  function renderInfo() {
    if (!state.atoms) { showWelcome(); return; }
    const b = $('infoBody'); b.innerHTML = '';
    const m = state.meta || {};
    const aa = state.res.order.filter((r) => r.isAA);
    const het = state.res.order.filter((r) => r.het && r.resn !== 'HOH');
    const tb = el('table', 'kv');
    const add = (k, v) => { const tr = el('tr'); const kc = el('td'); kc.innerHTML = k; tr.appendChild(kc); const td = el('td'); if (v instanceof Node) td.appendChild(v); else td.innerHTML = v; tr.appendChild(td); tb.appendChild(tr); };
    const title = m.titleKey ? t(m.titleKey) : m.title;   // examples follow the language
    if (title) add(t('record'), title);
    if (m.accession) add(t('accession'), m.accession);
    add(t('source'), m.sourceLabel || t('localFile'));

    // chains, and whether they are copies of one another
    const ci = state.chainInfo;
    let chainTxt = [...state.chains.keys()].join(', ');
    if (ci && ci.groups.length) {
      const big = ci.groups.slice().sort((a, c) => c.ids.length - a.ids.length)[0];
      if (big.ids.length > 1 && ci.groups.length === 1) {
        const word = big.ids.length === 2 ? t('homodimer') : big.ids.length === 3 ? t('homotrimer') : t('homoN', big.ids.length);
        chainTxt += ' — ' + t('identicalChains', big.ids.length, word);
      } else if (ci.groups.length > 1) {
        chainTxt += ' — ' + t('distinctChains') + ', ' + t('chainLens', ci.groups.map((g) => g.ids.join('/') + ':' + g.seq.length).join(', '));
      }
    }
    add(term('homodimer', t('chainsLbl')), chainTxt);
    add(t('aminoAcids'), String(aa.length));
    add(t('atomsLbl'), String(state.atoms.length));
    if (het.length) {
      const wrap = el('div');
      for (const h of het.slice(0, 12)) {
        const info = ligandInfo(h.resn);
        const line = el('button', 'hetline');
        line.innerHTML = '<b>' + h.resn + ' ' + h.resi + (state.chains.size > 1 ? ' · ' + h.chain : '') + '</b> — ' + info.name;
        line.onclick = () => focusResidue(h.key);
        wrap.appendChild(line);
      }
      if (het.length > 12) wrap.appendChild(el('span', 'muted small', '+' + (het.length - 12)));
      add(t('ligands'), wrap);
    }
    const mean = aa.length ? aa.reduce((s, r) => s + r.bmean, 0) / aa.length : 0;
    if (state.isAF) add(term('plddt', t('meanPlddt')), fmt(mean, 1) + '  (' + t(mean > 90 ? 'veryHigh' : mean > 70 ? 'high' : mean > 50 ? 'low' : 'veryLow') + ')');
    else if (mean) add(term('bfactor', t('meanB')), fmt(mean, 1) + ' Å²');
    if (state.iface.size) add(t('ifaceResidues'), String(state.iface.size));
    b.appendChild(tb);
    b.appendChild(el('p', 'note', t('chainsExplain')));
    if (typeof renderChainIdentities === 'function') renderChainIdentities(b);
    if (typeof renderAnnotations === 'function') renderAnnotations(b);

    const row = el('div', 'row wrap gap'); row.style.marginTop = '12px';
    const cp = el('button', 'ghost sm', t('copyPdb'));
    cp.onclick = async () => {
      try { await navigator.clipboard.writeText(toPDB(state.atoms)); cp.textContent = t('copied'); }
      catch (e) { cp.textContent = t('copyFailed'); }
      setTimeout(() => { cp.textContent = t('copyPdb'); }, 1600);
    };
    row.appendChild(cp);
    const nw = el('button', 'ghost sm', t('newStructure')); nw.onclick = openLoad; row.appendChild(nw);
    const cl = el('button', 'ghost sm', t('closeStructure')); cl.onclick = closeStructure; row.appendChild(cl);
    b.appendChild(row);

    if (state.muts.size) {
      const n = el('p', 'small'); n.style.marginTop = '10px';
      n.innerHTML = '<span class="pill bad">' + t('mutationActive') + '</span> ' +
        [...state.muts.values()].map((m) => m.fromResn + m.resi + m.toResn).join(', ') + ' — ' + t('mutShown');
      b.appendChild(n);
    }
  }

  function renderSeq() {
    const wrap = $('seqChains'); wrap.innerHTML = '';
    if (!state.chains) { $('seqStrip').hidden = true; return; }
    $('seqStrip').hidden = false;
    $('seqToggle').hidden = false;
    $('seqToggleText').textContent = t('sequence');
    $('seqToggle').setAttribute('aria-expanded', state.seqCollapsed ? 'false' : 'true');
    $('seqToggle').classList.toggle('closed', !!state.seqCollapsed);
    wrap.hidden = !!state.seqCollapsed;
    $('seqLegend').hidden = !!state.seqCollapsed;
    if (state.seqCollapsed) return;
    for (const [cid, list] of state.chains) {
      const aa = list.filter((r) => r.isAA);
      if (!aa.length) continue;
      // a ruler above the letters, so a residue can be found by its number
      const rul = el('div', 'seqrow');
      rul.appendChild(el('span', 'cid', ''));
      const ruler = el('div', 'ruler');
      for (const r of aa) {
        const m = el('i', null, (r.resi % 10 === 0) ? String(r.resi) : '');
        ruler.appendChild(m);
      }
      rul.appendChild(ruler); wrap.appendChild(rul);

      const row = el('div', 'seqrow');
      const nm = moleculeName(cid, true);
      const cidBtn = el('button', 'cid cidbtn' + (state.hiddenChains.has(cid) ? ' off' : ''), nm);
      cidBtn.title = t('toggleChain') + (nm === cid ? '' : ' (' + cid + ')');
      cidBtn.onclick = () => {
        if (state.hiddenChains.has(cid)) state.hiddenChains.delete(cid); else state.hiddenChains.add(cid);
        applyStyle(); renderSeq();
      };
      row.appendChild(cidBtn);
      const cells = el('div', 'cells');
      for (const r of aa) {
        const c = el('div', 'cell', r.one);
        c.title = r.resn + r.resi + ' (' + cid + ')';
        c.dataset.key = r.key;
        if (state.iface.has(r.key)) c.classList.add('iface');
        if (state.muts.has(r.key)) c.classList.add('mut');
        if (state.sel.indexOf(r.key) >= 0) c.classList.add('sel');
        if (state.focus === r.key) c.classList.add('focus');
        c.onclick = () => toggleResidue(r.key);
        cells.appendChild(c);
      }
      row.appendChild(cells); wrap.appendChild(row);
    }
    // the partner's own sequence, so its attachment point can be picked here
    if (state.partner) {
      const pr = state.partner;
      for (const [cid, list] of pr.chains) {
        const aa = list.filter((r) => r.isAA);
        if (!aa.length) continue;
        const row = el('div', 'seqrow partnerrow');
        row.appendChild(el('span', 'cid', pr.short || (pr.label || '').split(/\s+[—–-]\s+/)[0] || cid));
        const cells = el('div', 'cells');
        const cur = parseInt($('fuRes').value, 10);
        for (const r of aa) {
          const c = el('div', 'cell pcell' + (r.resi === cur ? ' sel' : ''), r.one);
          c.title = r.resn + r.resi;
          c.onclick = () => {
            $('fuRes').value = r.resi;
            renderSeq();
            if (typeof renderFusion === 'function') renderFusion();
          };
          cells.appendChild(c);
        }
        row.appendChild(cells); wrap.appendChild(row);
        break;   // one chain is enough: a fusion attaches to one end
      }
    }

    // what the marks on the strip mean
    const lg = $('seqLegend'); lg.innerHTML = '';
    const mark = (cls, label) => {
      const s = el('span'); const sw = el('i', 'sw ' + cls, 'A'); sw.style.fontStyle = 'normal';
      s.appendChild(sw); s.appendChild(el('span', null, label)); lg.appendChild(s);
    };
    if (state.iface.size) mark('iface', t('legIface'));
    mark('sel', t('legSelected'));
    mark('focus', t('legFocus'));
    if (state.muts.size) mark('mut', t('legMutated'));
  }

  function residueEnvironment(r, cut) {
    cut = cut || 4.5;
    const seen = new Map();
    for (const a of r.list) {
      for (const i of state.grid.near(a.xyz, cut)) {
        const o = state.grid.atoms[i];
        if (o.res === r) continue;
        if (o.res.chain === r.chain && Math.abs(o.res.resi - r.resi) === 1) continue;
        const d = P.dist(a.xyz, o.xyz), k = o.res.key;
        if (!seen.has(k) || seen.get(k).d > d) seen.set(k, { res: o.res, d });
      }
    }
    return [...seen.values()].sort((x, y) => x.d - y.d);
  }

  function burialOf(r) {
    const side = P.sidechainAtomNames(r.resn);
    const sasa = P.atomSASA(r.list, state.grid, 1.4);
    const max = P.MAXASA[r.resn];
    return {
      total: sasa.total, rel: max ? sasa.total / max : null,
      side: sasa.per.filter((p) => side.indexOf(p.atom.name) >= 0).reduce((s, p) => s + p.area, 0),
      bb: sasa.per.filter((p) => ['N', 'CA', 'C', 'O'].indexOf(p.atom.name) >= 0).reduce((s, p) => s + p.area, 0)
    };
  }

  function renderResidue() {
    const r = state.focus && state.res ? state.res.map.get(state.focus) : null;
    $('resEmpty').hidden = !!r; $('resBody').hidden = !r;
    if (!r) return;
    const b = $('resBody'); b.innerHTML = '';
    if (r.het) { renderLigand(b, r); return; }
    b.appendChild(el('h3', null, r.resn + ' ' + r.resi + (state.chains.size > 1 ? '  ·  ' + t('chain') + ' ' + r.chain : '')));

    const pr = P.AAPROPS[r.resn], bur = r.isAA ? burialOf(r) : null;
    const tb = el('table', 'kv');
    const add = (k, v) => { const tr = el('tr'); const kc = el('td'); kc.innerHTML = k; tr.appendChild(kc); const td = el('td'); if (v instanceof Node) td.appendChild(v); else td.textContent = v; tr.appendChild(td); tb.appendChild(tr); };
    if (pr) {
      add(term('aaclass', t('classLbl')), pr.cls + (pr.charge ? '  (' + t('charge') + ' ' + (pr.charge > 0 ? '+' : '') + pr.charge + ')' : ''));
      add(term('volume', t('volume')), fmt(pr.vol, 1) + ' Å³');
      add(term('hydropathy', t('hydropathy')), fmt(pr.kd, 1));
    }
    if (state.isAF) add(term('plddt', t('plddt')), fmt(r.bmean, 1));
    else if (r.bmean) add(term('bfactor', t('bfactor')), fmt(r.bmean, 1) + ' Å²');
    add(term('ss', t('secStructure')), t({ H: 'helix', E: 'sheet', C: 'coil' }[state.ss.get(r.key) || 'C']));
    if (bur) {
      const wrap = el('div');
      wrap.appendChild(el('span', null, fmt(bur.total, 0) + ' Å²' + (bur.rel != null ? '  ·  ' + t('relative') + ' ' + Math.round(bur.rel * 100) + '%' : '')));
      if (bur.rel != null) { const bar = el('div', 'bar'), i = el('i'); i.style.width = Math.min(100, bur.rel * 100) + '%'; bar.appendChild(i); wrap.appendChild(bar); }
      add(term('sasa', t('sasaLbl')), wrap);
      add(term('burialstate', t('stateLbl')), bur.rel == null ? '—' : t(bur.rel < 0.09 ? 'buried' : bur.rel < 0.25 ? 'partlyBuried' : 'exposed'));
    }
    if (state.iface.has(r.key)) add(term('interface', t('atInterface')), t('yesNearest', fmt(state.iface.get(r.key).minD, 2)));
    if (r.isAA) {
      const chis = P.measureChis(r), ks = Object.keys(chis);
      if (ks.length) add(term('chi', t('chiAngles')), ks.map((k) => 'χ' + k + ' ' + fmt(chis[k], 0) + '°').join(',  '));
    }
    b.appendChild(tb);

    if (typeof featuresAt === 'function') {
      const fs = featuresAt(r.resi);
      if (fs.length) {
        const row = el('p', 'small'); row.style.margin = '8px 0 0';
        row.innerHTML = fs.map((f) => '<span class="ftag ' + ((FEATURE_STYLE[f.type] || {}).cls || 'reg') + '">' +
          featureLabel(f) + '</span>').join(' ');
        b.appendChild(row);
      }
      if (isTransmembrane(r.resi)) {
        const w = el('p', 'small warnbox'); w.textContent = t('tmResidue'); b.appendChild(w);
      }
    }

    const env = residueEnvironment(r, 4.5);
    b.appendChild(el('h3', null, t('neighbours')));
    if (!env.length) b.appendChild(el('p', 'muted small', t('noNeighbours')));
    else {
      const tt = el('table', 'data');
      tt.innerHTML = '<tr><th>' + t('residue') + '</th><th>' + t('chain') + '</th><th>' + t('distance') + '</th></tr>';
      for (const e of env.slice(0, 14)) {
        const tr = el('tr', 'click');
        tr.innerHTML = '<td>' + e.res.resn + ' ' + e.res.resi + '</td><td>' + e.res.chain + '</td><td>' + fmt(e.d, 2) + ' Å</td>';
        tr.onclick = () => focusResidue(e.res.key);
        tt.appendChild(tr);
      }
      b.appendChild(tt);
    }
    const mb = el('button', null, t('mutateThis'));
    mb.style.marginTop = '12px'; mb.onclick = () => selectTab('mut');
    b.appendChild(mb);
    b.appendChild(el('p', 'note', t('resNote')));
  }

  /* -------------------------------------------------------------- ligands */
  function ligandInfo(code) {
    const e = (window.LIGAND_INFO || {})[code];
    const pair = e ? (e[LANG] || e.en) : (window.LIGAND_FALLBACK[LANG] || window.LIGAND_FALLBACK.en);
    return { name: pair[0], text: pair[1], known: !!e };
  }

  function renderLigand(b, r) {
    const info = ligandInfo(r.resn);
    b.appendChild(el('h3', null, info.name));
    const tb = el('table', 'kv');
    const add = (k, v) => { const tr = el('tr'); const kc = el('td'); kc.innerHTML = k; tr.appendChild(kc); tr.appendChild(el('td', null, v)); tb.appendChild(tr); };
    add(t('pdbCode'), r.resn);
    add(t('residueNo'), String(r.resi) + (state.chains.size > 1 ? '  ·  ' + t('chain') + ' ' + r.chain : ''));
    add(t('atomsLbl'), String(r.list.length));
    add(t('kind'), info.known ? t('knownHet') : t('unknownHet'));
    b.appendChild(tb);
    const pp = el('p', 'small', info.text); b.appendChild(pp);

    // which residues it touches: that is what a ligand is for
    const env = residueEnvironment(r, 4.5);
    b.appendChild(el('h3', null, t('bindingResidues')));
    if (!env.length) b.appendChild(el('p', 'muted small', t('noNeighbours')));
    else {
      const tt = el('table', 'data');
      tt.innerHTML = '<tr><th>' + t('residue') + '</th><th>' + t('chain') + '</th><th>' + t('distance') + '</th></tr>';
      for (const e of env.slice(0, 16)) {
        const tr = el('tr', 'click');
        tr.innerHTML = '<td>' + e.res.resn + ' ' + e.res.resi + '</td><td>' + e.res.chain + '</td><td>' + fmt(e.d, 2) + ' Å</td>';
        tr.onclick = () => focusResidue(e.res.key);
        tt.appendChild(tr);
      }
      b.appendChild(tt);
    }
    b.appendChild(el('p', 'note', t('ligandNote')));
  }

  /* ------------------------------------------------------------ mutation */
  const AA_ORDER = ['G', 'A', 'V', 'L', 'I', 'P', 'F', 'W', 'M', 'C', 'S', 'T', 'Y', 'N', 'Q', 'D', 'E', 'K', 'R', 'H'];

  function renderMutate() {
    const r = state.focus && state.res ? state.res.map.get(state.focus) : null;
    const ok = r && r.isAA;
    $('mutEmpty').textContent = (r && r.het) ? t('notAminoAcid') : t('mutEmpty');
    $('mutEmpty').hidden = !!ok || state.muts.size > 0;
    $('mutBody').hidden = !ok && !state.muts.size;
    const b = $('mutBody'); b.innerHTML = '';

    // every mutation in place, at the top, each one revertible on its own
    if (state.muts.size) {
      const head = el('div', 'row wrap gap mutlist');
      head.appendChild(el('span', 'muted small', t('activeMutations') + ' (' + state.muts.size + ')'));
      for (const [key, m] of state.muts) {
        const chip = el('button', 'chip mutchip' + (key === state.focus ? ' on' : ''),
          m.fromResn + m.resi + m.toResn + (state.chains.size > 1 ? ' ' + m.chain : '') + '  ×');
        chip.title = t('revertOne');
        chip.onclick = () => restoreOne(key);
        head.appendChild(chip);
      }
      if (state.muts.size > 1) {
        const all = el('button', 'chip clear', t('revertAll'));
        all.onclick = () => restoreAll();
        head.appendChild(all);
      }
      b.appendChild(head);
    }
    if (!ok) return;

    b.appendChild(el('h3', null, r.resn + r.resi + (state.chains.size > 1 ? ' (' + r.chain + ')' : '') + ' → '));
    const grid = el('div', 'aa');
    const here = state.muts.get(r.key);
    for (const one of AA_ORDER) {
      const three = P.AA1to3[one];
      const btn = el('button', null, one + ' ' + three.charAt(0) + three.slice(1).toLowerCase());
      if (three === (here ? here.fromResn : r.resn)) btn.classList.add('cur');
      if (here && here.toResn === three) btn.classList.add('on');
      btn.onclick = () => (here && here.toResn === three) ? restoreOne(r.key) : doMutate(r, three);
      grid.appendChild(btn);
    }
    b.appendChild(grid);
    if (here) renderMutResult(b, r);
    else b.appendChild(el('p', 'muted small', t('mutPrompt')));
  }

  function doMutate(r, toResn) {
    busy(true);
    setTimeout(() => {
      try {
        if (state.muts.has(r.key)) restoreOne(r.key, true);
        const r2 = state.res.map.get(r.key);
        const bb = { N: r2.atoms.N, CA: r2.atoms.CA, C: r2.atoms.C };
        if (!bb.N || !bb.CA || !bb.C) { banner(t('noBackbone'), true); busy(false); return; }
        const before = {
          resn: r2.resn, burial: burialOf(r2),
          iface: state.iface.has(r2.key) ? [...state.iface.get(r2.key).partners] : []
        };
        const rots = P.rotamers(toResn, bb, state.grid, new Set([r2.key]));
        state.muts.set(r2.key, {
          key: r2.key, resi: r2.resi, chain: r2.chain, fromResn: r2.resn, toResn: toResn,
          rots: rots, idx: 0, before: before, originalAtoms: r2.list.slice()
        });
        applyRotamer(r2.key, 0);
      } catch (e) { banner(t('mutFailed', e.message), true); }
      busy(false);
    }, 10);
  }

  // Swap one residue's side chain for the chosen rotamer, in place.
  function applyRotamer(key, idx) {
    const m = state.muts.get(key); if (!m) return;
    m.idx = idx;
    const rot = m.rots[idx], r = state.res.map.get(key);
    const keepBB = ['N', 'CA', 'C', 'O', 'OXT'];
    const newList = [];
    for (const a of m.originalAtoms) if (keepBB.indexOf(a.name) >= 0) { a.resn = m.toResn; newList.push(a); }
    for (const nm in rot.built) newList.push({
      name: nm, resn: m.toResn, chain: r.chain, resi: r.resi, icode: r.icode,
      xyz: rot.built[nm], b: r.bmean, het: false,
      elem: nm.charAt(0) === 'S' ? 'S' : nm.charAt(0), res: r, built: true
    });
    spliceResidue(r, newList, m.toResn);
    refreshAfterEdit();
  }

  function restoreOne(key, silent) {
    const m = state.muts.get(key); if (!m) return;
    const r = state.res.map.get(key);
    for (const a of m.originalAtoms) a.resn = m.fromResn;
    spliceResidue(r, m.originalAtoms, m.fromResn);
    state.muts.delete(key);
    if (!silent) refreshAfterEdit();
  }
  function restoreAll() {
    for (const key of [...state.muts.keys()]) restoreOne(key, true);
    refreshAfterEdit();
  }

  // Put a residue's new atom list back where the old one was, so the chain
  // stays in order when the structure is written out again.
  function spliceResidue(r, newList, resn) {
    const first = state.atoms.findIndex((a) => a.res === r);
    const rest = state.atoms.filter((a) => a.res !== r);
    state.atoms = rest.slice(0, first).concat(newList, rest.slice(first));
    r.resn = resn; r.one = P.AA3to1[resn] || 'X'; r.list = newList; r.atoms = {};
    for (const a of newList) r.atoms[a.name] = a.xyz;
  }

  function refreshAfterEdit() {
    state.grid = new P.Grid(state.atoms, 5.0);
    if (state.chains.size > 1) state.iface = P.interfaceResidues(state.atoms.filter((a) => !a.het), state.grid, 5.0);
    reloadFromAtoms();
    renderSeq(); renderResidue(); renderMutate(); renderInfo(); renderIface(); renderSelBar();
    if (typeof SESSION !== 'undefined') SESSION.mark();
  }

  function renderMutResult(b, r) {
    const m = state.muts.get(r.key), rot = m.rots[m.idx];
    const pa = P.AAPROPS[m.fromResn], pb = P.AAPROPS[m.toResn];
    const { contacts } = P.clashEnergy(rot.built, state.grid, new Set([m.key]));
    const bad = [];
    for (const c of contacts) {
      if (c.atom.res === r) continue;
      const e1 = c.from.charAt(0) === 'S' ? 'S' : c.from.charAt(0);
      const pol = (e1 === 'N' || e1 === 'O') && (c.atom.elem === 'N' || c.atom.elem === 'O');
      const lim = P.vdw(e1) + P.vdw(c.atom.elem) - (pol ? 1.0 : 0.4);
      if (c.d < lim) bad.push({ from: c.from, atom: c.atom, d: c.d, over: lim - c.d });
    }
    bad.sort((x, y) => y.over - x.over);
    const after = burialOf(r);
    const tb = el('table', 'kv');
    const add = (k, v) => { const tr = el('tr'); const kc = el('td'); kc.innerHTML = k; tr.appendChild(kc); const td = el('td'); td.innerHTML = v; tr.appendChild(td); tb.appendChild(tr); };
    const dv = pb.vol - pa.vol, dk = pb.kd - pa.kd, dq = pb.charge - pa.charge;
    add(term('volume', t('volumeChange')), (dv > 0 ? '+' : '') + fmt(dv, 1) + ' Å³' + (Math.abs(dv) > 40 ? '  <span class="pill bad">' + t('big') + '</span>' : ''));
    add(term('hydropathy', t('hydroChange')), (dk > 0 ? '+' : '') + fmt(dk, 1) + (Math.abs(dk) > 4 ? '  <span class="pill bad">' + t('big') + '</span>' : ''));
    add(term('charge', t('chargeChange')), (dq > 0 ? '+' : '') + fmt(dq, 1) + (dq !== 0 ? '  <span class="pill bad">' + t('chargeChanged') + '</span>' : ''));
    add(term('burialstate', t('burialBeforeAfter')),
      (m.before.burial.rel != null ? Math.round(m.before.burial.rel * 100) + '%' : '—') + ' → ' +
      (after.rel != null ? Math.round(after.rel * 100) + '%' : '—'));
    add(term('vdw', t('clashLbl')), bad.length ? '<span class="pill bad">' + t('clashCount', bad.length) + '</span>' : '<span class="pill good">' + t('noClash') + '</span>');
    add(term('rotamer', t('chosenRotamer')), (m.idx + 1) + ' / ' + m.rots.length + '  ·  ' +
      Object.keys(rot.chis).map((k) => 'χ' + k + ' ' + fmt(rot.chis[k], 0) + '°').join(', '));
    b.appendChild(tb);

    const nav = el('div', 'row gap'); nav.style.marginTop = '8px';
    const prev = el('button', 'ghost sm', t('prevRot')), next = el('button', 'ghost sm', t('nextRot'));
    prev.disabled = m.idx === 0; next.disabled = m.idx >= m.rots.length - 1;
    prev.onclick = () => applyRotamer(m.key, m.idx - 1); next.onclick = () => applyRotamer(m.key, m.idx + 1);
    nav.appendChild(prev); nav.appendChild(next); b.appendChild(nav);

    if (bad.length) {
      b.appendChild(el('h3', null, t('clashingContacts')));
      const tt = el('table', 'data');
      tt.innerHTML = '<tr><th>' + t('newAtom') + '</th><th>' + t('partner') + '</th><th>' + t('distance') + '</th><th>' + t('overlap') + '</th></tr>';
      for (const c of bad.slice(0, 10)) {
        const tr = el('tr', 'click');
        tr.innerHTML = '<td>' + c.from + '</td><td>' + c.atom.res.resn + c.atom.res.resi +
          (state.chains.size > 1 ? ' ' + c.atom.res.chain : '') + ' · ' + c.atom.name + '</td><td>' +
          fmt(c.d, 2) + ' Å</td><td>' + fmt(c.over, 2) + ' Å</td>';
        tr.onclick = () => focusResidue(c.atom.res.key);
        tt.appendChild(tr);
      }
      b.appendChild(tt);
    }

    if (state.chains.size > 1) {
      const now = new Set(state.iface.has(m.key) ? [...state.iface.get(m.key).partners] : []);
      const before = new Set(m.before.iface);
      const lost = [...before].filter((x) => !now.has(x)), gained = [...now].filter((x) => !before.has(x));
      b.appendChild(el('h3', null, t('ifaceEffect')));
      if (!before.size && !now.size) b.appendChild(el('p', 'muted small', t('notAtInterface')));
      else {
        const p = el('p', 'small');
        p.innerHTML = t('contactsWith') + ': <b>' + before.size + '</b> → <b>' + now.size + '</b>' +
          (lost.length ? '<br>' + t('lost') + ': ' + lost.map(labelOf).join(', ') : '') +
          (gained.length ? '<br>' + t('gained') + ': ' + gained.map(labelOf).join(', ') : '');
        b.appendChild(p);
      }
    }
    b.appendChild(el('p', 'note', t('mutNote')));
  }
  function labelOf(k) { const r = state.res.map.get(k); return r ? r.resn + r.resi + ' (' + r.chain + ')' : k; }

