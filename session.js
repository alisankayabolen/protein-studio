'use strict';
/* session.js — surviving a reload.

   A browser reloads the page for its own reasons: a pull on a scroll that was
   already at the top, a tab evicted from memory, a stray gesture. Losing a
   fusion design halfway through to any of those is not acceptable, so the work
   is written to this browser's own storage as it goes and offered back when
   the page comes up again.

   What is stored is what the work is made of, not the result: which structure
   was open and where it came from, the mutations applied, the linker, the
   partner, what was selected, which tab was in front. Coordinates are not
   stored; they are fetched again from the same source, or read again from the
   bundled copy, and the mutations and the placement are re-applied on top. A
   file the user opened from their own disk cannot be fetched again, so for
   those the text itself is kept when it is small enough to fit.

   Nothing leaves the browser. There is no server here and no account; this is
   the same storage a page uses to remember a dark-mode switch. */

const SESSION = (function () {

  const KEY = 'ps.session.v1';
  const MAX_AGE_MS = 7 * 24 * 60 * 60 * 1000;
  const MAX_TEXT = 1500000;              // a pasted or uploaded structure, if it fits
  let timer = null, restoring = false;

  function snapshot() {
    if (!state.atoms || !state.meta) return null;
    const m = state.meta;
    const src = {
      accession: m.accession || null,
      source: m.source || null,
      demo: m.demo || null,
      title: m.title || null,
      sourceLabel: m.sourceLabel || null
    };
    // Nothing to fetch it back with: keep the text, if it is not enormous.
    if (!src.accession && !src.demo) {
      const txt = state.sourceText || '';
      if (!txt || txt.length > MAX_TEXT) return null;
      src.text = txt;
    }
    const muts = [];
    for (const [, v] of (state.muts || new Map())) {
      muts.push({ key: v.key, resi: v.resi, chain: v.chain, toResn: v.toResn, idx: v.idx || 0 });
    }
    const pr = state.partner;
    return {
      at: Date.now(),
      src: src,
      muts: muts,
      sel: (state.sel || []).slice(0, 200),
      focus: state.focus || null,
      tab: state.tab || 'info',
      colorMode: ($('colorMode') || {}).value || null,
      hidden: [...(state.hiddenChains || [])],
      linker: (($('lkSeq') || {}).value || '').trim(),
      fuRes: (($('fuRes') || {}).value || ''),
      fuWhere: state.fuWhere || 'after',
      fuPartnerWhere: state.fuPartnerWhere || 'after',
      gene: (($('exGene') || {}).value || '').trim(),
      partner: pr ? { acc: pr.acc || null, label: pr.label || null, local: pr.local || null,
                      placed: !!pr.pose } : null
    };
  }

  function save() {
    if (restoring) return;
    try {
      const s = snapshot();
      if (!s) return;
      localStorage.setItem(KEY, JSON.stringify(s));
    } catch (_) { /* storage full or disabled: the app works without it */ }
  }

  // Called from wherever the work changes; the writes are coalesced so that
  // dragging a slider does not hammer storage.
  function mark() {
    if (restoring) return;
    if (timer) clearTimeout(timer);
    timer = setTimeout(save, 1200);
  }

  function stored() {
    try {
      const raw = localStorage.getItem(KEY);
      if (!raw) return null;
      const s = JSON.parse(raw);
      if (!s || !s.at || (Date.now() - s.at) > MAX_AGE_MS) return null;
      if (!s.src || (!s.src.accession && !s.src.demo && !s.src.text)) return null;
      return s;
    } catch (_) { return null; }
  }

  function clear() { try { localStorage.removeItem(KEY); } catch (_) { } }

  function describe(s) {
    const n = s.src.title || s.src.accession || s.src.demo || t('savedWork');
    const bits = [n];
    if (s.muts && s.muts.length) bits.push(t('nMutations', s.muts.length));
    if (s.partner) bits.push(t('withPartner', s.partner.label || s.partner.acc || ''));
    return bits.join(' · ');
  }

  /* Offer it rather than take it: coming back to a half-finished design is
     usually what you want, but not always, and restoring without asking would
     make a fresh start impossible. */
  function offer() {
    const s = stored();
    if (!s) return;
    const bar = $('resumeBar');
    if (!bar) return;
    bar.innerHTML = '';
    bar.hidden = false;
    const txt = el('span', 'resumetext');
    txt.innerHTML = '<b>' + t('resumeTitle') + '</b> <span class="muted small">' + describe(s) + '</span>';
    const go = el('button', 'sm', t('resumeGo'));
    const no = el('button', 'ghost sm', t('resumeNo'));
    go.onclick = () => { bar.hidden = true; restore(s); };
    no.onclick = () => { bar.hidden = true; clear(); };
    bar.appendChild(txt); bar.appendChild(go); bar.appendChild(no);
  }

  async function restore(s) {
    restoring = true;
    busy(true);
    try {
      banner(t('resuming'));
      if (s.src.demo) await loadDemo(s.src.demo);
      else if (s.src.source === 'pdb' && s.src.accession) await loadPDBID(s.src.accession);
      else if (s.src.accession) await loadAlphaFold(s.src.accession, null);
      else if (s.src.text) ingest(s.src.text, { title: s.src.title, sourceLabel: s.src.sourceLabel });
      for (let i = 0; i < 60 && !state.atoms; i++) await new Promise((r) => setTimeout(r, 100));
      if (!state.atoms) throw new Error(t('resumeNoStructure'));

      if (s.colorMode && $('colorMode')) { $('colorMode').value = s.colorMode; }
      for (const c of (s.hidden || [])) state.hiddenChains.add(c);
      if ($('lkSeq') && s.linker) { $('lkSeq').value = s.linker; $('lkSeq').dispatchEvent(new Event('input')); }
      state.fuWhere = s.fuWhere || 'after';
      state.fuPartnerWhere = s.fuPartnerWhere || 'after';
      if ($('fuWhere')) $('fuWhere').value = state.fuWhere;
      if ($('fuPartnerWhere')) $('fuPartnerWhere').value = state.fuPartnerWhere;

      // mutations go back on one at a time, with the rotamer that was chosen
      let missed = 0;
      for (const m of (s.muts || [])) {
        const r = state.res.map.get(m.key) ||
          state.res.order.find((x) => x.isAA && x.resi === m.resi && x.chain === m.chain);
        if (!r) { missed++; continue; }
        try {
          doMutate(r, m.toResn);
          if (m.idx) applyRotamer(r.key, m.idx);
        } catch (_) { missed++; }
      }

      if (s.partner) {
        try {
          if (s.partner.local) await loadLocalPartner(s.partner.local);
          else if (s.partner.acc) await loadPartner(s.partner.acc);
          if ($('fuRes') && s.fuRes) $('fuRes').value = s.fuRes;
        } catch (_) { }
      }

      if (s.focus && state.res.map.get(s.focus)) focusResidue(s.focus);
      if (s.gene && $('exGene')) $('exGene').value = s.gene;
      if (s.tab) selectTab(s.tab);

      // Placement is re-run rather than stored: it is derived from the
      // coordinates and the junction, so running it again gives the same pose
      // and avoids keeping a transform that might not match what was fetched.
      if (s.partner && s.partner.placed && state.partner && state.focus) {
        // give the partner's own rendering a moment to settle first
        await new Promise((r) => setTimeout(r, 500));
        try { placeFusion(); } catch (_) { }
        for (let i = 0; i < 60 && !(state.partner && state.partner.pose); i++) {
          await new Promise((r) => setTimeout(r, 100));
        }
      }
      banner(missed ? t('resumedPartly', missed) : t('resumed'));
    } catch (e) {
      banner(t('resumeFailed', e.message), true);
    }
    busy(false);
    restoring = false;
    mark();
  }

  function bind() {
    // the moments a browser is most likely to take the page away
    window.addEventListener('pagehide', save);
    window.addEventListener('beforeunload', save);
    document.addEventListener('visibilitychange', () => { if (document.hidden) save(); });
    setInterval(() => { if (state.atoms) save(); }, 20000);
  }

  // This file is parsed after the app's own start-up has run, so it starts
  // itself rather than being called from there.
  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', () => { bind(); offer(); });
  } else {
    bind(); offer();
  }

  return { mark: mark, save: save, offer: offer, clear: clear, bind: bind, stored: stored };
})();
