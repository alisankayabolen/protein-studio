'use strict';
/* annot.js — what the regions of a chain actually are.
   UniProt tells us about an AlphaFold model; RCSB tells us which protein each
   chain of a PDB entry is. Both are fetched after the structure is on screen,
   so a slow or failed lookup never blocks the viewer. */

const FEATURE_STYLE = {
  'Signal': { cls: 'sig', key: 'ftSignal' },
  'Transmembrane': { cls: 'tm', key: 'ftTransmem' },
  'Intramembrane': { cls: 'tm', key: 'ftIntramem' },
  'Topological domain': { cls: 'topo', key: 'ftTopo' },
  'Domain': { cls: 'dom', key: 'ftDomain' },
  'Region': { cls: 'reg', key: 'ftRegion' },
  'Short linear motif': { cls: 'mot', key: 'ftMotif' },
  'Motif': { cls: 'mot', key: 'ftMotif' },
  'Chain': { cls: 'chain', key: 'ftChain' },
  'Peptide': { cls: 'chain', key: 'ftPeptide' },
  'Propeptide': { cls: 'chain', key: 'ftPropep' },
  'Binding site': { cls: 'site', key: 'ftBinding' },
  'Active site': { cls: 'site', key: 'ftActive' },
  'Disulfide bond': { cls: 'ss', key: 'ftDisulfide' },
  'Glycosylation': { cls: 'mod', key: 'ftGlyco' },
  'Lipidation': { cls: 'mod', key: 'ftLipid' },
  'Modified residue': { cls: 'mod', key: 'ftModified' }
};
const FEATURE_ORDER = ['Chain', 'Peptide', 'Propeptide', 'Signal', 'Transmembrane', 'Intramembrane',
  'Topological domain', 'Domain', 'Region', 'Short linear motif', 'Motif', 'Active site',
  'Binding site', 'Disulfide bond', 'Glycosylation', 'Lipidation', 'Modified residue'];

async function fetchUniProtAnnotations(acc) {
  const fields = ['ft_signal', 'ft_transmem', 'ft_intramem', 'ft_topo_dom', 'ft_domain', 'ft_region',
    'ft_motif', 'ft_chain', 'ft_peptide', 'ft_propep', 'ft_binding', 'ft_act_site', 'ft_disulfid',
    'ft_carbohyd', 'ft_lipid', 'ft_mod_res', 'cc_subcellular_location', 'protein_name',
    'gene_names', 'organism_name', 'sequence'].join(',');
  const d = await NET.json('https://rest.uniprot.org/uniprotkb/' + acc + '.json?fields=' + fields);
  const feats = [];
  for (const f of (d.features || [])) {
    const st = f.location && f.location.start ? f.location.start.value : null;
    const en = f.location && f.location.end ? f.location.end.value : null;
    if (!st) continue;
    feats.push({
      type: f.type, start: st, end: en || st,
      desc: f.description || ((f.ligand && f.ligand.name) ? f.ligand.name : '')
    });
  }
  let loc = '';
  for (const c of (d.comments || [])) {
    if (c.commentType === 'SUBCELLULAR LOCATION' && c.subcellularLocations) {
      loc = c.subcellularLocations.map((x) => (x.location || {}).value).filter(Boolean).join(', ');
      break;
    }
  }
  const gn = (d.genes || [])[0] || {};
  return {
    acc: acc, features: feats, location: loc, length: (d.sequence || {}).length,
    gene: (gn.geneName || {}).value || null,
    organism: (d.organism || {}).scientificName || null,
    protein: (((d.proteinDescription || {}).recommendedName || {}).fullName || {}).value || null
  };
}

// Which protein is each chain of a PDB entry, and which part of it.
async function fetchPDBChains(id) {
  const entry = await NET.json('https://data.rcsb.org/rest/v1/core/entry/' + id);
  const title = ((entry.struct || {}).title) || '';
  const ids = ((entry.rcsb_entry_container_identifiers || {}).polymer_entity_ids) || [];
  const chains = {};
  for (const eid of ids) {
    let e = null;
    try { e = await NET.json('https://data.rcsb.org/rest/v1/core/polymer_entity/' + id + '/' + eid); }
    catch (_) { continue; }
    const name = ((e.rcsb_polymer_entity || {}).pdbx_description) || '';
    const org = ((e.rcsb_entity_source_organism || [])[0] || {}).scientific_name || '';
    const auth = ((e.rcsb_polymer_entity_container_identifiers || {}).auth_asym_ids) || [];
    let uni = null, range = null;
    for (const al of (e.rcsb_polymer_entity_align || [])) {
      if (al.reference_database_name === 'UniProt') {
        uni = al.reference_database_accession;
        const r = (al.aligned_regions || [])[0];
        if (r) range = [r.ref_beg_seq_id, r.ref_beg_seq_id + r.length - 1];
        break;
      }
    }
    for (const c of auth) chains[c] = { name: name, org: org, uniprot: uni, range: range, entity: eid };
  }
  return { title: title, chains: chains };
}

/* ------------------------------------------------------------- rendering */

function featuresAt(resi) {
  const a = state.annot;
  if (!a || !a.features) return [];
  return a.features.filter((f) => resi >= f.start && resi <= f.end);
}

function isTransmembrane(resi) {
  return featuresAt(resi).some((f) => f.type === 'Transmembrane' || f.type === 'Intramembrane');
}

function featureLabel(f) {
  const st = FEATURE_STYLE[f.type];
  const name = st ? t(st.key) : f.type;
  return f.desc ? name + ': ' + f.desc : name;
}

// A compact list, grouped by kind, each row jumping to its range in the view.
function renderAnnotations(box) {
  const a = state.annot;
  if (!a || !a.features || !a.features.length) return false;
  box.appendChild(el('h3', null, t('annotations')));
  if (a.location) box.appendChild(el('p', 'small muted', t('subcellular') + ': ' + a.location));
  const hasTM = a.features.some((f) => f.type === 'Transmembrane');
  if (hasTM) {
    const w = el('p', 'small warnbox');
    w.textContent = t('tmWarning');
    box.appendChild(w);
  }
  const byType = new Map();
  for (const f of a.features) {
    if (!byType.has(f.type)) byType.set(f.type, []);
    byType.get(f.type).push(f);
  }
  const tb = el('table', 'data');
  tb.innerHTML = '<tr><th>' + t('feature') + '</th><th>' + t('rangeLbl') + '</th></tr>';
  for (const type of FEATURE_ORDER) {
    const list = byType.get(type);
    if (!list) continue;
    for (const f of list.slice(0, 40)) {
      const st = FEATURE_STYLE[type] || { cls: 'reg' };
      const tr = el('tr', 'click');
      tr.innerHTML = '<td><span class="ftag ' + st.cls + '">' + (st.key ? t(st.key) : type) + '</span> ' +
        (f.desc ? '<span class="small">' + f.desc + '</span>' : '') + '</td>' +
        '<td class="mono">' + (f.start === f.end ? f.start : f.start + '–' + f.end) + '</td>';
      tr.onclick = () => zoomToRange(f.start, f.end);
      tb.appendChild(tr);
    }
  }
  box.appendChild(tb);
  box.appendChild(el('p', 'note', t('annotNote')));
  return true;
}

// Chain identities for a PDB entry.
function renderChainIdentities(box) {
  const cm = state.chainMeta;
  if (!cm || !Object.keys(cm).length) return false;
  box.appendChild(el('h3', null, t('chainIdentities')));
  const tb = el('table', 'data');
  tb.innerHTML = '<tr><th>' + t('chain') + '</th><th>' + t('whatItIs') + '</th></tr>';
  for (const cid of Object.keys(cm)) {
    const c = cm[cid];
    const tr = el('tr', 'click');
    tr.innerHTML = '<td class="mono"><b>' + cid + '</b></td><td>' + (c.name || '—') +
      '<br><span class="muted small">' + [c.org, c.uniprot ? c.uniprot + (c.range ? ' ' + c.range[0] + '–' + c.range[1] : '') : ''].filter(Boolean).join('  ·  ') + '</span></td>';
    tr.onclick = () => showTerm(t('chain') + ' ' + cid, (c.name || '') +
      (c.org ? '\n\n' + c.org : '') +
      (c.uniprot ? '\n\nUniProt ' + c.uniprot + (c.range ? ', ' + t('residues') + ' ' + c.range[0] + '–' + c.range[1] : '') : ''), null, null);
    tb.appendChild(tr);
  }
  box.appendChild(tb);
  return true;
}

function zoomToRange(a, z) {
  if (!state.chains) return;
  const cid = state.chains.has('A') ? 'A' : [...state.chains.keys()][0];
  state.rangeHi = { chain: cid, from: a, to: z };
  applyStyle();
  const rr = (state.chains.get(cid) || []).filter((r) => r.isAA && r.resi >= a && r.resi <= z);
  if (rr.length && state.viewer) { state.viewer.zoomTo({ chain: cid, resi: rr.map((r) => r.resi) }); state.viewer.render(); }
}

// Fetched after the structure is drawn; failures are silent on screen.
async function loadAnnotationsFor(meta) {
  state.annot = null; state.chainMeta = null; state.expr = null;
  try {
    if (meta && meta.source === 'alphafold' && meta.accession) {
      state.annot = await fetchUniProtAnnotations(meta.accession);
    } else if (meta && meta.source === 'pdb' && meta.accession) {
      const r = await fetchPDBChains(meta.accession);
      state.chainMeta = r.chains;
      if (r.title) { state.meta.title = r.title; }
      await addGeneNames(state.chainMeta);
    }
  } catch (e) { state.annotError = e.message; }
  renderInfo(); renderResidue();
}


/* A chain is called A or B in the file, which says nothing about what it is.
   One UniProt query turns the accessions the entry maps to into gene symbols,
   so the sequence strip and the binding tab can name the molecules instead of
   their letters. */
async function addGeneNames(chains) {
  if (!chains) return;
  const accs = [...new Set(Object.values(chains).map((c) => c.uniprot).filter(Boolean))];
  if (!accs.length) return;
  try {
    const q = accs.map((a) => 'accession:' + a).join(' OR ');
    const d = await NET.json('https://rest.uniprot.org/uniprotkb/search?query=' +
      encodeURIComponent(q) + '&fields=accession,gene_names&size=' + Math.min(25, accs.length));
    const byAcc = {};
    for (const r of (d.results || [])) {
      const g = ((r.genes || [])[0] || {}).geneName;
      if (g && g.value) byAcc[r.primaryAccession] = g.value;
    }
    for (const c of Object.values(chains)) if (c.uniprot && byAcc[c.uniprot]) c.gene = byAcc[c.uniprot];
  } catch (_) { /* names are a nicety; the app works without them */ }
}

// What to call a chain on screen: its gene symbol where one is known, else the
// letter the file uses. The letter is kept alongside when several chains share
// a gene, as in a homodimer, so the two can still be told apart.
function moleculeName(cid, withLetter) {
  const m = (state.chainMeta || {})[cid];
  let g = (m && (m.gene || null)) || null;
  if (!g && state.annot && state.annot.gene && state.chains && state.chains.size === 1) g = state.annot.gene;
  if (!g && state.annot && state.annot.gene && !state.chainMeta) g = state.annot.gene;
  if (!g) return cid;
  if (!withLetter) return g;
  let shared = 0;
  for (const c of (state.chains ? state.chains.keys() : [])) {
    const mm = (state.chainMeta || {})[c];
    const gg = (mm && mm.gene) || ((!state.chainMeta && state.annot) ? state.annot.gene : null);
    if (gg === g) shared++;
  }
  return shared > 1 ? g + ' ' + cid : g;
}
