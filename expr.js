'use strict';
/* expr.js — where a protein is expressed, at RNA and at protein level, in
   healthy tissue and in disease, for human and for the mouse orthologue.

   Nothing here is the app's own measurement and nothing is stored in the app.
   Every panel is fetched live from a named public resource when you ask for
   it, and every panel carries that resource's name and a link, because these
   numbers are only as good as their source and you should be able to check
   them. Three resources are used:

     Human Protein Atlas   proteinatlas.org/<ENSG>.json
         RNA by tissue, by single-cell type and by blood cell; protein by
         tissue from antibody staining and mass spectrometry; subcellular
         location; cancer RNA and TCGA prognostics; plasma concentration.
     Ensembl REST          rest.ensembl.org
         gene symbol to stable ID, and the mouse orthologue.
     MGI                   informatics.jax.org
         linked, not fetched: mouse phenotype and expression records.

   The Human Protein Atlas reports only the tissues a gene is *enriched or
   enhanced* in. For a gene expressed everywhere at a similar level those
   per-tissue lists come back empty, which is itself the answer, and the panel
   says so rather than leaving a blank. */

const EXPR = (function () {

  const HPA_URL = (ensg) => 'https://www.proteinatlas.org/' + ensg + '.json';
  const ENS = 'https://rest.ensembl.org';

  async function ensemblGene(sym, species) {
    const r = await NET.json(ENS + '/xrefs/symbol/' + (species || 'homo_sapiens') + '/' +
      encodeURIComponent(sym) + '?content-type=application/json');
    const g = (r || []).find((x) => x.type === 'gene');
    return g ? g.id : null;
  }


  /* The per-gene JSON gives only the tissues a gene is *enriched* in, which is
     empty for anything expressed evenly. The full table lives behind a
     different endpoint that takes one column per tissue, so the app asks for
     the whole list it knows of. Names it gets wrong are dropped silently by
     the server rather than erroring, so a renamed or retired tissue costs that
     one row and nothing else. Verified against the live API: the code
     t_RNA_heart_muscle comes back as "Tissue RNA - heart muscle [nTPM]". */
  const TISSUE_COLS = 't_RNA_adipose_tissue,t_RNA_adrenal_gland,t_RNA_amygdala,t_RNA_appendix,t_RNA_basal_ganglia,t_RNA_bone_marrow,t_RNA_breast,t_RNA_cerebellum,t_RNA_cerebral_cortex,t_RNA_cervix,t_RNA_choroid_plexus,t_RNA_colon,t_RNA_duodenum,t_RNA_endometrium,t_RNA_epididymis,t_RNA_esophagus,t_RNA_fallopian_tube,t_RNA_gallbladder,t_RNA_heart_muscle,t_RNA_hippocampal_formation,t_RNA_hypothalamus,t_RNA_kidney,t_RNA_liver,t_RNA_lung,t_RNA_lymph_node,t_RNA_midbrain,t_RNA_ovary,t_RNA_pancreas,t_RNA_parathyroid_gland,t_RNA_pituitary_gland,t_RNA_placenta,t_RNA_prostate,t_RNA_rectum,t_RNA_retina,t_RNA_salivary_gland,t_RNA_seminal_vesicle,t_RNA_skeletal_muscle,t_RNA_skin,t_RNA_small_intestine,t_RNA_smooth_muscle,t_RNA_spinal_cord,t_RNA_spleen,t_RNA_stomach,t_RNA_testis,t_RNA_thalamus,t_RNA_thymus,t_RNA_thyroid_gland,t_RNA_tongue,t_RNA_tonsil,t_RNA_urinary_bladder,t_RNA_vagina,t_RNA_white_matter,t_RNA_hypophysis,t_RNA_pons_and_medulla';

  /* Protein measured by antibody staining, tissue by tissue. The Atlas
     reports it as a word rather than a number — high, medium, low, not
     detected — so it is kept as the word and only ranked numerically. */
  const PROTEIN_COLS = TISSUE_COLS.replace(/t_RNA_/g, 't_APE_');

  // Cell lines come back a whole cancer type at a time: one column name yields
  // every line of that type, which is how hundreds of them fit in one request.
  const LINE_GROUPS = ['bladder_cancer', 'brain_cancer', 'breast_cancer', 'cervical_cancer', 'colorectal_cancer', 'endometrial_cancer', 'eye_cancer', 'glioma', 'head_and_neck_cancer', 'kidney_cancer', 'leukemia', 'liver_cancer', 'lung_cancer', 'lymphoma', 'mesothelioma', 'myeloma', 'neuroblastoma', 'non-cancerous', 'ovarian_cancer', 'pancreatic_cancer', 'prostate_cancer', 'rhabdoid', 'sarcoma', 'skin_cancer', 'stomach_cancer', 'testis_cancer', 'thyroid_cancer', 'uncategorized', 'uterine_cancer', 'bone_cancer'];
  const LINE_COLS = LINE_GROUPS.map((g) => 'cell_RNA_' + g).join(',');

  const PROT_RANK = { 'high': 3, 'medium': 2, 'low': 1, 'not detected': 0 };

  function pickRecord(rows, sym, ensg) {
    if (!Array.isArray(rows) || !rows.length) return null;
    return rows.find((r) => ensg && r.Ensembl === ensg) ||
           rows.find((r) => String(r.Gene || '').toUpperCase() === sym.toUpperCase()) || rows[0];
  }
  function harvest(rec, re) {
    const out = {};
    if (!rec) return out;
    for (const k of Object.keys(rec)) {
      const m = re.exec(k);
      if (m && rec[k] !== '' && rec[k] != null) out[m[1]] = rec[k];
    }
    return out;
  }
  const dl = (sym, cols) => NET.json('https://www.proteinatlas.org/api/search_download.php?search=' +
    encodeURIComponent(sym) + '&format=json&compress=no&columns=g,eg,' + cols);

  async function fetchTissueTable(sym, ensg) {
    const rec = pickRecord(await dl(sym, TISSUE_COLS), sym, ensg);
    const out = harvest(rec, /^Tissue RNA - (.+) \[nTPM\]$/);
    return Object.keys(out).length ? out : null;
  }

  async function fetchProteinTable(sym, ensg) {
    const rec = pickRecord(await dl(sym, PROTEIN_COLS), sym, ensg);
    const out = harvest(rec, /^Tissue Annotation \(IH\) - (.+)$/);
    return Object.keys(out).length ? out : null;
  }

  async function fetchCellLines(sym, ensg) {
    const rec = pickRecord(await dl(sym, LINE_COLS), sym, ensg);
    const out = harvest(rec, /^Cell line RNA - (.+) \[nTPM\]$/);
    return Object.keys(out).length ? out : null;
  }

  async function mouseOrtholog(sym) {
    const r = await NET.json(ENS + '/homology/symbol/human/' + encodeURIComponent(sym) +
      '?content-type=application/json;target_species=mouse;type=orthologues;format=condensed');
    const d = ((r || {}).data || [])[0];
    const h = ((d || {}).homologies || [])[0];
    if (!h) return null;
    let sym2 = null, desc = null;
    try {
      const look = await NET.json(ENS + '/lookup/id/' + h.id + '?content-type=application/json');
      sym2 = look.display_name || null; desc = look.description || null;
    } catch (_) { }
    return { id: h.id, symbol: sym2, description: desc, type: h.type };
  }

  // One live lookup. Each source is caught on its own so that one being
  // unreachable does not empty the whole tab.
  async function load(sym) {
    const out = { symbol: sym, errors: {} };
    try { out.ensg = await ensemblGene(sym, 'homo_sapiens'); }
    catch (e) { out.errors.ensembl = e.message; }
    if (out.ensg) {
      try { out.hpa = await NET.json(HPA_URL(out.ensg)); }
      catch (e) { out.errors.hpa = e.message; }
    }
    try { out.tissues = await fetchTissueTable(sym, out.ensg); }
    catch (e) { out.errors.tissues = e.message; }
    try { out.protein = await fetchProteinTable(sym, out.ensg); }
    catch (e) { out.errors.protein = e.message; }
    try { out.lines = await fetchCellLines(sym, out.ensg); }
    catch (e) { out.errors.lines = e.message; }
    try { out.mouse = await mouseOrtholog(sym); }
    catch (e) { out.errors.mouse = e.message; }
    return out;
  }

  /* ------------------------------------------------------------ rendering */

  const num = (v) => { const x = parseFloat(String(v).replace(/,/g, '')); return isFinite(x) ? x : null; };

  // A dictionary of name -> value as a ranked bar list. Returns null when the
  // source gave nothing, so the caller can say why instead of drawing nothing.
  function bars(dict, unit, max, relative) {
    if (!dict || typeof dict !== 'object') return null;
    const rows = Object.keys(dict).map((k) => ({ k: k, v: num(dict[k]) }))
      .filter((r) => r.v != null).sort((a, b) => b.v - a.v);
    if (!rows.length) return null;
    const cap = max || 12;
    const hi = rows[0].v || 1;
    const box = el('div', 'bars');
    const draw1 = (r, hidden) => {
      const line = el('div', 'barrow' + (hidden ? ' extra' : ''));
      if (hidden) line.hidden = true;
      const lab = el('span', 'barlab', r.k);
      const track = el('span', 'bartrack');
      const fill = el('span', 'barfill');
      fill.style.width = Math.max(2, Math.round(100 * r.v / hi)) + '%';
      track.appendChild(fill);
      const val = el('span', 'barval', relative
        ? Math.round(100 * r.v / hi) + '%'
        : (r.v >= 100 ? Math.round(r.v) : r.v.toFixed(1)) + (unit ? ' ' + unit : ''));
      line.appendChild(lab); line.appendChild(track); line.appendChild(val);
      box.appendChild(line);
    };
    rows.forEach((r, i) => draw1(r, i >= cap));
    if (rows.length > cap) {
      // The rest is there, just folded: a long list buries the top of it, and
      // the top is what the reader came for.
      let open = false;
      const more = el('button', 'ghost sm', t('showMore', rows.length - cap));
      more.onclick = () => {
        open = !open;
        for (const e of box.querySelectorAll('.barrow.extra')) e.hidden = !open;
        more.textContent = open ? t('showLess') : t('showMore', rows.length - cap);
      };
      box.appendChild(more);
    }
    return box;
  }

  /* The Atlas's own verdicts arrive as English category names. They are the
     source's words, so they are shown as written, with a plain explanation
     beside them — these categories decide how the whole panel should be read
     and they are not self-explanatory. */
  const HPA_TERMS = {
    'tissue enriched': 'hpaEnriched', 'group enriched': 'hpaGroup',
    'tissue enhanced': 'hpaEnhanced', 'low tissue specificity': 'hpaLowSpec',
    'cell type enriched': 'hpaEnriched', 'cell type enhanced': 'hpaEnhanced',
    'low cell type specificity': 'hpaLowSpec',
    'cancer enriched': 'hpaEnriched', 'cancer enhanced': 'hpaEnhanced',
    'low cancer specificity': 'hpaLowSpec',
    'immune cell enriched': 'hpaEnriched', 'immune cell enhanced': 'hpaEnhanced',
    'low immune cell specificity': 'hpaLowSpec',
    'detected in all': 'hpaInAll', 'detected in many': 'hpaInMany',
    'detected in some': 'hpaInSome', 'detected in single': 'hpaInSingle',
    'not detected': 'hpaNotDetected'
  };
  function gloss(label) {
    const k = HPA_TERMS[String(label || '').trim().toLowerCase()];
    return k ? t(k) : null;
  }

  /* RNA on the left, protein on the right, one row per tissue, the way the
     Atlas itself draws it. The two are not on one scale and must not be: RNA
     is a number in nTPM, protein is a word from antibody staining. So the left
     half is scaled to the highest tissue and the right half is a four-step
     block, and the row simply puts them side by side for the eye to compare. */
  function twoSided(rna, prot) {
    const names = new Set([].concat(Object.keys(rna || {}), Object.keys(prot || {})));
    if (!names.size) return null;
    const rows = [...names].map((k) => ({
      k: k, r: num((rna || {})[k]),
      p: (prot || {})[k] == null ? null : String((prot || {})[k]).toLowerCase()
    })).filter((x) => x.r != null || x.p != null);
    if (!rows.length) return null;
    rows.sort((a, b) => (b.r == null ? -1 : b.r) - (a.r == null ? -1 : a.r));
    const hi = Math.max.apply(null, rows.map((x) => x.r || 0)) || 1;

    const box = el('div', 'twosided');
    const head = el('div', 'tsrow tshead');
    head.appendChild(el('span', 'tslab', ''));
    head.appendChild(el('span', 'tsleft', t('rnaSide')));
    head.appendChild(el('span', 'tsright', t('proteinSide')));
    box.appendChild(head);

    const cap = 14;
    rows.forEach((x, i) => {
      const row = el('div', 'tsrow' + (i >= cap ? ' extra' : ''));
      if (i >= cap) row.hidden = true;
      row.appendChild(el('span', 'tslab', x.k));
      const L = el('span', 'tsleft');
      if (x.r != null) {
        const f = el('span', 'tsfill');
        f.style.width = Math.max(2, Math.round(100 * x.r / hi)) + '%';
        f.title = Math.round(x.r) + ' nTPM';
        L.appendChild(f);
        L.appendChild(el('span', 'tsnum', Math.round(x.r)));
      } else L.appendChild(el('span', 'tsnum muted', '—'));
      row.appendChild(L);
      const R = el('span', 'tsright');
      if (x.p != null) {
        const lvl = PROT_RANK[x.p];
        const f = el('span', 'tsfill prot lvl' + (lvl == null ? 'x' : lvl));
        f.style.width = (lvl == null ? 6 : Math.max(6, lvl * 33)) + '%';
        R.appendChild(f);
        R.appendChild(el('span', 'tsnum', t('protLvl' + (lvl == null ? 'x' : lvl))));
      } else R.appendChild(el('span', 'tsnum muted', '—'));
      row.appendChild(R);
      box.appendChild(row);
    });
    if (rows.length > cap) {
      let open = false;
      const more = el('button', 'ghost sm', t('showMore', rows.length - cap));
      more.onclick = () => {
        open = !open;
        for (const e of box.querySelectorAll('.tsrow.extra')) e.hidden = !open;
        more.textContent = open ? t('showLess') : t('showMore', rows.length - cap);
      };
      box.appendChild(more);
    }
    return box;
  }

  // Cell lines arrive grouped by cancer type, hundreds of them, so they are
  // ranked and folded rather than listed whole.
  function cellLineBlock(lines) {
    const b = bars(lines, 'nTPM', 12);
    return b;
  }

  function verdict(spec, dist) {
    const p = el('p', 'small');
    const bits = [];
    for (const [v, cls] of [[spec, 'pill'], [dist, 'muted']]) {
      if (!v) continue;
      const g = gloss(v);
      bits.push('<span class="' + cls + '"' + (g ? ' title="' + g.replace(/"/g, '&quot;') + '"' : '') + '>' + v + '</span>');
    }
    p.innerHTML = bits.join(' ');
    const notes = [spec, dist].map(gloss).filter(Boolean);
    if (!bits.length) return null;
    if (!notes.length) return p;
    const wrap = el('div');
    wrap.appendChild(p);
    wrap.appendChild(el('p', 'muted small', notes.join('  ·  ')));
    return wrap;
  }

  function section(box, title, help) {
    box.appendChild(el('h3', null, title));
    if (help) box.appendChild(el('p', 'muted small', help));
  }

  function sourceLine(box, label, url) {
    const p = el('p', 'note');
    p.innerHTML = t('sourceLbl') + ' <a href="' + url + '" target="_blank" rel="noopener">' + label + '</a>';
    box.appendChild(p);
  }

  function prognostics(hpa) {
    const rows = [];
    for (const k of Object.keys(hpa)) {
      if (k.indexOf('Cancer prognostics') !== 0) continue;
      const v = hpa[k];
      if (!v || !v.is_prognostic) continue;
      rows.push({
        cancer: k.replace('Cancer prognostics - ', ''),
        dir: v['prognostic type'] || '',
        p: v.p_val || ''
      });
    }
    rows.sort((a, b) => (parseFloat(a.p) || 1) - (parseFloat(b.p) || 1));
    return rows;
  }

  function render(box, d) {
    box.innerHTML = '';
    if (!d) { box.appendChild(el('p', 'muted small', t('exprIntro'))); return; }

    const head = el('p', 'small');
    head.innerHTML = '<b>' + d.symbol + '</b>' +
      (d.ensg ? ' <span class="muted">' + d.ensg + '</span>' : '') +
      (d.hpa && d.hpa['Gene description'] ? '<br><span class="muted">' + d.hpa['Gene description'] + '</span>' : '');
    box.appendChild(head);

    if (!d.ensg) {
      box.appendChild(el('p', 'warn', t('exprNoGene', d.symbol)));
      if (d.errors.ensembl) box.appendChild(el('p', 'muted small', 'Ensembl: ' + d.errors.ensembl));
      return;
    }
    const hpa = d.hpa;
    if (!hpa) {
      box.appendChild(el('p', 'warn', t('exprNoHPA')));
      if (d.errors.hpa) box.appendChild(el('p', 'muted small', 'HPA: ' + d.errors.hpa));
    }

    if (hpa) {
      /* ---- RNA, healthy tissue */
      section(box, t('exRnaTissue'), t('exRnaTissueHelp'));
      const v1 = verdict(hpa['RNA tissue specificity'], hpa['RNA tissue distribution']);
      if (v1) box.appendChild(v1);
      const full = twoSided(d.tissues, d.protein);
      if (full) {
        box.appendChild(full);
        box.appendChild(el('p', 'muted small',
          t('exTissueCount', Object.keys(d.tissues || {}).length, Object.keys(d.protein || {}).length)));
        box.appendChild(el('p', 'note', t('exTwoSidedNote')));
      } else {
        const b1 = bars(hpa['RNA tissue specific nTPM'], 'nTPM');
        if (b1) box.appendChild(b1);
        else box.appendChild(el('p', 'muted small', t('exNoEnriched')));
        if (d.errors.tissues) box.appendChild(el('p', 'muted small', 'HPA: ' + d.errors.tissues));
      }

      /* ---- RNA, cell types */
      const b2 = bars(hpa['RNA single cell type specific nCPM'], 'nCPM');
      if (b2) {
        section(box, t('exRnaCell'), t('exRnaCellHelp'));
        box.appendChild(b2);
        box.appendChild(el('p', 'note', t('exScNote')));
      }

      /* ---- RNA, blood cells */
      const b3 = bars(hpa['RNA blood cell specific nTPM'], 'nTPM');
      if (b3) { section(box, t('exRnaBlood'), null); box.appendChild(b3); }

      /* ---- cell lines */
      if (d.lines) {
        section(box, t('exCellLines'), t('exCellLinesHelp', Object.keys(d.lines).length));
        box.appendChild(bars(d.lines, 'nTPM', 8));
        /* A thousand lines in one column is a wall. The overall ranking stays,
           and a cancer type can be opened on its own; the Atlas groups them
           that way and that is the question people actually ask. */
        const row = el('div', 'row gap');
        const lab = el('label', 'fld');
        lab.appendChild(el('span', null, t('exByCancer')));
        const sel = document.createElement('select');
        const o0 = document.createElement('option');
        o0.value = ''; o0.textContent = t('dockPickRegion');
        sel.appendChild(o0);
        for (const g of LINE_GROUPS) {
          const o = document.createElement('option');
          o.value = g; o.textContent = g.replace(/_/g, ' ');
          sel.appendChild(o);
        }
        const out = el('div');
        sel.onchange = async () => {
          out.innerHTML = '';
          if (!sel.value) return;
          out.appendChild(el('p', 'muted small', t('loadingExpr', sel.value.replace(/_/g, ' '))));
          try {
            const rec = pickRecord(await dl(d.symbol, 'cell_RNA_' + sel.value), d.symbol, d.ensg);
            const got = harvest(rec, /^Cell line RNA - (.+) \[nTPM\]$/);
            out.innerHTML = '';
            const b = bars(got, 'nTPM', 10);
            if (b) {
              out.appendChild(el('p', 'small', t('exLinesIn', sel.value.replace(/_/g, ' '), Object.keys(got).length)));
              out.appendChild(b);
            } else out.appendChild(el('p', 'muted small', t('exNoLines')));
          } catch (e) {
            out.innerHTML = '';
            out.appendChild(el('p', 'warn', t('accessError', e.message)));
          }
        };
        lab.appendChild(sel); row.appendChild(lab);
        box.appendChild(row); box.appendChild(out);
      }

      /* ---- protein summary */
      section(box, t('exProtein'), t('exProteinHelp'));
      const v4 = verdict(hpa['Protein tissue specificity'], hpa['Protein tissue distribution']);
      if (v4) box.appendChild(v4);
      if (!d.protein) {
        const b4 = bars(hpa['Protein tissue specific Intensity'], null, 12, true);
        if (b4) { box.appendChild(b4); box.appendChild(el('p', 'muted small', t('relToHighest'))); }
        else box.appendChild(el('p', 'muted small', t('exNoProtein')));
      }
      const loc = [].concat(hpa['Subcellular main location'] || [], hpa['Subcellular additional location'] || []);
      if (loc.length) {
        const p = el('p', 'small');
        p.innerHTML = t('subcellular') + ': ' + loc.join(', ');
        box.appendChild(p);
      }
      const ms = num(hpa['Blood concentration - Conc. blood MS [pg/L]']);
      const im = num(hpa['Blood concentration - Conc. blood IM [pg/L]']);
      if (ms != null || im != null) {
        const p = el('p', 'small');
        const parts = [];
        if (ms != null) parts.push(t('byMS') + ' ' + (ms / 1e6).toPrecision(3) + ' ng/mL');
        if (im != null) parts.push(t('byIM') + ' ' + (im / 1e6).toPrecision(3) + ' ng/mL');
        p.innerHTML = t('plasmaConc') + ': ' + parts.join('  ·  ');
        box.appendChild(p);
      }

      /* ---- disease */
      section(box, t('exDisease'), t('exDiseaseHelp'));
      const v5 = verdict(hpa['RNA cancer specificity'], hpa['RNA cancer distribution']);
      if (v5) box.appendChild(v5);
      const b5 = bars(hpa['RNA cancer specific pTPM'], 'pTPM');
      if (b5) box.appendChild(b5); else box.appendChild(el('p', 'muted small', t('exNoCancerEnriched')));
      const pr = prognostics(hpa);
      if (pr.length) {
        const fav = pr.filter((x) => /favou?rable/i.test(x.dir) && !/unfavou?rable/i.test(x.dir)).length;
        const unfav = pr.filter((x) => /unfavou?rable/i.test(x.dir)).length;
        box.appendChild(el('p', 'small', t('prognosticSummary', pr.length, fav, unfav)));
        const tb = el('table', 'data');
        tb.innerHTML = '<tr><th>' + t('cancerType') + '</th><th>' + t('direction') + '</th><th>p</th></tr>';
        for (const x of pr.slice(0, 12)) {
          const tr = el('tr');
          tr.innerHTML = '<td>' + x.cancer + '</td><td><span class="pill ' +
            (/unfavou?rable/i.test(x.dir) ? 'bad' : 'good') + '">' + x.dir + '</span></td><td>' + x.p + '</td>';
          tb.appendChild(tr);
        }
        box.appendChild(tb);
        box.appendChild(el('p', 'note', t('prognosticNote')));
      }
      sourceLine(box, 'Human Protein Atlas — ' + d.symbol, 'https://www.proteinatlas.org/' + d.ensg);
    }

    /* ---- mouse */
    section(box, t('exMouse'), t('exMouseHelp'));
    if (d.mouse) {
      const p = el('p', 'small');
      p.innerHTML = '<b>' + (d.mouse.symbol || '—') + '</b> <span class="muted">' + d.mouse.id + '</span>' +
        (d.mouse.type ? ' <span class="pill">' + d.mouse.type.replace(/_/g, ' ') + '</span>' : '') +
        (d.mouse.description ? '<br><span class="muted">' + d.mouse.description + '</span>' : '');
      box.appendChild(p);
      const links = el('p', 'small');
      links.innerHTML =
        '<a href="https://www.ensembl.org/Mus_musculus/Gene/Summary?g=' + d.mouse.id + '" target="_blank" rel="noopener">Ensembl</a>  ·  ' +
        '<a href="https://www.informatics.jax.org/quicksearch/summary?query=' +
        encodeURIComponent(d.mouse.symbol || d.mouse.id) + '" target="_blank" rel="noopener">MGI</a>  ·  ' +
        '<a href="https://www.bgee.org/search/genes?search=' +
        encodeURIComponent(d.mouse.id) + '" target="_blank" rel="noopener">Bgee</a>';
      box.appendChild(links);
      if (hpa) {
        const mb = bars(hpa['RNA mouse brain regional specific nTPM'], 'nTPM');
        if (mb) {
          box.appendChild(el('p', 'small', t('exMouseBrain')));
          box.appendChild(mb);
        }
      }
      box.appendChild(el('p', 'note', t('exMouseNote')));
    } else {
      box.appendChild(el('p', 'muted small', d.errors.mouse ? ('Ensembl: ' + d.errors.mouse) : t('exNoMouse')));
    }
    sourceLine(box, 'Ensembl REST', 'https://rest.ensembl.org');
  }

  return { load: load, render: render };
})();
