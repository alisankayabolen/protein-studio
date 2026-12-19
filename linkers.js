// linkers.js — a library of linkers people actually use, and the proteases
// people actually cut them with.

window.LINKER_LIBRARY = [
  { id: 'gsg', seq: 'GSG', kind: 'flex', tr: 'GSG, en kısa esnek bağlayıcı', en: 'GSG, the shortest flexible linker' },
  { id: 'g4s1', seq: 'GGGGS', kind: 'flex', tr: 'G4S, tek tekrar', en: 'G4S, a single repeat' },
  { id: 'g4s2', seq: 'GGGGSGGGGS', kind: 'flex', tr: '(G4S)×2', en: '(G4S)×2' },
  { id: 'g4s3', seq: 'GGGGSGGGGSGGGGS', kind: 'flex', tr: '(G4S)×3, klasik scFv bağlayıcısı', en: '(G4S)×3, the classic scFv linker' },
  { id: 'g4s4', seq: 'GGGGSGGGGSGGGGSGGGGS', kind: 'flex', tr: '(G4S)×4, uzun esnek', en: '(G4S)×4, long and flexible' },
  { id: 'gsggs', seq: 'GSGGSGSGGS', kind: 'flex', tr: 'GSGGSGSGGS, serin ağırlıklı esnek', en: 'GSGGSGSGGS, a serine-rich flexible linker' },
  { id: 'xten16', seq: 'SGSETPGTSESATPES', kind: 'flex', tr: 'XTEN-16, çözünürlüğü yüksek düzensiz bağlayıcı', en: 'XTEN-16, a highly soluble disordered linker' },
  { id: 'xten35', seq: 'SGSETPGTSESATPESGPGTSTEPSEGSAPGSPA', kind: 'flex', tr: 'XTEN-35, uzun düzensiz bağlayıcı', en: 'XTEN-35, a long disordered linker' },
  { id: 'eaaak3', seq: 'EAAAKEAAAKEAAAK', kind: 'rigid', tr: '(EAAAK)×3, sarmal yapan katı bağlayıcı', en: '(EAAAK)×3, a helix-forming rigid linker' },
  { id: 'eaaak5', seq: 'EAAAKEAAAKEAAAKEAAAKEAAAK', kind: 'rigid', tr: '(EAAAK)×5, uzun katı bağlayıcı', en: '(EAAAK)×5, a long rigid linker' },
  { id: 'ap10', seq: 'APAPAPAPAP', kind: 'rigid', tr: '(AP)×5, prolinle sertleştirilmiş', en: '(AP)×5, stiffened by proline' },
  { id: 'tev', seq: 'GGGGSENLYFQGSGGGGS', kind: 'cleav', tr: 'TEV kesim bölgeli esnek bağlayıcı', en: 'Flexible linker with a TEV site' },
  { id: 'prescission', seq: 'GGGGSLEVLFQGPGGGGS', kind: 'cleav', tr: 'PreScission (HRV 3C) kesim bölgeli bağlayıcı', en: 'Linker with a PreScission (HRV 3C) site' },
  { id: 'thrombin', seq: 'GGGGSLVPRGSGGGGS', kind: 'cleav', tr: 'Trombin kesim bölgeli bağlayıcı', en: 'Linker with a thrombin site' },
  { id: 'xa', seq: 'GGGGSIEGRGGGGS', kind: 'cleav', tr: 'Faktör Xa kesim bölgeli bağlayıcı', en: 'Linker with a Factor Xa site' },
  { id: 'ek', seq: 'GGGGSDDDDKGGGGS', kind: 'cleav', tr: 'Enterokinaz kesim bölgeli bağlayıcı', en: 'Linker with an enterokinase site' },
  { id: 'furin', seq: 'GGGSRAKRSGGGS', kind: 'cleav', tr: 'Furin kesim bölgeli bağlayıcı (hücre içi işlenme)', en: 'Linker with a furin site (intracellular processing)' },
  { id: 't2a', seq: 'EGRGSLLTCGDVEENPGP', kind: 'special', tr: 'T2A kendiliğinden ayrılan peptit (bağlayıcı değil, ribozomal atlama)', en: 'T2A self-cleaving peptide (not a linker: ribosomal skipping)' }
];

// Catalytic-domain masses are approximate. The radius is estimated from mass by
// R(nm) = 0.066 * M^(1/3) (Erickson 2009), which is the radius of a sphere of
// the same volume, not the shape of the enzyme.
window.PROTEASES = [
  { id: 'tev', kDa: 27, motif: 'ENLYFQ', cut: '↓G or ↓S', re: /ENLYFQ[GS]?/,
    tr: ['TEV proteaz', 'Tütün damar benek virüsünün proteazı. Çok seçici, 4 °C\'de bile çalışır, His etiketli hâli ucuzdur. Kesimden sonra hedefin N-ucunda bir glisin ya da serin kalır.'],
    en: ['TEV protease', 'From tobacco etch virus. Very specific, works even at 4 °C, and the His-tagged form is cheap. It leaves a glycine or serine on the N-terminus of the product.'] },
  { id: 'prescission', kDa: 22, motif: 'LEVLFQ', cut: '↓GP', re: /LEVLFQ(GP)?/,
    tr: ['PreScission / HRV 3C', 'Rinovirüs 3C proteazı. 4 °C\'de verimlidir, GST füzyonu hâlinde kolonda kesim yapıp kendini de tutturabilirsiniz.'],
    en: ['PreScission / HRV 3C', 'Rhinovirus 3C protease. Efficient at 4 °C; as a GST fusion it can cleave on the column and be captured there.'] },
  { id: 'thrombin', kDa: 37, motif: 'LVPR', cut: '↓GS', re: /LVPR(GS)?/,
    tr: ['Trombin', 'Pıhtılaşma proteazı. Yaygın ve ucuzdur ama yan bölgelerden de kesebilir, seçiciliği TEV kadar iyi değildir.'],
    en: ['Thrombin', 'The coagulation protease. Common and cheap, but it also cuts at secondary sites; less specific than TEV.'] },
  { id: 'xa', kDa: 46, motif: 'IEGR', cut: '↓', re: /I[ED]GR/,
    tr: ['Faktör Xa', 'Kesimden sonra hedefte artık bırakmaz, bu yüzden tercih edilir; ama yan kesimleri sıktır ve enzim büyüktür.'],
    en: ['Factor Xa', 'Leaves no residue behind, which is why it is used; but secondary cleavage is common and the enzyme is large.'] },
  { id: 'ek', kDa: 26, motif: 'DDDDK', cut: '↓', re: /DDDDK/,
    tr: ['Enterokinaz (hafif zincir)', 'Artık bırakmaz. Yan kesim yapabilir ve pahalıdır.'],
    en: ['Enterokinase (light chain)', 'Leaves no residue. It can cut elsewhere and is expensive.'] },
  { id: 'sumo', kDa: 28, motif: null, cut: '↓', re: null,
    tr: ['SUMO proteaz (Ulp1)', 'Doğrusal bir dizi değil, SUMO alanının üç boyutlu yapısını tanır. Yani bir bağlayıcıya motif olarak yazılamaz: füzyonun ucunda bütün bir SUMO alanı olması gerekir. Çok verimli ve artık bırakmaz.'],
    en: ['SUMO protease (Ulp1)', 'It recognises the three-dimensional SUMO domain, not a linear sequence, so it cannot be written into a linker as a motif: the fusion needs a whole SUMO domain at that end. Very efficient and leaves no residue.'] },
  { id: 'furin', kDa: 54, motif: 'RXKR', cut: '↓', re: /R.[KR]R/,
    tr: ['Furin', 'Hücrenin kendi Golgi proteazı. Salgı yolundan geçen bir füzyon hücre içinde kesilir; bu bazen istenen, bazen istenmeyen bir şeydir.'],
    en: ['Furin', 'The cell\'s own Golgi protease. A fusion travelling the secretory pathway is cut inside the cell, which is sometimes wanted and sometimes not.'] },
  { id: 'caspase3', kDa: 32, motif: 'DEVD', cut: '↓', re: /DEVD/,
    tr: ['Kaspaz-3', 'Apoptoz proteazı; apoptoza duyarlı yapılarda kullanılır.'],
    en: ['Caspase-3', 'The apoptotic protease, used in apoptosis-responsive constructs.'] },
  { id: 'trypsin', kDa: 24, motif: 'K/R', cut: '↓', re: /[KR]/,
    tr: ['Tripsin', 'Her lizin ve argininden sonra keser, yani seçici değildir. Erişilebilirlik testinde faydalıdır: hangi bölgelerin açıkta olduğunu kabaca söyler.'],
    en: ['Trypsin', 'Cuts after every lysine and arginine, so it is not specific. Useful as an accessibility probe: it shows roughly which regions are exposed.'] }
];

// Proline and glycine content say most of what matters about a linker's stiffness.
window.LINKER_HELP = {
  tr: {
    title: 'Bağlayıcı seçerken',
    body: 'Esnek bağlayıcılar (GS tekrarları, XTEN) iki alanın birbirinden bağımsız durmasını sağlar ve proteaza açıktır. Katı bağlayıcılar ((EAAAK)n sarmal yapar, (AP)n prolinle sertleşir) iki alanı belirli bir mesafede ve yönelimde tutar, ama proteaz için daha zor hedeftir. Uzunluk seçiminde ölçüt şudur: bağlayıcı, bağlanacağı iki ucun arasındaki mesafeyi gergin olmadan kapatmalı. Gergin bir bağlayıcı hem alanları birbirine bastırır hem de kesim bölgesini proteazın yarığına sokmaya izin vermez.'
  },
  en: {
    title: 'Choosing a linker',
    body: 'Flexible linkers (GS repeats, XTEN) let two domains move independently and leave a cleavage site open. Rigid linkers ((EAAAK)n forms a helix, (AP)n is stiffened by proline) hold the domains at a set distance and orientation, but make a harder target for a protease. The length rule is simple: the linker should span the distance between the two ends it joins without being taut. A taut linker both presses the domains together and stops the cleavage site from entering the protease groove.'
  }
};
