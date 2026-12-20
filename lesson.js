'use strict';
/* lesson.js — guided lessons.

   Each lesson is an ordered list of steps. A step can move the app (load a
   structure, choose a residue, switch tab, change the colouring) and can
   require something of the reader before it will go on, so the lesson is
   worked through rather than watched. Text lives here in both languages
   rather than in i18n.js, because it is prose that belongs with the step it
   explains.

   Nothing here teaches the app's buttons for their own sake. Each lesson is
   built around a question that comes up at the bench. */

const LESSON = (function () {

  const L = () => (typeof LANG !== 'undefined' && LANG === 'tr') ? 'tr' : 'en';
  const S = (o) => (o && (o[L()] != null ? o[L()] : o.en)) || '';
  const wait = (ms) => new Promise((r) => setTimeout(r, ms));

  // Wait until a structure is in place; loadDemo resolves before the viewer
  // has drawn, and a step that selects a residue needs the residue list.
  async function needStructure(name) {
    const want = (name || '').toUpperCase();
    if (!state.atoms || (state.meta && String(state.meta.accession || '').toUpperCase() !== want)) {
      await loadDemo(name);
      for (let i = 0; i < 40 && !state.atoms; i++) await wait(100);
    }
  }
  function residueAt(resi, chain) {
    if (!state.res) return null;
    for (const r of state.res.order) if (r.isAA && r.resi === resi && (!chain || r.chain === chain)) return r;
    return null;
  }
  // The most buried residue with a side chain worth looking at — found rather
  // than hard-coded, so the lesson works on whatever structure is loaded.
  function mostBuried() {
    if (!state.res || !state.grid) return null;
    let best = null;
    const aa = state.res.order.filter((r) => r.isAA && r.list.length > 5);
    for (const r of aa.slice(0, 400)) {
      const max = P.MAXASA[r.resn]; if (!max) continue;
      const rel = P.atomSASA(r.list, state.grid, 1.4).total / max;
      if (!best || rel < best.rel) best = { r: r, rel: rel };
    }
    return best ? best.r : null;
  }
  function setColor(mode) { const s = $('colorMode'); if (s) { s.value = mode; applyStyle(); } }

  const LESSONS = [
    {
      id: 'read',
      title: { tr: 'Bir yapıyı okumak', en: 'Reading a structure' },
      blurb: { tr: 'Ekranda ne gördüğünü, hangi boyamanın neyi söylediğini ve hangi sayının ne olmadığını.',
               en: 'What you are looking at, what each colouring says, and what one number is not.' },
      steps: [
        {
          run: async () => { await needStructure('adk'); selectTab('info'); setColor('ss'); },
          text: {
            tr: 'Ekranda adenilat kinaz var; bakteriden gelen, ATP ile AMP arasında fosfat taşıyan küçük bir enzim. Gördüğün şerit, omurganın izlediği yol: her aminoasidin bütün atomları değil, sadece zincirin nereden geçtiği. Parmağını sürükleyerek döndür, iki parmakla yaklaştır. Sağdaki ↺ başa döndürür.',
            en: 'This is adenylate kinase, a small bacterial enzyme that moves a phosphate between ATP and AMP. The ribbon is the path of the backbone: not every atom, just where the chain runs. Drag to turn it, pinch to zoom. The ↺ button puts it back.' }
        },
        {
          run: async () => { setColor('ss'); },
          text: {
            tr: 'Şu an ikincil yapıya göre boyalı. Sarmallar (helix) burgu gibi, yapraklar (sheet) yan yana dizili şeritler, kalanı ilmek (loop). Bu ayrım bizim için pratik bir şey söyler: ilmekler esnektir ve yüzeye bakar, bu yüzden linker eklemek ya da kesim bölgesi aramak için ilk bakılacak yer onlardır.',
            en: 'This is coloured by secondary structure. Helices are the coils, sheets the stacked strands, the rest is loop. That distinction has a practical use: loops are flexible and usually face outwards, so they are the first place to look when adding a linker or hunting a cleavage site.' }
        },
        {
          run: async () => { setColor('hydro'); },
          text: {
            tr: 'Şimdi hidrofobikliğe göre boyalı. Koyu renkli, suyu sevmeyen aminoasitler çoğunlukla içeride toplanmış; protein katlanırken onları sudan kaçırır. Yüzeyde kalan büyük hidrofobik yamalar genelde bir şeye bağlanma yeridir ya da sorun çıkarır.',
            en: 'Now coloured by hydrophobicity. The water-shy residues sit mostly inside; folding buries them away from water. A large hydrophobic patch left on the surface is usually either a binding site or a problem.' }
        },
        {
          run: async () => { setColor('plddt'); },
          text: {
            tr: 'Bu boyama en çok yanlış okunan sayıdır. AlphaFold modellerinde B sütununda pLDDT durur: modelin kendine ne kadar güvendiği, 100 iyi demektir. Deneysel yapılarda ise aynı sütunda B-faktör durur: atomun ne kadar oynadığı, yüksek değer kötü çözünmüş demektir. Aynı sütun, zıt anlamlar. Uygulama hangisi olduğunu kendisi anlayıp etiketi ona göre yazar; bu yapı deneysel olduğu için hareketlilik ölçeği kullanılıyor.',
            en: 'This is the most misread number in the field. In an AlphaFold model the B column holds pLDDT, the model\'s confidence in itself, where 100 is good. In an experimental structure the same column holds the B-factor, how much the atom moves, where high is poorly resolved. Same column, opposite meanings. The app works out which it has and labels it accordingly; this structure is experimental, so it is on a mobility scale.' }
        },
        {
          run: async () => { setColor('chain'); const s = $('seqToggle'); if (s && s.getAttribute('aria-expanded') === 'false') s.click(); },
          text: {
            tr: 'Altta dizi şeridi var. Oradaki numaralar yapının kendi numaralandırması; makaledeki ya da UniProt\'taki numara ile aynı olmak zorunda değil. Olgun protein numaralandırması kullanan kaynaklarda sinyal peptidi kadar kayma olur — ApoE\'nin ünlü 112 ve 158 kalıntıları AlphaFold modelinde 130 ve 176\'dır.',
            en: 'The sequence strip is at the bottom. Those numbers are the structure\'s own; they need not match the paper or UniProt. Sources that number the mature protein are offset by the signal peptide — the famous ApoE residues 112 and 158 are 130 and 176 in the AlphaFold model.' }
        }
      ]
    },
    {
      id: 'residue',
      title: { tr: 'Bir aminoasidi okumak', en: 'Reading one residue' },
      blurb: { tr: 'Gömülü mü, açıkta mı; komşuları kim; bu sayılar nereden geliyor.',
               en: 'Buried or exposed, who its neighbours are, and where those numbers come from.' },
      steps: [
        {
          run: async () => { await needStructure('adk'); clearSelection(); selectTab('res'); },
          text: { tr: 'Yapıda ya da alttaki dizide herhangi bir aminoasidin üzerine dokun. Seçtiğin yer yapıda da işaretlenir.',
                  en: 'Tap any residue, in the structure or in the sequence strip below. Your pick is marked in the structure too.' },
          point: 'seqStrip',
          check: () => !!state.focus,
          hint: { tr: 'Dizi şeridindeki bir harfe dokunmak en kolayı.', en: 'Tapping a letter in the sequence strip is the easiest way.' }
        },
        {
          run: async () => { selectTab('res'); },
          text: {
            tr: 'Kalıntı sekmesinde önce durumu var: açıkta mı, yarı gömülü mü, gömülü mü. Bu, yan zincirin çözücüye açık yüzeyinin (SASA) o aminoasidin tek başına durduğundaki azami değerine oranı. Oran %35\'in üstündeyse açıkta sayılır. Altında listelenen komşular 4,5 Å içinde atomu olan kalıntılar; dizide hemen yanındakiler listeden çıkarılır, çünkü onlar sadece peptit bağıyla komşudur, bir şey anlatmaz.',
            en: 'The residue tab starts with its state: exposed, partly buried, or buried. That is the solvent-accessible surface of the side chain as a fraction of its maximum when standing alone. Above 35 per cent counts as exposed. The neighbours listed below are residues with an atom within 4.5 Å; the ones adjacent in sequence are left out, since they are neighbours only through the peptide bond and say nothing.' }
        },
        {
          run: async () => { const r = mostBuried(); if (r) { clearSelection(); focusResidue(r.key); selectTab('res'); } },
          text: {
            tr: 'Şimdi yapının en gömülü kalıntısını seçtim. Komşu listesinin uzunluğuna ve açıklık oranının düşüklüğüne bak, az önceki ile karşılaştır. Çekirdekteki bir kalıntıyı büyütmek yapıyı zorlar; yüzeydekini değiştirmek çoğu zaman serbesttir. Bir sonraki ders tam olarak bunu gösteriyor.',
            en: 'I have now selected the most buried residue in the structure. Look at how long the neighbour list is and how low the exposure is, and compare it with the one you picked. Enlarging a residue in the core strains the fold; changing one on the surface is usually free. The next lesson shows exactly that.' }
        }
      ]
    },
    {
      id: 'mutate',
      title: { tr: 'Nokta mutasyonu', en: 'A point mutation' },
      blurb: { tr: 'Yan zinciri yeniden kurmak, çakışmaları okumak, rotamer seçmek.',
               en: 'Rebuilding a side chain, reading the clashes, choosing a rotamer.' },
      steps: [
        {
          run: async () => { await needStructure('adk'); const r = mostBuried(); if (r) { clearSelection(); focusResidue(r.key); } selectTab('mut'); },
          text: {
            tr: 'Gömülü bir kalıntıyı seçili bıraktım. Mutasyon sekmesinden triptofan (W) gibi büyük bir aminoasit seç ve uygula. Uygulama yan zinciri ideal iç koordinatlardan yeniden kurar ve dönebildiği açılar arasından çakışması en az olanı seçer.',
            en: 'I have left a buried residue selected. In the mutation tab pick something large, tryptophan (W) for instance, and apply it. The app rebuilds the side chain from ideal internal coordinates and picks the rotamer with the least clash.' },
          point: 'mutBody',
          check: () => state.muts && state.muts.size > 0,
          hint: { tr: 'Listeden bir aminoasit seçip "Uygula"ya bas.', en: 'Choose an amino acid from the list and press Apply.' }
        },
        {
          run: async () => { selectTab('mut'); },
          text: {
            tr: 'Sonuçta iki şeye bak: çakışma listesi ve rotamer seçenekleri. Çakışma, yeni yan zincirin atomlarının komşu atomlarla van der Waals yarıçaplarının toplamından daha yakın durması demektir. Gömülü bir yere büyük bir yan zincir koyunca bunu görmen beklenir, ve gerçek proteinde de olan budur: çevre ya esner ya da protein kararsızlaşır.',
            en: 'Look at two things in the result: the clash list and the rotamer choices. A clash means atoms of the new side chain sit closer than the sum of their van der Waals radii. Putting something large in a buried place is expected to show this, and that is what happens in the real protein too: either the surroundings give, or the protein destabilises.' }
        },
        {
          run: async () => { selectTab('mut'); },
          text: {
            tr: 'Rotamerler arasında gezinebilirsin: her biri yan zincirin dönebildiği farklı bir açı takımı. Burada bir uyarı: bu uygulama ΔΔG hesaplamaz, yani mutasyonun kaç kcal/mol kararlılık kaybettireceğini söylemez. Söylediği şey fiziksel ve okunabilir olan kısım — yer var mı, ne ile çakışıyor, çevresi ne. Kararlılık tahmini isteyen FoldX ya da Rosetta gibi araçlara bakmalı. İşin bittiğinde mutasyonu geri alabilirsin.',
            en: 'You can step through rotamers: each is a different set of torsion angles for the side chain. One caution: this app does not compute ΔΔG, so it will not tell you how many kcal/mol of stability a mutation costs. What it tells you is the part that is physical and readable — whether there is room, what it hits, what surrounds it. For a stability estimate you want FoldX or Rosetta. You can undo the mutation when you are done.' }
        }
      ]
    },
    {
      id: 'iface',
      title: { tr: 'Arayüz ve ligand', en: 'Interfaces and ligands' },
      blurb: { tr: 'İki zincir nerede değiyor, bağlı küçük molekül ne.',
               en: 'Where two chains touch, and what the bound small molecule is.' },
      steps: [
        {
          run: async () => { await needStructure('1hvr'); selectTab('iface'); },
          text: {
            tr: 'Bu HIV-1 proteazı: iki özdeş zincirden oluşan bir homodimer, yani A ve B aynı proteinin iki kopyası. Aktif bölge tam ikisinin arasındadır, bu yüzden tek zincir tek başına iş görmez. Arayüz sekmesi iki zincir arasında 4,5 Å\'dan yakın duran kalıntıları listeler.',
            en: 'This is HIV-1 protease: a homodimer of two identical chains, so A and B are two copies of the same protein. The active site lies between them, which is why one chain alone does nothing. The interface tab lists residues closer than 4.5 Å across the two chains.' }
        },
        {
          run: async () => { selectTab('info'); },
          text: {
            tr: 'Yapıda aminoasit olmayan şeyler de var. Buradaki XK2, bağlanmış bir inhibitör; ligand sekmesinde ne olduğu yazıyor. Yapıdan gelen her üç harfli kod aminoasit değildir: CSO oksitlenmiş sistein, HOH su, SO4 kristalizasyon tamponundan kalan sülfattır. Ligandları ayrı listelememizin sebebi bu — biri aminoasit sanılmasın.',
            en: 'A structure holds things that are not amino acids. XK2 here is a bound inhibitor, and the ligand tab says what it is. Not every three-letter code is a residue: CSO is oxidised cysteine, HOH is water, SO4 is sulfate left from the crystallisation buffer. That is why ligands are listed separately — so none of them is mistaken for a residue.' }
        },
        {
          run: async () => { selectTab('iface'); },
          text: {
            tr: 'Arayüz listesinden bir satıra dokununca o kalıntı seçilir ve kamera oraya gider. Bir komplekste mutasyonun bağlanmayı nasıl etkileyeceğine bakarken yapılacak ilk iş budur: mutasyonu arayüzde mi yoksa uzakta mı yaptığını görmek. Uzaktaki bir mutasyon bağlanmayı ancak dolaylı yoldan değiştirir, ve bu uygulama o dolaylı yolu hesaplamaz.',
            en: 'Tapping a row in the interface list selects that residue and takes the camera there. When asking how a mutation changes binding in a complex, this is the first thing to do: see whether the mutation is at the interface or far from it. A distant mutation can only change binding indirectly, and this app does not compute that indirect route.' }
        }
      ]
    },
    {
      id: 'fusion',
      title: { tr: 'Füzyon noktası seçmek', en: 'Choosing a fusion point' },
      blurb: { tr: 'Linker hangi bağa giriyor, ne kadar uzanıyor, ortak nereye sığıyor.',
               en: 'Which bond the linker enters, how far it reaches, where the partner fits.' },
      steps: [
        {
          run: async () => { await needStructure('adk'); selectTab('fuse'); },
          text: {
            tr: 'Füzyon sekmesi. Önce bir bağlayıcı seç: kitaplıkta esnek GS türevleri, XTEN, rijit (EAAAK) tekrarları ve proteazla kesilebilen diziler var. Seçtiğinde altında uzunluk çıkar. Dikkat: iki sayı var. "Tipik uzanım" rastgele yumak istatistiğinden gelen beklenen uç-uca mesafe; "azami" ise tamamen gerilmiş hali, 3,5 Å çarpı aminoasit sayısı. Gerçek bir linker azami boyunda durmaz, o yüzden kararı tipik olana göre vermek gerekir.',
            en: 'The fusion tab. First choose a linker: the library has flexible GS variants, XTEN, rigid (EAAAK) repeats and protease-cleavable sequences. Its length appears below. Note there are two numbers. The typical reach is the expected end-to-end distance from random-coil statistics; the maximum is the fully stretched length, 3.5 Å per residue. A real linker does not sit at its maximum, so judge by the typical one.' },
          point: 'lkPreset',
          check: () => { try { return !!(currentLinkerSeq() || '').trim(); } catch (_) { return false; } },
          hint: { tr: 'Açılır listeden hazır bir bağlayıcı seçmek yeter.', en: 'Picking one from the drop-down list is enough.' }
        },
        {
          run: async () => { selectTab('fuse'); },
          text: {
            tr: 'Şimdi önemli bir ayrım: füzyonda linker bir aminoasidin yan zincirine takılmaz. Zincir omurgadan devam eder, yani linker iki aminoasit arasındaki peptit bağına girer. Bu yüzden puan seçtiğin kalıntının değil, seçtiğin kavşağın ölçüsüdür, ve hangi bağı kastettiğini "seçili kalıntıdan sonra / önce" ile söylersin. Ölçünün ağırlıklı kısmı o bağın omurga atomlarının suya açıklığı; eşiği 403 kavşak üzerinde ölçtük.',
            en: 'Now an important distinction: a fusion does not hang off a side chain. The chain continues through the backbone, so the linker is spliced into the peptide bond between two residues. The score therefore measures the junction, not the residue, and you say which bond you mean with "after / before the selected residue". The heaviest part of the measure is how open that bond\'s backbone atoms are to water; the threshold was measured over 403 junctions.' }
        },
        {
          run: async () => { selectTab('fuse'); try { if (!$('fuSuggest').childElementCount) renderSuggestions(); } catch (_) { } },
          text: {
            tr: 'Öneri listesi açıldı. Buradaki puan bir ön puandır: ortak henüz yerleştirilmediği için linkerin kapatması gereken mesafe tahminle alınır. Ortağı getirip yerleştirdiğinde gerçek mesafe ölçülür ve puan genelde düşer. Bu düşüş hata değil, tahminin yerini ölçümün almasıdır.',
            en: 'The suggestion list is open. The score here is a pre-score: with no partner placed, the distance the linker must cover is estimated. Once you fetch and place the partner, the real distance is measured and the score usually drops. That drop is not an error; it is a measurement replacing an estimate.' }
        },
        {
          run: async () => { selectTab('fuse'); },
          text: {
            tr: 'Bir ortak getir. İnternet varsa arama kutusuna GFP, Cre ya da bir UniProt kodu yazabilirsin; yoksa "Çevrimdışı örnek" düğmesi 23 kDa\'luk hazır bir yapı yükler, ki GFP\'ye boyca yakındır. Sonra bir kavşak seçili haldeyken Yerleştir\'e bas.',
            en: 'Fetch a partner. With a connection you can type GFP, Cre or a UniProt accession into the search box; without one, the offline example button loads a bundled 23 kDa structure, close to GFP in size. Then, with a junction selected, press Place.' },
          point: 'fuQuick',
          check: () => !!(state.partner),
          hint: { tr: '"Çevrimdışı örnek" düğmesi internet gerektirmez.', en: 'The offline example button needs no connection.' }
        },
        {
          run: async () => { selectTab('fuse'); },
          text: {
            tr: 'Yerleştirme iki proteini katı cisim gibi alır, ortağı bağlantı yönüne çevirir ve çakışana kadar yaklaştırır. Çıkan mesafe, bu iki noktanın birbirine en fazla ne kadar yaklaşabileceğidir; linkerin kapatması gereken şey budur. Söylemediği şeyi de bilmek gerekir: bu bir kompleks tahmini değildir, füzyonun böyle katlanacağını iddia etmez. Sadece "bu linker bu mesafeyi kapatır mı" sorusuna geometrik bir cevaptır.',
            en: 'Placement treats both proteins as rigid bodies, turns the partner to face the attachment direction and slides it in until they would overlap. The distance that comes out is the closest those two points can get, and that is what the linker has to cover. It is as important to know what this is not: it is not a predicted complex and claims nothing about how the fusion folds. It answers one geometric question — can this linker cover this distance.' }
        }
      ]
    },
    {
      id: 'cleave',
      title: { tr: 'Kesim bölgesine proteaz erişimi', en: 'Protease access to a cleavage site' },
      blurb: { tr: 'Kesilebilir linker koyduk; enzim oraya gerçekten ulaşabiliyor mu.',
               en: 'You put in a cleavable linker; can the enzyme actually get there.' },
      steps: [
        {
          run: async () => { await needStructure('1hvr'); selectTab('cut'); },
          text: {
            tr: 'Kesilebilir bir linker tasarlarken dizinin doğru olması yetmez: proteazın o diziye fiziksel olarak ulaşması gerekir. Bir proteaz küçük bir molekül değildir; TEV proteazı yaklaşık 27 kDa, yani yarıçapı 20 Å civarında bir cisimdir. Su molekülünün girdiği her yere o giremez.',
            en: 'Designing a cleavable linker is not only a matter of the right sequence: the protease has to physically reach it. A protease is not a small molecule; TEV is about 27 kDa, a body some 20 Å across. It cannot go everywhere a water molecule goes.' }
        },
        {
          run: async () => {
            selectTab('cut');
            const ch = $('lkChain'); if (ch && ch.options.length) ch.value = ch.options[0].value;
            if ($('lkFrom')) $('lkFrom').value = 45;
            if ($('lkTo')) $('lkTo').value = 52;
            try { if ($('lkShow')) $('lkShow').click(); } catch (_) { }
          },
          text: {
            tr: 'HIV proteazının 45–52 aralığını işaretledim: bunlar "kapakçık" (flap) denen, aktif bölgenin üstünü kapatan kolların bulunduğu yer. Yapıda nerede olduğuna bak. Yüzeyde görünüyor, ama üstü örtülü.',
            en: 'I have marked residues 45 to 52 of HIV protease: these are the flaps, the arms that close over the active site. Look at where they sit. They look superficial, but they are covered.' }
        },
        {
          run: async () => { selectTab('cut'); try { if ($('lkGo')) $('lkGo').click(); } catch (_) { } },
          text: {
            tr: 'Hesabı çalıştırdım. Erişilebilirlik su probuyla değil, enzim boyunda bir probla ölçülüyor: 20 Å\'dan küçük enzimler için 5 Å, daha büyükleri için 12 Å. Ayrıca pencere boyunca ortalama değil ortanca alınıyor, çünkü ortalama kullanınca tek bir açık kalıntı kapalı bir bölgeyi kurtarıyordu. Sonuç: beş ölçünün hiçbiri olumlu çıkmıyor, özet \'erişim zayıf\' diyor. Alttaki proteaz tablosunda, bu bölgede tanıdığı dizi bulunan tek enzim olan tripsin için sonuç \'erişemez\'. Kapakçıklar kapalı konformasyonda aktif bölgeyi örttüğü için biyolojik olarak doğrusu da budur.',
            en: 'I have run the calculation. Accessibility is measured not with a water probe but with one the size of the enzyme: 5 Å for enzymes under 20 Å, 12 Å above. And the median across the window is taken rather than the mean, because with a mean one open residue rescued a closed site. The result: none of the five measures comes out positive and the summary reads poor access. In the protease table below, trypsin — the only enzyme whose recognition sequence occurs in this stretch — comes out as unable to reach it. With the flaps closed over the active site, that is the biologically right answer.' }
        },
        {
          run: async () => { selectTab('cut'); },
          text: {
            tr: 'Pratik sonuç: kesilebilir linkerı iki katlı alan arasına, açıkta ve esnek bir yere koymak gerekir — yani füzyon dersindeki kavşak puanının yüksek çıktığı yerlere. Yapının içine gömülmüş ya da üstü örtülü bir diziyi doğru yazmak işe yaramaz. Bir uyarı daha: AlphaFold modellerinde membran yoktur, bu yüzden CD63 gibi zar proteinlerinde transmembran sarmalları bu hesapta çözücüye açık görünür. Uygulama UniProt\'tan transmembran bilgisini çekip bunu ayrıca uyarır.',
            en: 'The practical upshot: put a cleavable linker between two folded domains, somewhere open and flexible — the places where the junction score in the fusion lesson comes out high. Writing the right sequence into a buried or covered stretch achieves nothing. One more caution: an AlphaFold model has no membrane, so in a membrane protein such as CD63 the transmembrane helices read as solvent-exposed here. The app pulls the transmembrane annotation from UniProt and warns you separately.' }
        }
      ]
    },
    {
      id: 'binding',
      title: { tr: 'Mutasyon bağlanmayı nasıl etkiler', en: 'How a mutation affects binding' },
      blurb: { tr: 'Bilinen bir kompleksi ölç, mutasyon yap, farkı oku. Ve yapısı olmayan durumda ne yapılır.',
               en: 'Measure a known complex, mutate, read the difference. And what to do when there is no structure.' },
      steps: [
        {
          run: async () => { await needStructure('1hvr'); clearSelection(); selectTab('bind'); },
          text: {
            tr: 'HIV proteazı yeniden karşımızda, ama bu kez dimer olduğu için elverişli: iki zincir de yapının içinde, yani ölçülecek gerçek bir arayüz var. Taraf A ve Taraf B seçili haldeyken Hesapla\'ya bas. Önemli olan şu: mutasyon yapmadan önce bir kere ölçersen o hal temel alınır, sonraki ölçümler ona göre fark gösterir.',
            en: 'HIV protease again, and this time its being a dimer is the point: both chains are in the structure, so there is a real interface to measure. With sides A and B chosen, press Compute. One thing matters here: measuring once before any mutation sets that state as the baseline, and later measurements are shown against it.' },
          point: 'bnGo',
          check: () => !!state.bindBase,
          hint: { tr: 'Hesapla düğmesine basman gerekiyor.', en: 'You need to press Compute.' }
        },
        {
          run: async () => { selectTab('bind'); },
          text: {
            tr: 'Baştaki sayı gömülen yüzey alanı: iki zincirin bir araya gelerek sudan sakladığı toplam yüzey, burada yaklaşık 4 000 Å². Ölçekte yeri şu: geçici etkileşimler kabaca 1 200–2 000 Å², kalıcı dimerler bunun üstü. Altındaki tablo arayüzü asıl kimin tuttuğunu sıralar; listenin başında Phe99, Leu97, Leu5 ve Ile50 çıkar. Bu rastgele değil: ilk ikisi ile Leu5, iki zincirin uçlarının birbirine ördüğü dört telli beta yaprağıdır, Ile50 ise kapakçığın ucu. Yani hesap, literatürdeki dimerleşme arayüzünü kendiliğinden buluyor.',
            en: 'The first number is buried surface area: the total surface the two chains hide from water by sitting together, about 4,000 Å² here. For scale, transient interactions run roughly 1,200–2,000 Å² and permanent dimers above that. The table below ranks who actually holds the interface, and Phe99, Leu97, Leu5 and Ile50 come out on top. That is not arbitrary: the first two with Leu5 form the four-stranded sheet the two chain ends weave together, and Ile50 is the flap tip. The calculation finds the known dimerisation interface on its own.' }
        },
        {
          run: async () => {
            selectTab('bind');
            const r = residueAt(99, 'A');
            if (r && (!state.muts || !state.muts.size)) { clearSelection(); focusResidue(r.key); try { doMutate(r, 'ALA'); } catch (_) { } }
          },
          text: {
            tr: 'Listenin en başındaki Phe99\'u alanine çevirdim. Şimdi Bağlanma sekmesinde yeniden Hesapla\'ya bas ve sayıların yanındaki farklara bak.',
            en: 'I have changed Phe99, the top of the list, to alanine. Now press Compute again in the Binding tab and look at the differences beside the numbers.' },
          point: 'bnGo',
          check: () => !!(state.muts && state.muts.size),
          hint: { tr: 'Mutasyon uygulanmadıysa Mutasyon sekmesinden Phe99\'u alanine çevir.', en: 'If the mutation did not apply, change Phe99 to alanine in the Mutation tab.' }
        },
        {
          run: async () => { selectTab('bind'); try { if ($('bnGo')) $('bnGo').click(); } catch (_) { } },
          text: {
            tr: 'Gömülen alan yaklaşık 160 Å² düşüyor ve arayüzden üç kalıntı çıkıyor; tuz köprüsü ve temas listesi değişmiyor. Uygulama bunu kendisi yorumluyor: bu kalıntı belirli bir bağ kurmuyordu, arayüzde yüzey kaplıyordu. Doğru okuma da budur — fenilalaninin halkası hidrofobik gömülmeyle katkı veriyordu, bir tuz köprüsüyle değil. Söylemediği şey ise şu: bunun kaç kcal/mol ettiğini vermiyor, ve yapıyı katı sayıyor; gerçekte çevre bir miktar kapanıp açığı kısmen kapatır.',
            en: 'The buried area falls by about 160 Å² and three residues drop out of the interface, while the salt bridge and contact lists stay put. The app reads this out itself: the residue was covering surface rather than making a particular bond. That is the right reading — the phenylalanine ring contributed through hydrophobic burial, not through a salt bridge. What it does not give you is how many kcal/mol that is, and it treats the structure as rigid, where in reality the surroundings close in and make up part of the loss.' }
        },
        {
          run: async () => { try { restoreAll(); } catch (_) { } selectTab('bind'); },
          text: {
            tr: 'Son olarak senin sorduğun duruma gelelim. ApoE ile LDLR ya da APOER2 bağlanmasında bu ölçümü yapamayız, çünkü bu komplekslerin çözülmüş bir yapısı yok — üstteki arama kutusuna LDLR yazıp PDB\'de arattığında bunu kendin görürsün. Böyle bir durumda uygulama sayı uydurmaz; UniProt\'un işaretlediği reseptör bağlanma bölgesini gösterir. ApoE için bu bölge 158–168\'dir (UniProt numarası; makalelerdeki olgun protein numarasıyla 140–150). Oradaki bazik kalıntıları mutasyona sokup yükün ve açıklığın nasıl değiştiğine bakabilirsin — LDLR bağlanması büyük ölçüde bu bazik kümeyle reseptörün asidik LA tekrarları arasındaki elektrostatiğe dayandığı için yük değişimi burada gerçekten bilgi verir. ε2\'nin bilinen zayıf bağlanması da bu mantığın örneğidir: Arg\'ın Cys\'e dönmesi kümeden bir artı yük eksiltir. Bunun bir adım ötesi de var: Füzyon sekmesinden LDLR\'yi getirip bu sekmedeki Kaba yerleştirme ile iki bölgeyi karşı karşıya getirebilirsin. Çıkan düzen bir tahmindir, docking değil, ama üzerindeki ölçüler kesindir; mutasyonun hangi temasları bozacağına dair bir hipotez verir.',
            en: 'Finally, the case you asked about. We cannot run this measurement on ApoE with LDLR or APOER2, because no structure of those complexes exists — type LDLR into the search box above and let it search the PDB, and you will see that for yourself. In that situation the app invents no number; it shows the receptor-binding region UniProt annotates. For ApoE that is 158–168 in UniProt numbering, which is 140–150 in the mature numbering papers use. You can mutate the basic residues there and watch how charge and exposure change — and since LDLR binding rests largely on electrostatics between that basic cluster and the acidic LA repeats of the receptor, a change in charge really does tell you something. The known weak binding of ε2 is this logic in action: an arginine becoming a cysteine takes one positive charge out of the cluster. There is a step beyond that too: fetch LDLR in the Fusion tab and use Rough placing here to bring the two patches together. The arrangement is a guess rather than docking, but the measurements on it are exact, and they give you a hypothesis about which contacts a mutation would break.' }
        }
      ]
    }
  ];

  /* ------------------------------------------------------------------ UI */

  let cur = null, idx = 0, busyStep = false, folded = false;

  // The bar floats over the panel, so the panel has to be told how much room
  // it takes; otherwise the step's own button sits underneath it and cannot be
  // pressed. Folding the bar to one line is the other half of the answer.
  /* A step that asks the reader to press something scrolls that control into
     view and rings it, so the instruction and the control are never in two
     different places. */
  function point(id) {
    for (const e of document.querySelectorAll('.lessonpoint')) e.classList.remove('lessonpoint');
    if (!id) return;
    let e = $(id); if (!e) return;
    // Pointing at a whole panel is no use on a small screen: it cannot fit in
    // the visible strip, so aim at the first control inside it instead.
    const sc0 = e.closest('.tabbody');
    if (sc0) {
      const room = sc0.getBoundingClientRect().height - 18;
      if (e.getBoundingClientRect().height > room) {
        const inner = e.querySelector('button, select, input');
        if (inner) e = inner;
      }
    }
    e.classList.add('lessonpoint');
    // scrollIntoView centres in the viewport, which is not the same as being
    // visible inside the panel's own scroll box; scroll that box by hand.
    const sc = e.closest('.tabbody') || e.parentElement;
    if (!sc) return;
    const bring = () => {
      const scb = sc.getBoundingClientRect();
      const topLimit = scb.top + 8, bottomLimit = scb.bottom - 10;
      const r = e.getBoundingClientRect();
      let dy = 0;
      // A control taller than the visible strip is aligned by its top;
      // chasing its bottom would push its top out of sight.
      if (r.height > bottomLimit - topLimit) dy = r.top - topLimit;
      else if (r.bottom > bottomLimit) dy = r.bottom - bottomLimit;
      else if (r.top < topLimit) dy = r.top - topLimit;
      if (dy) sc.scrollTop += dy;
      const q = e.getBoundingClientRect();
      return q.top >= scb.top - 1 && q.top < scb.bottom;
    };
    if (!bring() && !folded) {
      // Not enough room to bring it into view on this screen: fold the text
      // away, which frees the bar's height, and try once more. The reader can
      // open it again with the chevron.
      folded = true;
      const b2 = bar();
      if (b2) {
        b2.classList.add('collapsed');
        const f = b2.querySelector('.lessonfold');
        if (f) f.textContent = '▴';
      }
      bring();
    }
  }

  function bar() { return $('lessonBar'); }

  /* The bar covers the top of the 3D view, and the viewer centres a structure
     in the whole canvas, so the middle of the protein sat behind the text. It
     is framed as usual and then pushed down by half the bar's height, into the
     space the bar leaves. Framing first makes this repeatable: the pan is
     applied once to a known camera rather than stacking up step after step. */
  let panned = 0;
  function panBelowBar() {
    const v = state.viewer, b = bar();
    if (!v || !b || b.hidden || !state.atoms) return;
    try {
      // undo the previous push first: some tabs do not re-frame, and without
      // this the offset stacked up step after step until the protein walked
      // off the bottom of the view
      if (panned) { v.translate(0, panned, 0); panned = 0; }
      if (typeof frameForTab === 'function') frameForTab(state.tab || 'info');
      const h = b.getBoundingClientRect().height;
      const w = document.getElementById('viewerWrap').getBoundingClientRect().height;
      const dy = Math.round(Math.min(h, w * 0.6) / 2);
      if (dy > 8) { v.translate(0, -dy, 160); panned = dy; v.render(); }
    } catch (_) { }
  }

  function close() {
    cur = null; idx = 0;
    const b = bar(); if (b) { b.hidden = true; b.innerHTML = ''; b.classList.remove('collapsed'); }
    // put the view back where it was: the push was applied to the camera and
    // has to be taken off it, not just forgotten, or the protein stays low in
    // the frame until the page is reloaded
    if (panned && state.viewer) { try { state.viewer.translate(0, panned, 0); } catch (_) { } }
    panned = 0;
    document.body.classList.remove('lesson-on');
    if (state.viewer) setTimeout(() => {
      try {
        state.viewer.resize();
        state.viewer.zoomTo();
        state.viewer.render();
      } catch (_) { }
    }, 220);
    point(null);
  }

  function list() {
    const box = $('lessonList'); if (!box) return;
    box.innerHTML = '';
    for (const L0 of LESSONS) {
      const b = el('button', 'lessonpick');
      b.innerHTML = '<b>' + S(L0.title) + '</b><br><span class="muted small">' + S(L0.blurb) + '</span>';
      b.onclick = () => { $('lessonDlg').close(); start(L0.id); };
      box.appendChild(b);
    }
  }

  function start(id) {
    cur = LESSONS.find((x) => x.id === id) || LESSONS[0];
    idx = 0;
    document.body.classList.add('lesson-on');
    if (state.viewer) setTimeout(() => { try { state.viewer.resize(); } catch (_) { } }, 220);
    draw();
  }

  async function go(d) {
    if (busyStep || !cur) return;
    const next = idx + d;
    if (next < 0) return;
    if (next >= cur.steps.length) { close(); return; }
    idx = next;
    await draw();
  }

  async function draw() {
    const b = bar(); if (!b || !cur) return;
    const step = cur.steps[idx];
    b.hidden = false;
    b.innerHTML = '';
    b.classList.toggle('collapsed', folded);
    busyStep = true;
    const head = el('div', 'lessonhead');
    head.innerHTML = '<b>' + S(cur.title) + '</b> <span class="muted small">' +
      (idx + 1) + ' / ' + cur.steps.length + '</span>';
    const fold = el('button', 'ghost sm lessonfold', folded ? '▴' : '▾');
    fold.title = S({ tr: 'Metni küçült / aç', en: 'Fold the text away / open it' });
    fold.onclick = () => {
      folded = !folded;
      b.classList.toggle('collapsed', folded);
      if (!folded) b.style.maxHeight = '';
      fold.textContent = folded ? '▴' : '▾';
      setTimeout(panBelowBar, 60);
    };
    head.appendChild(fold);
    const x = el('button', 'ghost sm', '✕');
    x.onclick = close; x.title = S({ tr: 'Dersi kapat', en: 'Close the lesson' });
    head.appendChild(x);
    b.appendChild(head);
    const body = el('p', 'lessontext', S(step.text));
    b.appendChild(body);
    const row = el('div', 'row gap lessonnav');
    const back = el('button', 'ghost sm', S({ tr: '‹ Geri', en: '‹ Back' }));
    back.disabled = idx === 0;
    back.onclick = () => go(-1);
    const fwd = el('button', 'sm', idx === cur.steps.length - 1
      ? S({ tr: 'Bitir', en: 'Finish' }) : S({ tr: 'İleri ›', en: 'Next ›' }));
    fwd.onclick = () => go(1);
    row.appendChild(back); row.appendChild(fwd);
    b.appendChild(row);

    if (step.run) { try { await step.run(); } catch (e) { body.appendChild(el('span', 'muted small', ' (' + e.message + ')')); } }
    busyStep = false;
    // The hint line appears a moment later and makes the bar taller, which
    // moves everything; point again once that has settled.
    setTimeout(() => point(step.point), 120);
    setTimeout(() => point(step.point), 800);
    setTimeout(panBelowBar, 320);

    // A step that asks something of the reader keeps Next shut until it is done.
    // a handle to give the text more or less room, and a tap to fold it
    const grip = el('div', 'lessongrip');
    grip.appendChild(el('span'));
    bindBarGrip(grip, b, fold);
    b.appendChild(grip);

    autoFold(b, fold);

    if (step.check) {
      const tick = () => {
        let ok = false;
        try { ok = !!step.check(); } catch (_) { ok = false; }
        fwd.disabled = !ok;
        if (!ok && !row.querySelector('.lessonhint')) {
          const h = el('span', 'lessonhint muted small', S(step.hint || { tr: 'Bu adımı tamamla.', en: 'Complete this step.' }));
          row.appendChild(h);
        }
        if (ok) { const h = row.querySelector('.lessonhint'); if (h) { h.remove(); point(null); } }
        if (cur && cur.steps[idx] === step) setTimeout(tick, 400);
      };
      tick();
    }
  }

  /* The bar lives inside the 3D view, so when the reader drags the panel up
     there may be no room for prose at all. Below that point it folds itself
     to a single line rather than swallowing what is left of the picture. */
  function autoFold(b, fold) {
    const w = document.getElementById('viewerWrap');
    if (!w) return;
    const apply = () => {
      const tight = w.getBoundingClientRect().height < 235;
      if (tight && !folded) {
        folded = true; b.classList.add('collapsed');
        if (fold) fold.textContent = '▴';
      }
    };
    apply();
    if (window.ResizeObserver && !b._ro) {
      b._ro = new ResizeObserver(apply);
      b._ro.observe(w);
    }
  }

  function bindBarGrip(grip, b, fold) {
    let drag = null;
    const w = document.getElementById('viewerWrap');
    grip.addEventListener('pointerdown', (e) => {
      drag = { y: e.clientY, h: b.getBoundingClientRect().height, moved: 0 };
      grip.setPointerCapture(e.pointerId);
      e.preventDefault();
    });
    grip.addEventListener('pointermove', (e) => {
      if (!drag) return;
      const dy = e.clientY - drag.y;
      drag.moved = Math.max(drag.moved, Math.abs(dy));
      if (folded && dy > 6) { folded = false; b.classList.remove('collapsed'); if (fold) fold.textContent = '▾'; }
      const lim = w ? w.getBoundingClientRect().height : 400;
      const h = Math.max(44, Math.min(lim, drag.h + dy));
      b.style.maxHeight = Math.round(h) + 'px';
    });
    const end = (e) => {
      if (!drag) return;
      const tap = drag.moved < 6;
      drag = null;
      try { grip.releasePointerCapture(e.pointerId); } catch (_) { }
      if (tap && fold) fold.click(); else setTimeout(panBelowBar, 60);
    };
    grip.addEventListener('pointerup', end);
    grip.addEventListener('pointercancel', end);
  }

  function relabel() { if (cur) draw(); list(); }

  return { LESSONS: LESSONS, start: start, close: close, list: list, relabel: relabel,
           open: () => { list(); $('lessonDlg').showModal(); } };
})();
