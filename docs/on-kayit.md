# Ön kayıt — pilot (prereg-v1)

**Proje:** Referansta eğitilmiş kromatin modelleri pangenomu görebiliyor mu?
**Kayıt biçimi:** Git etiketi `prereg-v1` (zaman damgası = etiketin commit tarihi). OSF'e sonradan da yüklenebilir.
**Kapsam:** El kitabı v4 / `analiz-kurallari.md` kurallarının **1 günlük pilot** ölçeğine uyarlanmış hâli.
Bu belge etiketlendiği anda, referans dışı ya da referans içi kontrol pencerelerinde **hiçbir model skoru üretilmemiştir**
ve benzerlik katmanları hesaplanmamıştır (`scripts/08_score.py` etiket yoksa çalışmaz).

Etiketlemeden önce görülenler (izinli ön inceleme): dosya listesi ve biçimleri, hizalama blokları, ekleme sayıları ve
uzunlukları, erişilebilirlik yüzdesi ve derinliğin **marjinal** dağılımları, yalnızca GRCh38 referans dizisinde yapılan
kurulum kontrolü (`results/setup_check.json`).

## 1. Hipotezler

| Kod | İfade | Statü |
|---|---|---|
| H1 | Model başarısı, elemanın GRCh38'deki en yakın paraloğuna benzerliği azaldıkça düşer; TE sınıfı, yaş (RepeatMasker ıraksaması), derinlik, GC ve uzunluk kontrol edildikten sonra da sürer. | Betimleyici + regresyon |
| **H1b** | Yüksek benzerlikli (>%95), erişilebilirliği uyuşmayan çiftlerde model tahmini gözlenen kopyayı değil referans paraloğunu izler. | **Tek birincil test** |
| H2 | Hata TE sınıflarına ve yaşa eşit dağılmaz. | İkincil, FDR |

H3 (KZFP) pilotta yok.

## 2. Veri

- **Kaynak:** `s3://hprc-epigenome/samples/<birey>/` — `hap{1,2}_vs_hg38.gz` (haplotip→GRCh38 hizalama blokları),
  `fiberseq.PacBio.all.fire.coverage.bw`, `fiberseq.PacBio.all.percent.accessible.bw`, `RepeatMasker.hap{1,2}.bb`.
  Assembly dizileri: `s3://human-pangenomics` (HPRC release 2).
- **Bireyler:** kova listesindeki PacBio Fiber-seq'li bireyler alfabetik sırayla; HG002 hariç (RepeatMasker izi yok).
  **Sabit liste (10 birey):** HG01123, HG01258, HG01358, HG01361, HG01891, HG02071, HG02074, HG02132, HG02135, HG02257.
  **İki aşamalı yürütme** (ağ hızı ~2 MB/s, birey başına ~8 GB): *ara analiz* = izleri ilk inen 4 birey
  (HG01123, HG01258, HG01358, HG01361), "ara sonuç" olarak etiketlenir; *ana analiz* = 10 bireyin tamamı.
  **H1b'nin bağlayıcı sonucu ana analizdir**; ara sonuç yalnızca betimleyicidir ve ona bakılarak hiçbir kural,
  eşik ya da birey listesi değiştirilmez. Ana analiz tamamlanamazsa bu açıkça yazılır ve ara sonuç "pilot" olarak kalır.
- **Referans dışı eleman (ekleme):** haplotipte hiçbir hizalama bloğuyla örtülmeyen aralık; uzunluk 250 bp – 50 kb;
  iki yanındaki bloklar aynı GRCh38 kromozomu ve yönünde; aradaki GRCh38 boşluğu ≤ 50 bp ya da ekleme uzunluğunun
  %10'undan kısa (`scripts/02_nonref.py`).
- **Referans içi kontrol:** aynı haplotiplerde, ≥ 60 kb'lik hizalama bloklarının içinden, her ekleme için uzunluğu
  eşleşen 3 rastgele aralık (tohum 20261201). Analize yalnızca ChromBPNet fold_0 **test kromozomlarına**
  (chr1, chr3, chr6) hizalananlar ve uzunluğu ≥ 1.057 bp olanlar girer.

## 3. Etiketler

Kovada FIRE peak (FDR) dosyası yok; etiket, izlerden türetilir (**sapma S1**).
Aralık içinde FIRE kapsamının en yüksek olduğu nokta "tepe" sayılır.

| Durum | Kural |
|---|---|
| Derinlik | Komşulukta (±5 kb) FIRE kapsamı ÷ erişilebilir yüzde oranının medyanı ≥ 10 fiber; aksi hâlde "bilinmiyor" |
| Açık | Tepede erişilebilir fiber oranı ≥ %25 **ve** ≥ 3 FIRE fiberi |
| Kapalı | Aralığın hiçbir noktasında 1'den fazla FIRE fiberi yok (tek fiber = kendiliğinden açıklık gürültüsü sayılır) |
| Belirsiz | Arada kalanlar; analize girmez |

Eşik gerekçesi (yalnızca ilk bireyin, HG01123, marjinal dağılımına bakılarak; katman ve skor görülmeden):
haplotip başına medyan derinlik 16 fiber olduğundan tek bir FIRE fiberi zaten ~%6 eder; "≤ %5" kuralı fiilen
"sıfır fiber" anlamına geliyordu. Bu eşiklerle HG01123'te uzun eklemelerin ~%3,5'i açık; aynı bireyin iki haplotipi
arasında etiket uyumu %99, κ = 0,78 (n = 1.224 lokus).

- **Lokus kümesi (eleman):** GRCh38 ekleme noktaları ≤ 100 bp uzaklıkta ve uzunluk oranı ≥ 0,8 olan gözlemler
  (dizi kümelemesi yerine konum kümelemesi — **sapma S2**).
- **Lokus etiketi:** bilinen gözlemlerin hepsi açıksa *pozitif*, hepsi kapalıysa *negatif*, karışıksa *değişken*
  (birincil analize girmez, ayrı raporlanır).
- **Temsilci alel:** pozitif/değişken → erişilebilirliği en yüksek açık gözlem; negatif → derinliği en yüksek kapalı gözlem.
- **SD:** GRCh38 ekleme noktası UCSC `genomicSuperDups` içindeyse SD sayılır ve birincil analizden çıkar
  (assembly'de kendine hizalama yerine — **sapma S3**).
- **Etiket güvenilirliği:** aynı bireyin iki haplotipi ve farklı bireyler arasında açık/kapalı uyumu ve Cohen κ.
  Ham m6A duyarlılık analizi pilotta yok (modbed dosyaları ~95 GB/haplotip — **sapma S4**).

## 4. Model girdisi

- Pencere: tepe ± 1.057 bp (2.114 bp), **haplotip assembly'sinden**; referans flankı eklenmez.
  Kapalı elemanlarda FIRE yoksa merkez aralığın ortasıdır.
- `nonref_frac` = penceredeki ekleme bazlarının oranı; birincil analiz `nonref_frac` > 0,5.
- Contig ucuna taşan ya da N içeren pencereler atılır.
- **Genişletilmiş küme (ikincil):** SD dışı, 0,25 < `nonref_frac` ≤ 0,5 olan lokuslar ayrıca aranır ve skorlanır;
  birincil sonuçlara karışmaz, "birincil + genişletilmiş" duyarlılık analizi olarak ayrı raporlanır.

## 5. Benzerlik katmanları

- **Sorgu:** pencerenin merkezî 1.000 bp'sinin ekleme içinde kalan kısmı (≥ 500 bp; kısaysa eleman atılır).
  Gerekçe: referans flankı ekleme noktasına %100 hizalanır ve paralog benzerliğini şişirir.
- **Arama:** BLAST+ 2.17 `megablast` → GRCh38 birincil montajı (alt/decoy/random/Un hariç), `-evalue 1e-10 -max_hsps 10`.
  minimap2 ve nhmmer Windows'ta yok; dc-megablast ölçülen hızla (>10 sn/sorgu) bütçeye sığmıyor (**sapma S5**).
- **Özdeşlik:** eşleşen baz ÷ sorgu uzunluğu; aynı kromozom ve yönde, sorguda çakışmayan HSP'ler zincirlenir.
  Hit sayılması için sorgunun ≥ %80'i hizalanmalı. Çoklu hitte en yüksek özdeşlik.
- **Katmanlar (3):** **A** = hit yok ya da < %80 · **B** = %80–95 (sınırlar dahil) · **C** = > %95.
  megablast %80'in altını güvenilir ayıramadığı için "eşleşme yok" ve "< %80" baştan birleşiktir (el kitabındaki
  birleştirme kuralının önceden uygulanması).
- **Ortak değişken:** hit sayısı = özdeşliği ≥ %80 ve kapsaması ≥ %50 olan HSP sayısı (kromozom başına 10 ile sınırlı), log(1+n).
- **Arama alt kümesi (bütçe):** birincil ve genişletilmiş kümelerin her birinde tüm pozitif ve değişken lokuslar + negatiflerden tohumlu (20261202)
  rastgele seçilen 4 × (pozitif sayısı) lokus. Seçim katman bilinmeden yapılır.
- hashFrag çapraz kontrolü ve CHM13 durumu pilotta yok (**sapma S6**).

## 6. Modeller ve skorlar

| Model | Rol | Skor |
|---|---|---|
| ChromBPNet, GM12878 ATAC (ENCSR637XSC, fold_0, `chrombpnet_nobias`) | Birincil | log-sayım çıkışı; ileri ve ters tümleyenin ortalaması |
| 6-mer lojistik regresyon (GM12878 ATAC peak'leri vs GC eşleşmeli arka plan; eğitim: chr1,3,6,8,20 dışı otozomlar) | Basit dizi baseline'ı (gkm-SVM yerine — **sapma S7**) | Karar fonksiyonu, merkezî 1.000 bp |
| Paralog etiketini kopyala | Ezber baseline'ı | En yakın GRCh38 paraloğunun hizalanan aralığı ENCODE GM12878 ATAC peak'iyle (ENCFF748UZH) örtüşüyor mu |

- AlphaGenome, motif sayımı, DeepSHAP/TF-MoDISco pilotta yok (**sapma S8**).
- **İkili tahmin eşiği:** her model için, referans içi kontrol kümesinde Youden J'yi (duyarlılık + özgüllük − 1)
  en büyük yapan skor. Eşik referans dışı elemanlara bakılmadan belirlenir.
- **Kurulum kontrolü (yapıldı, yalnızca GRCh38):** test kromozomlarında 2.000 ENCODE peak'i vs 2.000 GC eşleşmeli
  arka plan; ChromBPNet AUROC ≥ 0,85 değilse kurulum hatalı sayılır. Model kartındaki Pearson r karşılaştırması
  GM12878 bigWig'i gerektirdiği için yapılmadı (**sapma S9**).

## 7. Birincil test — H1b

- **Çift:** C katmanındaki (özdeşlik > %95, kapsama ≥ %80) birincil küme elemanı (pozitif ya da negatif) ile en yakın
  GRCh38 paraloğu.
- **Uyuşmayan çift:** eleman açık & paralog GM12878 ATAC'ta kapalı, ya da eleman kapalı & paralog açık.
- **İstatistik:** T = uyuşmayan çiftlerde ChromBPNet ikili tahmininin **paraloğun** etiketine eşit olma oranı.
  Paralog-kopyala baseline'ı bu çiftlerde tanım gereği T = 1 verir (ve her seferinde yanılır); "ezber yok, model
  gözleneni izliyor" durumunda T < 0,5 beklenir. Bu yüzden test: **T'nin 0,5'ten farkı, iki yönlü kesin binom testi, α = 0,05.**
  (El kitabındaki "baseline'dan fark" ifadesinin işlemsel tanımı budur; yorum notu §10.)
- **Adlandırma:**
  - T > 0,5 ve p < 0,05 → **"H1b ile uyumlu: model paraloğu izliyor"**
  - T < 0,5 ve p < 0,05 → **"H1b desteklenmedi: model gözlenen kopyayı izliyor"**
  - p ≥ 0,05 ya da uyuşmayan çift sayısı < 20 → **"belirsiz"**
- Test bir kez, bu tanımla çalıştırılır. T ile birlikte Wilson %95 GA ve n verilir.
- **Zorunlu yorum kontrolleri (ikincil, betimleyici):** (i) T'nin yöne göre ayrımı (açık-eleman/kapalı-paralog ve tersi);
  (ii) aynı gözlenen etikete sahip A ve B katmanı elemanlarında modelin hata oranı — C'deki "paraloğu izleme" bundan
  yüksek değilse sonuç ezber değil genel başarısızlıktır; (iii) paraloğun GRCh38 dizisi de skorlanır: Δ = skor(eleman) −
  skor(paralog); uyuşmayan çiftlerde Δ'nın işareti gözlenen farkın yönünde mi (işaret testi); (iv) aynı analiz 6-mer baseline'ıyla.

## 8. İkincil analizler

- **Katman başarısı (H1):** her katman (A, B, C) ve referans içi kontrol (R) için AUROC ve negatif:pozitif oranı 4:1'e
  ağırlıklandırılmış AUPRC (prevalansa göre normalize: (AUPRC − 0,2) / 0,8). Güven aralığı: lokus düzeyinde bootstrap,
  B = 1000, yüzdelik %95. Katman − R farkı: iki küme bağımsız yeniden örneklenir.
  Fark aralığı hem 0'ı hem ±0,05'i kapsıyorsa "belirsiz". Pozitif sayısı < 30 olan katman "yetersiz n" olarak işaretlenir
  (el kitabındaki ≥ 200 eşiği pilot ölçekte karşılanamaz — **sapma S10**).
- **Karıştırıcı modeli:** logit(doğru ikili tahmin) ~ özdeşlik + TE sınıfı + RepeatMasker ıraksaması + log(derinlik) + GC +
  log(uzunluk) + log(1 + hit sayısı). Özdeşlik katsayısı (%10'luk artış başına olasılık oranı) ve %95 GA raporlanır.
  Duyarlılık: gözlenen etiket ortak değişken olarak eklenir.
- **Modeller arası uyum:** katman içi Spearman ρ (ChromBPNet vs 6-mer).
- **H2:** hata oranı ~ TE sınıfı (n ≥ 20 olan sınıflar; ki-kare), pozitiflerde kaçırma oranı ~ TE sınıfı, hata ~ ıraksama
  üçte birlikleri. Benjamini–Hochberg FDR, q < 0,05. H1 sonucu ne olursa olsun yürütülür.
- **Değişken lokuslar:** sayısı ve skor dağılımı ayrı raporlanır.

## 9. Asgari afiş seti

(a) etiket güvenilirliği ve katman tablosu · (b) katman başına AUROC/AUPRC ve düzeltilmiş özdeşlik etkisi ·
(c) uyuşmayan çift analizi (H1b) · (d) bir örnek lokus (IGV yerine izlerden çizilen kesit; seçim kuralı: izleri saklanan
bireylerde, birincil kümedeki pozitif lokuslar arasında tepe erişilebilirliği en yüksek olan).
Şekiller `scripts/09_analysis.py` ile tek komutta üretilir; afiş yalnızca `v1.0` etiketinden.

## 10. Bilinen sınırlar (sonuçtan önce yazıldı)

1. **Hücre/deney uyumsuzluğu:** model GM12878 ATAC-seq ile eğitildi; etiketler başka bireylerin LCL Fiber-seq ölçümü.
   Referans içi kontrol (R) bu uyumsuzluğun tabanını verir; katman farkları R'ye göre yorumlanır.
2. **Paralog etiketi gürültülü:** > %95 özdeş kopyalarda kısa okuma ATAC haritalanabilirliği düşüktür; "kapalı paralog"
   kısmen haritalanamama olabilir. H1b'nin "eleman açık / paralog kapalı" yönü bu yüzden temkinli okunur.
3. **Dizi neredeyse aynıysa** yalnızca diziye bakan bir model iki kopyaya benzer skor verir; paraloğu "izlemek"
   ezberden değil, dizinin ayırt edici olmamasından da doğabilir (§7 kontrol iii bunun için).
4. Pozitif pencereler tepe merkezli, negatifler aralık ortası merkezlidir; aynı kural R kümesinde de geçerlidir.
5. Pilot ölçek: az birey; güven aralıkları geniş olacaktır. Sonuçlar afişte "pilot" olarak etiketlenir.
6. Danışman onayı yok (K2-danışman açık); ön kayıt dış gözden geçirilmemiştir.

## 11. Sapma kaydı

Yukarıdaki S1–S10 el kitabı v4'e göre sapmalardır ve gerekçeleriyle bu belgede kayıtlıdır.
Etiketten sonraki her yeni sapma `docs/sapmalar.md` dosyasına tarihle yazılır.
