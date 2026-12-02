# Kapılma (scoop) günlüğü — rakip / literatür taraması

**Tarama tarihi:** 2026-12-02 · **Sonraki tarama:** 2026-12-16 (iki haftada bir, aynı sorgularla)
**Hazırlayan:** ajan taraması (karar insanlarda). **Kapsam:** dizi→erişilebilirlik modellerinin (ChromBPNet, AlphaGenome, Enformer/Borzoi, gkm-SVM) referansta OLMAYAN gerçek pangenom eklemelerinde, ölçülmüş Fiber-seq/FIRE erişilebilirliğine karşı değerlendirilmesi; paralog kimliğine göre katmanlama; "uyumsuz paralog çifti" ezber testi.

**Okuma kuralları**
- **[D]** = doğrulandı: sayfayı/kaydı bu taramada kendim çektim (URL yanında). **[Ç]** = çıkarım. **[X]** = doğrulanamadı.
- Tam metinler bir özetleyici araç üzerinden okundu; araç alıntıları ~125 karakterle sınırlıyor. Bu yüzden aşağıdaki "alıntılar" kısa parçalardır; makaleye atıf yapmadan önce PDF'ten gözle teyit edin.
- Ek (supplementary) dosyaların HİÇBİRİ okunmadı.

---

## 1. Sabit sorgu listesi (her taramada aynen tekrar)

### 1a. Serbest metin (bioRxiv arama kutusu, Google Scholar, genel web araması)

| # | Sorgu |
|---|---|
| S1 | `non-reference insertion chromatin accessibility deep learning model evaluation pangenome` |
| S2 | `pangenome Fiber-seq sequence model evaluation ChromBPNet haplotype assembly` |
| S3 | `ChromBPNet personal genome structural variant accessibility prediction` |
| S4 | `homology leakage paralog memorization chromatin accessibility sequence model hashFrag` |
| S5 | `FiberTron Fiber-seq deep learning` (+ atıf yapanlar) |
| S6 | `Human Pangenome Reference Consortium release 2 Fiber-seq non-reference accessible elements` |
| S7 | `AlphaGenome OR Borzoi evaluation personal genome assemblies insertions structural variants chromatin accessibility long-read` |
| S8 | `Fiber-seq segmental duplications paralog-specific accessibility HPRC` |
| S9 | `sequence-to-function model T2T-CHM13 novel sequence "not in GRCh38" chromatin accessibility generalization` |
| S10 | `polymorphic transposable element insertions chromatin accessibility prediction deep learning pangenome Fiber-seq OR ATAC-seq` |

### 1b. Europe PMC (REST: `https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=...&format=json`) — tarih aralığını her seferinde son taramadan bugüne çekin

| # | Sorgu (aynen) | 2026-12-02 isabet |
|---|---|---|
| E1 | `"Fiber-seq" AND (pangenome OR HPRC)` (2025-06-01→) | 14 |
| E2 | `(ChromBPNet OR AlphaGenome OR Borzoi OR Enformer) AND ("non-reference" OR pangenome OR "structural variants") AND SRC:PPR` (2025-09-01→) | 4 |
| E3 | `("non-reference" OR "nonreference" OR "pangenome") AND (insertion OR insertions) AND ("sequence-to-function" OR AlphaGenome OR "deep learning") AND (accessibility OR regulatory) AND SRC:PPR` (2025-09-01→) | 4 |
| E4 | `("Fiber-seq" OR "FIRE peaks") AND ("deep learning" OR ChromBPNet OR AlphaGenome OR Enformer OR Borzoi) AND SRC:PPR` (2025-09-01→) | 1 (FiberTron) |
| E5 | `("personal genome" OR "personal genomes" OR "haplotype-resolved" OR "donor-specific") AND (ChromBPNet OR AlphaGenome OR Borzoi OR Enformer OR "gkm-SVM") AND (accessibility) AND SRC:PPR` (2026-03-01→) | 0 |
| E6 | `(TITLE:"non-reference" OR TITLE:pangenome OR TITLE:"personal genome" OR TITLE:"personalized genome" OR TITLE:insertions) AND ("deep learning" OR "sequence-to-function" OR "sequence model") AND (accessibility OR ATAC OR "Fiber-seq")` (2025-01-01→) | 12 |
| E7 | `(paralog OR paralogous OR "segmental duplication" OR homology) AND (memorization OR leakage) AND ("chromatin accessibility" OR "sequence-to-function" OR Enformer OR ChromBPNet)` (2025-01-01→) | 232 (çok gürültülü; yalnızca ilk 60 görüldü, ilgili yok) |
| E8 | `AUTH:"Stergachis AB" AND SRC:PPR` (2026-01-01→) — Fiber-seq grubunun ön baskıları | 19 |
| E9 | `AUTH:"Wang T" AND ("transposable" OR "mobile element") AND (pangenome OR HPRC)` (2026-01-01→) | 13 |
| E10 | `hashFrag OR (TITLE:"homology" AND TITLE:"leakage" AND AUTH:"de Boer")` — yayımlanma durumu | 1 (hâlâ ön baskı) |

**Bu taramada yapılamayanlar [X]:** bioRxiv'in kendi arama arayüzü ve Google Scholar doğrudan sorgulanamadı (araç erişimi yok); S1–S10 genel web aramasıyla, ön baskılar Europe PMC `SRC:PPR` üzerinden tarandı. E7'nin 61–232. sonuçları okunmadı — E7 bir sonraki turda `SRC:PPR` ile daraltılmalı. İki geniş Europe PMC sorgusu zaman aşımına uğradı ve daha dar E1/E2 ile değiştirildi.

---

## 2. İsabetler ve örtüşme değerlendirmesi

Örtüşme ölçütü: **tam** = gerçek referans-dışı pangenom eklemeleri + dizi→erişilebilirlik modeli + ölçülmüş erişilebilirlik. **kısmi** = bu üçlüden ikisi ya da aynı kavramsal test (ezber/homoloji) başka veride. **yok** = yalnızca bağlam.

| # | Çalışma | Tarih | DOI / URL | Bulgu (tek cümle) | Örtüşme | Gerekçe |
|---|---|---|---|---|---|---|
| 1 | Rafi, Kiyota, Yachie, de Boer — *Characterizing homology-induced data leakage and memorization in genome-trained sequence models* (hashFrag), bioRxiv v2 | ilk 2025-01-24; v2 başlığı değişmiş | 10.1101/2025.01.22.634321 | Homolog dizilerde modeller ezberlenmiş ilişkilere dayanıyor; ezber ChromBPNet, DREAM-RNN ve Enformer için doğrudan ölçülmüş. | **kısmi (yüksek)** | Ezber testinin kavramsal olarak en yakın işi; ama yalnızca referans genom içi (kromozom bölmeleri), referans-dışı dizi / pangenom / Fiber-seq yok. |
| 2 | Eftychiou … Demeulemeester — *FiberTron enables regulatory variant effect prediction and testing from multi-omic long reads of a single sample*, bioRxiv | 2026-11-24 | 10.64898/2026.11.13.762587 | 524 kb diziden baz çözünürlüğünde 5mC, Fiber-seq erişilebilirliği (6mA) ve RNA kapsamı tahmini; örnek-içi varyant etkisi. | **kısmi** | Fiber-seq + dizi modeli + SV puanlama var; pangenom/HPRC, referans-dışı ekleme sınıfı, paralog/homoloji analizi yok (bkz. §3.1). |
| 3 | Lucas, Hebbar, Liao, Macias-Velasco, Novak … — *HPRC2: A human pangenome reference…*, bioRxiv | 2026-07-22 | 10.64898/2026.07.21.739710 · PMC13419748 | 38 LCL'de Fiber-seq; 568.430 konsensüs tepe, 51.111'i GRCh38'de olmayan lokuslarda (%9,0). | **kısmi (veri kaynağı)** | Bizim gerçeklik (ground truth) verimizin kaynağı; dizi→işlev modeli değerlendirmesi yok (ChromBPNet/Enformer/AlphaGenome adları metinde geçmiyor). |
| 4 | Zhang, Lin, Chen, Liu, Zha, Feng — *Limited cross-model agreement in predicted RNA effects of complete non-reference human insertions*, Research Square | 2026-11-24 | 10.21203/rs.3.rs-11548505/v1 | AlphaGenome ve Borzoi, GRCh38+CHM13'te olmayan 400 eklemede (318 puanlanabildi) RNA etkisi tahmininde neredeyse hiç uyuşmuyor (Spearman ≈ 0, işaret uyumu ≈ %49). | **kısmi (en yeni, izlenmeli)** | Referans-dışı eklemeler + derin model VAR; fakat çıktı RNA, erişilebilirlik değil; ölçülmüş doğrulama yok denecek kadar az (9/33 lokus, yazarlar "yetersiz" diyor); paralog katmanlaması belirtilmemiş. Yalnızca özet okundu. |
| 5 | Tu, Spiro, Chikina, Mostafavi — *A modality gap in personal-genome prediction by sequence-to-function models*, bioRxiv | 2026-02-03 | 10.64898/2026.02.01.702969 | AlphaGenome kişisel genomlarda erişilebilirlik varyasyonunda kalıtım tavanına yaklaşıyor, ifade için taban çizgisinin altında (1000G LCL ATAC n=100). | **kısmi** | Kişisel genom + ölçülmüş erişilebilirlik var; ama yalnız SNP/kısa indel, "Structural variants … were excluded"; pangenom "gelecek iş" olarak anılıyor. |
| 6 | Dixon-Luinenburg, Bajwa, Vollger, Stergachis, Streets, Ioannidis — *Epigenetic conditioning improves sequence-based modeling…* (MethylSeqNet), bioRxiv | 2026-06-07 | 10.64898/2026.06.02.729723 | Borzoi kodlayıcısı CpG metilasyonuyla koşullandırılıyor; GM12878 Fiber-seq ile haplotip düzeyi değerlendirme. | **kısmi (düşük)** | Fiber-seq grubu + dizi modeli; ama hg38 + yalnız SNP'li haplotipler, referans-dışı ekleme/pangenom yok (metnin ilk yarısı okundu). |
| 7 | Ribeiro-dos-Santos & Maurano — *Iterative improvement of deep learning models using synthetic regulatory genomics*, Genome Res 35(11):2539–2549 | 2025-11 | 10.1101/gr.280540.125 · PMC12581950 | Enformer, mühendislik ürünü silme/ters çevirme/yeniden düzenlemelerde referansa benzeyen dizilerde en iyi, sıra/yön değişince zayıf; ince ayar hatayı düşürüyor. | **kısmi** | "Referanstan uzaklaştıkça bozulma" fikri aynı; veri sentetik yapılar, doğal pangenom eklemesi değil. |
| 8 | Macias-Velasco … Wang — *Benchmarking genome choice in functional genomics analyses*, Nat Commun 17:6837 | 2026-05-26 | 10.1038/s41467-026-73663-3 · PMC13389040 | 5 bireyde ATAC/RNA/WGBS/Hi-C: varyansın %57,5–78,5'i birey, %0,002–7,85'i genom seçimi; sinyalin ~%2'si yalnız kişisel derlemede görünüyor. | **yok / bağlam** | Hizalama referansı karşılaştırması; derin model yok. Referans-dışı AluY5a örneği metilasyonla gösterilmiş. |
| 9 | Ren … Stergachis, Vollger, Schweppe, Eichler — *Pangenome discovery and characterization of human protein-coding duplicated genes*, bioRxiv | 2026-08-06 | 10.64898/2026.08.05.743125 | Çoğaltılmış genler/psödogenlerde HPRC Fiber-seq promotör erişilebilirliği ("78 haplotypes with paired Fiber-seq data"). | **kısmi (veri/biyoloji)** | Paraloglarda ölçülmüş Fiber-seq var; hiçbir dizi→işlev modeli yok (yalnız AlphaMissense). HPRC2'nin "Ren et al., in preparation" eşlikçisi olması **[Ç]**. |
| 10 | Jiang, Zhuo, Li, Dong, Zhang, Li, Macias-Velasco, HPRC, Wang — *Pangenome-resolved polymorphic transposable elements reveal human regulatory evolution in action*, bioRxiv | 2026-09-30 | 10.64898/2026.09.24.754167 | HPRC2'de 64.783 ayrışan poli-TE lokusu (23.638 MEI + 41.145 MEI-dışı); metilasyon, eQTL. | **yok / veri kaynağı** | TE kataloğu; erişilebilirlik ve derin model yok (ana metin; Yöntemler ekte, okunmadı). |
| 11 | Dong … Wang — *Human panepigenome represents epigenomic diversity*, bioRxiv | 2026-08-23 | 10.64898/2026.08.19.745838 | 440 haplotip çözümlü HiFi metilomu; yalnız 5mC. | **yok** | Erişilebilirlik ve dizi modeli değerlendirmesi yok (ilk 100k karakter okundu). |
| 12 | Goubert … Groza — *…epigenetic characterization of transposable elements with GraffiTE*, bioRxiv | 2026-11-09 | 10.64898/2026.11.06.764993 | 20 CARTaGENE örneğinde MEI metilasyonu; Fiber-seq yalnızca gelecek uygulama olarak anılıyor. | **yok** | Erişilebilirlik ölçümü ve model yok. |
| 13 | Zhuo … Wang — *Characterizing cytosine methylation of polymorphic TE insertions using the human pangenome resources*, Genome Res | 2026-06-01 | 10.1101/gr.281571.125 | Polimorfik TE eklemelerinin metilasyonu. | **yok** | Yalnız kayıt/başlık görüldü; metilasyon çalışması. |
| 14 | Rastogi et al. — *Fine-tuning sequence-to-expression models on personal genome and transcriptome data*, Genome Biol | 2026-05-25 | 10.1186/s13059-026-04091-1 | (yalnız başlık görüldü) | **yok [X]** | İfade odaklı; tam metin okunmadı. |
| 15 | Real et al. — *Genetic diversity and regulatory features of human-specific NOTCH2NL duplications*, Cell Genomics | 2026-03-30 | 10.1016/j.xgen.2026.101194 | Arama özetine göre organoidlerde Fiber-seq ile paraloga özgü elemanlar. | **yok / bağlam [X]** | Tam metin okunmadı; model değerlendirmesi olduğuna dair işaret yok. |
| 16 | Cheng et al. — *AlphaGenome Atlas…*, medRxiv | 2026-09-20 | 10.64898/2026.09.16.26363192 | (yalnız başlık) referans genomun in silico mutagenezi. | **yok [X]** | Referans tabanlı; okunmadı. |

Kaynak URL'leri: Europe PMC kayıtları (E1–E10 sorguları), `https://pmc.ncbi.nlm.nih.gov/articles/PMC13419748/`, `https://www.biorxiv.org/content/<DOI>v1.full` (2, 5, 6, 9, 10, 11, 12), `https://www.biorxiv.org/content/10.1101/2025.01.22.634321v2.full` (1).

---

## 3. Açık kontrol listesi — yanıtlar

### 3.1 FiberTron tam metninde SV / referans-dışı ekleme değerlendirmesi var mı?

**Yanıt: SV puanlaması VAR; pangenom / referans-dışı ekleme değerlendirmesi YOK.** [D — tam metin HTML'i üç parça hâlinde (0–236k karakter) okundu; ekler okunmadı]

- Eğitim referansı **T2T-CHM13v2.0**, GRCh38 değil; örnekler HG002 LCL, MM001 melanom hattı, CCS15 hasta dokusu; test chr2+chr9. Model yalnız referans diziyle eğitiliyor. → Proje sorusundaki "yalnızca GRCh38 ile eğitilmiş" çerçevesi FiberTron için geçerli değil; "referans-dışı" tanımımız FiberTron dahil edilecekse CHM13'e göre de yapılmalı **[Ç]**.
- SV: Results, "FiberTron captures the effects of small, complex and disease-associated variants" bölümü — "Given its large context window, FiberTron allows functional profiling of structural variation (SV)."; örnek-içi 334 bp silme (Extended Data Fig. 10), SV etki tahminleri (Extended Data Fig. 9). SV'ler okumalardan Sniffles (HG002) / Severus (MM001, CCS15) ile çağrılmış.
- Ekleme: yalnızca tek bir 47 bp ekleme örneği ("contains a 47 bp insertion (ALT)") ve genel indel puanlama stratejisi; "referans-dışı ekleme" ayrı bir sınıf olarak değerlendirilmiyor.
- Pangenom/HPRC derlemeleri: yalnız Tartışma'da gelecek vizyonu olarak ("haplotype-resolved assembly with pangenome integration"). Homoloji/paralog sızıntısı, segmental duplikasyon: geçmiyor; tekrar bölgeleri bir analizde dışlanmış.
- Kod: `github.com/IntGenomicsLab/FiberTron` (ağırlıklar "en geç yayımda", şimdilik talep üzerine); veri EGA EGAS50000002226, ENA PRJEB128467.

### 3.2 HPRC2 ana ön baskısı: sayılar nerede, kaç örnek, hangi hücre tipi, eşlikçi makaleler?

[D — PMC13419748 tam metni parça parça okundu]

- **Yer:** Results, alt bölüm **"A paired long-read chromatin epigenome map of the pangenome"**; sayılar **Fig. 6g–h** (haplotip başına referans-dışı FIRE tepe yüzdesi ve sayısı) ve **Fig. 6i** (referans-dışı tepelerin diğer haplotiplere göre konumu) ile veriliyor; Tartışma'da tekrar ediliyor ("51,111 accessible chromatin candidate cis-regulatory elements (cCREs)", "representing 9% of all of the consensus cCREs"). Örnek listesi Supplementary Table 6; platform karşılaştırması Supp. Fig. 39 ve Supp. Table 12. Yöntem: "Fiber-seq pangenome analysis methods".
- **Sayılar:** haplotip başına ortalama ~151.963 FIRE; "consensus set of 568,430 accessible chromatin peaks across the 39 samples"; "51,111 accessible chromatin elements located within genomic loci absent from GRCh38" = %9,0; referans-dışı tepelerin %64'ü (32.782/51.111) segmental duplikasyonlarda ve çoğu tek derlemede.
- **Örnek sayısı / hücre tipi:** **38 örnek, lenfoblastoid hücre hatları (LCL)** — "For 38 of the assemblies we generated long-read chromatin epigenomic data from the paired LCLs". 20 PacBio, 23 ONT Simplex, 5 ikisi birden. Fiber-seq okumaları bağışçıya özgü derlemelere hizalanmış, FIRE örnek başına çalıştırılmış.
- **Tutarsızlıklar (bize ait değil, metinde):** (i) 38 örnek ↔ konsensüs cümlesinde "39 samples"; Yöntemler grafı "80 assemblies: 76 HPRC haplotypes (38 individuals…)"; Ren ve ark. ise "78 haplotypes" (=39 birey) diyor. HG002'nin ayrıca sayılması olası **[Ç]**; Supp. Table 6'dan teyit edilmeli **[X]**. (ii) Ana metin "absent from GRCh38" derken Fig. 6g–h alt yazısı "no homology to common reference genomes (CHM13 and GRCh38)" diyor — 51.111'in tanımı GRCh38 mi, GRCh38+CHM13 mü, netleştirilmeli **[X]**.
- **Eşlikçiler (metindeki adlarıyla):** "Minkina, Mah-Som et al., in preparation" (genetik varyasyon ↔ erişilebilirlik); "Ren et al., in preparation" (segmental duplikasyon kromatini); telomer kromatini (ref. 84; olası karşılığı Dubocanin ve ark., 10.64898/2026.05.01.722200 **[Ç]**); "Jiang et al., companion manuscript" (MEI/TE) → satır 10; "J. Juan., X. Zhuo, et al." (TE metilasyonu) → olası satır 13 **[Ç]**.
- **Minkina/Mah-Som ön baskısı:** E8 sorgusundaki 19 Stergachis ön baskısı arasında YOK → 2026-12-02 itibarıyla Europe PMC'de görünmüyor **[D: yokluk yalnız bu sorgu için]**. **En olası doğrudan rakip adayı budur; içeriğinde model değerlendirmesi olup olmadığı bilinmiyor [X].**
- **Veri erişimi:** HPRC Epigenome Browser `https://epigenome.humanpangenome.org/`; AnVIL; Fiber-seq ham verisi için Ren ve ark.'nın verdiği S3 öneki: `https://s3-us-west-2.amazonaws.com/humanpangenomics/index.html?prefix=submissions/5ECA1D3E-1C37-44B7-BA20-576417F786F0-UCSC_HPRC_ONT_YEAR1_FIBERSEQ/` (bağlantı açılıp denenmedi **[X]**). FIRE tepe dosyalarının/51.111 listesinin indirilebilir konumu ana metinde bulunamadı **[X]**.

### 3.3 Jiang 2026 HPRC2 TE kataloğu — gerçek depo adı?

- Makale bulundu **[D]**: Jiang ve ark., bioRxiv 10.64898/2026.09.24.754167 (2026-09-30).
- Makalenin Veri/Kod erişilebilirliği bölümü depoyu aynen **`https://github.com/twlab/HPRC2_TE`** olarak veriyor **[D]**; bu adres 2026-12-02'de hâlâ **HTTP 404** **[D]**. Yani ad yanlış değil; depo henüz herkese açık değil (ya da özel) **[Ç]**.
- `github.com/orgs/twlab/repositories?q=HPRC` yalnızca `HPRCEB` ve `HPRC2_ASH_paper` gösterdi **[D]**; alternatif açık depo bulunamadı.
- Makalede anılan Zenodo 10.5281/zenodo.16737952 TE kataloğu DEĞİL: "HPRC2 PanGenie genotypes for 1kGP samples (v2)" (J. Ebler, 11,4 GB BCF) **[D]**.
- **Sonuç: kataloğun indirilebilir konumu doğrulanamadı [X].** Seçenekler: bioRxiv ek tabloları (bakılmadı), yazışma yazarlarına e-posta (adresler ön baskıda), iki haftada bir 404 kontrolü.

### 3.4 Imbeault 2017 KZFP ChIP-exo — GEO erişim numarası?

- **GSE78099** — "ChIP-exo of human KRAB-ZNFs transduced in HEK 293T cells and KAP1 in hES H1 cells", *Homo sapiens*, ikincil erişim PRJNA312613, kayıt tarihi 2017-03-06 **[D: `https://www.omicsdi.org/dataset/geo/GSE78099`]**.
- GEO'nun kendi sayfası bot denetimine takıldı, doğrudan okunamadı **[X]**; OmicsDI kaydı yayını adıyla vermiyor ama açıklama (257 insan KRAB-ZFP, 207 omurgalı genomu) Imbeault, Helleboid & Trono, Nature 543:550–554 (2017) özetiyle örtüşüyor **[Ç, yüksek güven]**.

### 3.5 Diğer bilinen işlerin güncel durumu

- **hashFrag:** Europe PMC'de hâlâ yalnız ön baskı; bioRxiv sayfasında "Now published in" notu yok **[D]**. v2'de başlık "…and memorization…" olarak değişmiş ve ChromBPNet + Enformer ezber ölçümü eklenmiş → **bizim birincil testimize kavramsal yakınlık arttı**. "Paralog" terimi ve referans-dışı dizi testi yok (ilk 100k karakter okundu; kalan ~105k okunmadı **[X]**).
- **Macias-Velasco 2026:** yayımlandı, Nat Commun 17:6837, 10.1038/s41467-026-73663-3 **[D]**. Derin model içermiyor (özet düzeyinde).
- **Genome Research 2025 (Enformer, mühendislik dizileri):** Ribeiro-dos-Santos & Maurano, 10.1101/gr.280540.125 **[D]**; özetten: "model performance is best for sequences that more resembled the reference."

---

## 4. K2-rakip değerlendirmesi (ajan özeti — karar insanlarda)

**Soru:** Dizi→erişilebilirlik modellerini, ölçülmüş erişilebilirliği olan gerçek referans-dışı pangenom eklemelerinde değerlendiren yayımlanmış/ön baskı bir çalışma var mı?

**Bulgu: Bu taramada "tam" örtüşen bir çalışma BULUNAMADI.** Güven: **orta** (kanıt yokluğu; aşağıdaki boşluklar nedeniyle "yüksek" denemez).

Doğrulanmış dayanaklar:
1. HPRC2 ana ön baskısı referans-dışı FIRE elemanlarını tanımlıyor ama hiçbir dizi→işlev modeli çalıştırmıyor [D].
2. FiberTron (Fiber-seq üzerinde en yakın model işi) pangenom/referans-dışı ekleme sınıfını değerlendirmiyor; CHM13 ile eğitilmiş [D].
3. Kişisel genom değerlendirmeleri (Tu ve ark.) SV'leri açıkça dışlıyor [D]; MethylSeqNet yalnız SNP'li haplotip kullanıyor [D].
4. hashFrag v2 ezberi ChromBPNet/Enformer'da ölçüyor ama yalnız referans içinde [D].
5. Europe PMC ön baskı sorguları E4 (Fiber-seq × modeller) = yalnız FiberTron, E5 = 0 isabet [D].

En yakın yeni iş: **Zhang ve ark. (Research Square, 2026-11-24)** — referans-dışı eklemeler + AlphaGenome/Borzoi, fakat RNA çıktısı ve ölçülmüş doğrulama yok. Erişilebilirliğe ve ölçülmüş veriye genişletilirse doğrudan rakip olur; tam metni okunmalı.

Projeyi etkileyen iki yan bulgu [Ç]:
- Referans-dışı FIRE tepelerinin %64'ünün segmental duplikasyonda olması, paralog-kimliği katmanlamasını ve uyumsuz paralog testini merkezî kılıyor; ancak aynı olgu Stergachis/Eichler grubunun ("Ren et al.", "Minkina, Mah-Som et al.") doğal ilgi alanı.
- hashFrag v2 sonrası "ezber" tek başına yenilik değil; yenilik iddiası "gerçek referans-dışı kopyalar + ölçülmüş zıt durum" üzerine kurulmalı.

**Doğrulanamayanlar / açık kalanlar**
- Minkina, Mah-Som ve ark. eşlikçi makalesi: henüz yayımlanmamış görünüyor; içeriği bilinmiyor. **En büyük belirsizlik.**
- bioRxiv yerel araması ve Google Scholar (atıf izleme dahil: FiberTron, HPRC2, hashFrag'e atıf yapanlar) çalıştırılamadı.
- Hiçbir ek dosya okunmadı (HPRC2 Supp. Table 6; FiberTron ekleri; Jiang Yöntemleri).
- Zhang ve ark.: yalnız özet; eklemelerin kaynağı (HPRC mi?) belirtilmemiş.
- HPRC2: 38↔39 örnek tutarsızlığı; "absent from GRCh38" tanımının CHM13'ü içerip içermediği; 51.111 listesinin indirilebilir konumu.
- Jiang TE kataloğunun açık deposu (twlab/HPRC2_TE 404).
- GSE78099'un GEO sayfasından doğrudan teyidi.
- hashFrag v2'nin ikinci yarısı; MethylSeqNet, Ren, Dong, GraffiTE metinlerinin ikinci yarıları.
- Konferans özetleri (ASHG/ISMB/RECOMB/MLCB 2026) ve arXiv taranmadı.
- E7'nin 61–232. sonuçları.

**Sonraki tarama için öneri:** E8'i (Stergachis ön baskıları) ve `twlab/HPRC2_TE` 404 kontrolünü her turda ilk iş yapın; Zhang ve ark.'nın tam metnini ve FiberTron/hashFrag atıflarını elle Google Scholar'dan kontrol edin.
