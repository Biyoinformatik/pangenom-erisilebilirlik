# İnceleme bulguları ve yapılanlar (bmad-review, 2 Aralık 2026)

Kapsam: afiş metni, `results/*.json`, ön kayıt, sapma günlüğü ve analiz betikleri. Üç bağımsız mercek çalıştı:
**adversarial** (20 bulgu), **edge-case-hunter** (21 bulgu + 5 küçük not), **prose** (≈30 ifade düzeltmesi).
Aşağıda her bulgu için ne yapıldığı yazıyor. Mercek raporlarının tam metni oturum kaydındadır; buradaki sayılar
`scripts/12_robustness.py` ve `scripts/13_posthoc.py` ile bağımsız olarak yeniden hesaplanıp doğrulanmıştır
(`results/saglamlik.json`, `results/posthoc.json`).

## Sayısal doğrulama (uyuşanlar)

Afişteki şu değerler bağımsız yeniden hesaplamayla birebir tuttu: katman sayıları (795/3000, 69/188, 14/56, 37/236);
ChromBPNet AUROC 0,931 / 0,733 / 0,582 / 0,677 ve 6-mer 0,746 / 0,621 / 0,607 / 0,678; H1b 273 çift, 21 uyuşmayan,
19/21, kesin binom p = 0,00022, Wilson [0,711; 0,973]; 6-mer 20/21; kaçırma oranları 0/16, 23/69, 141/795;
eleman–paralog r = 0,975; işaret testi 11/21; regresyon OR 1,048 [0,956; 1,149], p = 0,318, n = 600;
haplotip uyumu 0,9898, κ = 0,748; motif Fisher testi 48/53'e karşı 24/67. Ağırlıklı AUPRC normalizasyonu, BH düzeltmesi ve
Youden eşiği doğru (eşiğin örneklem içi iyimserliği ihmal edilebilir).

## Yorumu değiştiren bulgular

| # | Bulgu | Doğrulama | Yapılan |
|---|---|---|---|
| A2 | Düşüş "referans dışı olmak"tan değil, dizi bileşiminden: LINE+SINE+LTR eklemelerinde AUROC 0,92 (kontrol 0,93); satellit / basit tekrar / SVA / tekrar dışı dizilerde 0,52 | Doğrulandı: fark −0,01 [−0,06; 0,03] ve −0,42 [−0,51; −0,32] | Afişe "Düşüş nereden geliyor?" tablosu eklendi; 1. çıkarım yeniden yazıldı; "bu tasarım ayıramaz" cümlesi kaldırıldı |
| A1 | Referans dışı açık etiketler daha zayıf (%34'ü < %30, kontrolde %22); güçlü etiketlerle fark küçülüyor | Doğrulandı: ≥ %40 etiketlerle 0,90'a karşı 0,97, fark −0,07 [−0,13; −0,02] | Afişe ayrı çıkarım ve tablo satırı olarak eklendi |
| A3 | H1b'deki 21 açık etiketin 15'i eşikte (≤ %27), 20'si tek gözlem | Doğrulandı (8'i tam %25) | (c) bölümüne "etiket hatası" alternatif açıklaması olarak yazıldı; "en yalın açıklama: dizi dışı etkenler" cümlesi kaldırıldı |
| A4 | "Paralog" tek kopya değil: 12/21 SVA, 15/21'in > 100 kopyası var; 6-mer kontrolü aile düzeyinde öğrenmeyi dışlamaz | Doğrulandı; tek kopyalı paralogla uyuşmayan çift yok (0/21) | (c) metni düzeltildi: "lokus düzeyinde ezberi gereksiz kılıyor, aile düzeyinde öğrenmeyi dışlamıyor" |
| A5 | Ön kayıtlı kontrol (ii) H1b yorumunu destekliyor (19/21'e karşı A 23/69, B 6/14) ama afiş bunu söylemiyordu; B eksikti | Doğrulandı: Fisher p = 3·10⁻⁶ ve 0,006 | (c) metnine "Genel bir başarısızlık değil" paragrafı ve B karşılaştırması eklendi; "ezber olarak yorumlanamaz" → "ezberi kanıtlamıyor; üç açıklama ayrılamıyor" |
| A6 | Ön kayda göre bağlayıcı analiz 10 birey; 4 bireyli koşu ara analiz. "Kesim sonuç görülmeden belirlendi" ifadesi doğru değil: 2 bireyli ara sonuç (10/12, p = 0,039) 15:26'da görülmüştü | Doğru | Afişte rozet "ARA ANALİZ", "Ön kayıt ve analizin durumu" bölümü ve birincil test kutusu düzeltildi; `sapmalar.md`'ye düzeltme kaydı eklendi |
| A7 | Tek başına GC oranı referans dışında iki modelden de iyi (0,82'ye karşı 0,71 ve 0,68) | Doğrulandı | Tablo (b)'ye GC sütunu ve 5. çıkarım eklendi (nedeni bilinmiyor diye) |
| A8 | "A, C'den kötü değil" cümlesi sınanmamış ve koda gömülüydü | Doğrulandı: A − C = +0,06 [−0,07; 0,19] | Cümle kaldırıldı; fark aralığıyla veriliyor |
| A9 | "H1 desteklenmedi" kanıtın yokluğunu yokluğun kanıtı gibi sunuyor; "eşleşme yok" %0 özdeşlik kodlanıyor | Doğrulandı (130/600 birim); eşleşmesizler çıkarılınca OR değişiyor | "Gösteremedik; dışlayamadık da" olarak yeniden yazıldı; duyarlılık `saglamlik.json`'da |
| E3–E5 | H1b çiftleri bağımsız değil (5/21 ekleme noktasının yanında, en az 3 çift aynı paraloğu paylaşıyor); tüm çiftler tek yönde, 0,5 anlamlı bir boş hipotez değil | Doğrulandı | Ön kayıtlı test aynen raporlandı; yanına sağlamlık sayıları ve "T aslında kaçırma oranı" açıklaması eklendi |
| A10 | %99 uyum kapalı–kapalı çiftlerden; açık çağrılan lokusların yalnızca %60'ı iki haplotipte açık | Doğrulandı (81/134) | (a) altyazısı yeniden yazıldı |

## Sunumu düzelten bulgular

| # | Bulgu | Yapılan |
|---|---|---|
| A13 | Negatiflerin 4:1 alt örneklemesi ve kontrol üst sınırı (3.000) afişte yoktu | Yöntem tablosuna 4. adım eklendi; kontrol üst sınırı `sapmalar.md`'ye yazıldı |
| A14 | Birincil küme fiilen ≥ 1.060 bp eklemeler; SD süzgeci ekleme noktasına göre | Yöntem 3. adım ve Sınırlar'a yazıldı |
| A15 | Pozitifler tepe, negatifler aralık ortası merkezli; ön kayıttaki bu sınır afişten düşmüştü | Yöntem 5. adım ve Sınırlar'a geri kondu |
| A17 | "Medyan derinlik ≈ 16" sabit yazılmıştı; gerçek medyan 14, gözlemlerin %36'sı etiketsiz | Değer artık veriden okunuyor |
| A11 | H2'de SVA (2/14) n < 20 kuralıyla test dışı kalmıştı; +0,5 düzeltmesi ön kayıtta yok | Sınıf bazında yakalama oranları (n ≥ 10) ek olarak verildi, "ön kayıtta yok" notuyla |
| A12 | "LCL'ye özgü motif" zayıf bir gösterge; ilişki sınıf ve etiket gücüyle karışık | Motif paragrafı kısaltıldı, kapalılarla karşılaştırma ve "nedensel okunamaz" uyarısı eklendi |
| A19, P1 | `<` işareti ham yazılıyordu; metin çıkarımında değerler kayboluyordu | `&lt;` olarak yazılıyor |
| A20, P | "Duyarlılık" iki anlamda; terim ve biçim tutarsızlıkları; kısaltmalar açılmamış; İngilizce kalıntılar | Sütun "Yakalama" oldu; özdeşlik / kontrol bölgeleri / eleman terimleri tekleştirildi; GA, OR, LCL, AUROC açıldı; gerçek eksi işareti ve köşeli aralık gösterimi; "veri deposu", "genom derlemesi", "tepe" |
| A16 | Afiş `v1.0` etiketinden sonra değişmişti; ön kayıt etiketi yerel | Yeni sürüm `v1.0.1` olarak etiketlenir; afişte "yerel etiket" diye belirtildi |
| — | Yöntem bölümü başlık/açıklama biçimindeydi; sütun alt bilgiyle çakışıyordu | Adım tablosuna çevrildi; afiş üreticisine otomatik taşma/çakışma denetimi eklendi |

## Bu sürümde düzeltilmeyen, kayda geçen kod bulguları

Bunlar ön kayıtlı hattın uygulama ayrıntılarıdır; sonuç görüldükten sonra değiştirmek yerine etkileri ölçüldü ya da sınır olarak yazıldı.
10 bireyli analizden önce karar verilmesi gerekir (karar insanlarda).

| # | Bulgu | Ölçülen etki |
|---|---|---|
| E1, E12 | HSP zinciri eş-doğrusallık istemiyor; ardışık tekrarlar tek paralog gibi toplanabiliyor; 20 bp'ye kadar çakışma çift sayılıyor | Birincil kümede 20 birimin katmanı etkileniyor (B'de 8/70); alternatif atama `saglamlik.json` → `esdogrusal_zincir` |
| E2 | `-max_hsps 10`: hit sayısı kromozom başına 10'da kesik | Ön kayıtta yazılı; regresyon ortak değişkeni sansürlü (özdeşlikle r = 0,82) |
| E9 | Lokus kümeleme yalnızca kurucu gözlemle karşılaştırıyor; aynı lokus bölünebiliyor | Birincil kümede 20 birim başka bir birimin 100 bp yakınında |
| E10 | Derinliği ölçülemeyen (çevresinde hiç FIRE olmayan) en kapalı bölgeler "bilinmiyor" oluyor | 1.410 gözlem; negatifler FIRE sinyaline yakın bölgelerle sınırlı |
| E11 | Kapalı etiket yalnızca ekleme aralığında denetleniyor; pencerenin %35'i (medyan) denetlenmemiş yan dizi | Sınırlar'a yazıldı; iz dosyaları silindiği için bu sürümde ölçülemedi |
| E15 | chrY'deki paralog (GM12878 dişi) "kapalı" sayılıyor | 2 çift; uyuşmayanlar arasında değil |
| E16 | Paralog penceresi 1 bp kayık | İhmal edilebilir |
| E17 | Alt/rastgele contig'lere hizalanan dizi "referans dışı" sayılabiliyor | HG002'de 11/5.878 (analizde yok) |
| E19 | Kontrol birimleri lokus olarak kümelenmiyor | 56/3.795 birim birbirine yakın |
| E20 | RepeatMasker ıraksaması eksik birimler regresyonda medyanla dolduruluyor, üçte birlik testinde düşüyor | 104/600 birim |
| E6–E8, E13, E14, E18, E21 | Yalnızca kod okumasıyla; mevcut sayıları değiştirmiyor | — |

## Karar bekleyenler

1. **K2-rakip** ve danışman: değişmedi; karar insanlarda.
2. 10 bireyli bağlayıcı analizden önce: yukarıdaki kod bulgularından hangilerinin düzeltileceği, açık etiket için "en az iki gözlem" ya da
   daha yüksek eşik şartı, kontrol bölgelerinin tekrar sınıfına göre eşleştirilmesi. Bunlar ön kayıt değişikliğidir; yapılırsa
   `prereg-v2` olarak, 10 bireyin skorları üretilmeden önce etiketlenmelidir.
3. Ön kayıt etiketinin bağımsız doğrulanabilir bir yere (uzak depo ya da OSF) konması.
