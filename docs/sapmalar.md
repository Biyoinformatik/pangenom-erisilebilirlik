# Sapma ve karar gunlugu (prereg-v1 sonrasi)

| Tarih | Kayit |
|---|---|
| 2026-12-02 12:47 | Teknik prova: hat, tek bireyle (HG01123) uctan uca calistirildi (pencere, megablast, skor, analiz, sekil). Amac kod dogrulamasi; sonuclar yorumlanmadi, hicbir kural/esik degistirilmedi. |
| 2026-12-02 12:55 | Kod hatasi duzeltildi: 09_analysis birincil ve genisletilmis kumeyi birlikte analiz ediyordu; on kayda uygun olarak birincil analiz yalnizca nonref_frac > 0,5 kumesine indirildi, genisletilmis kume ayri duyarlilik analizi oldu. |
| 2026-12-02 12:55 | Kod hatasi duzeltildi: zincirlenmis HSP ozdesligi 1,0 ile sinirlandi (20 bp'ye kadar sorgu cakismasi cift sayiliyordu). |
| 2026-12-02 12:53 | Ag hizi 0,6-2 MB/s: blok indirmeleri gecici bekletildi; ara analiz icin 3 bireyin izlerine oncelik verildi. Birey listesi degismedi. |
| 2026-12-02 13:05 | Kullanici karari: afis daha cok veriyle uretilecek. Ara analiz (4 birey) YAPILMAYACAK; analiz 10 bireyin tamami indiginde bir kez calistirilir (scripts/run_main.sh). Blok indirmeleri yeniden paralel acildi. |
| 2026-12-02 14:57 | Kullanici karari: veri inerken eldeki bireylerle artimli calisilacak. Her yeni bireyde hat yeniden kosulur (results/ara-Nbirey/); bunlar betimleyici ara sonuclardir. H1b nin baglayici sonucu, afise gecilen son veri kumesinde bir kez raporlanir; ara sonuclara bakilarak kural, esik ya da birey listesi degistirilmez. |
| 2026-12-02 15:05 | Kesifsel ek (on kayitta yok): JASPAR motif taramasi (scripts/11_motifs.py). Afiste "kesifsel" olarak ayri gosterilir; birincil ve ikincil on kayitli sonuclari degistirmez. |
| 2026-12-02 15:06 | Rakip/literatur taramasi yapildi (docs/kapilma-log.md, ajan ozeti): tam ortusen calisma bulunmadi; en yakinlar FiberTron (pangenom/ekleme degerlendirmesi yok), hashFrag v2 (referans ici ezber), Zhang ve ark. 2026 (400 ekleme, RNA ciktisi, olcumle dogrulama yok). K2-rakip karari insanlarda. |
| 2026-12-02 15:40 | Kullanici karari: verinin tamami (10 birey) inene kadar baska analiz yapilmayacak. Tek ara kosu 2 bireyle yapildi (results/ara-2birey/, betimleyici); 3-9 bireyli ara kosular iptal. Analiz, 10 birey tamamlaninca surucu tarafindan bir kez calistirilir. |
| 2026-12-02 16:14 | Kullanici karari: 18:42 itibariyla (2,5 saat sonra) etiketi tamamlanmis bireylerle analiz bir kez kosulur ve afis bu veriyle tamamlanir (v1.0). Kesim noktasi sonuc gorulmeden, saatle belirlendi. H1b nin afisteki sonucu bu veri kumesindendir. Indirme surer; 10 birey tamamlaninca ayni hat yeniden kosulur (v1.1, kapsamli surum) ve fark raporlanir. |
| 2026-12-02 16:20 | Plan guncellendi (kullanici): her sey 19:30 da bitecek. Kesim kurali: HG01361 etiketi hazir oldugunda ya da en gec 18:40 ta (hangisi once). Oncesinde yalnizca onbellek isitma (pencere + megablast; skor/analiz yok). 16:14 teki 18:42 kurali bununla degisti; kesim yine sonuc gorulmeden belirlendi. |
| 2026-12-02 18:05 | Kullanici karari: 18:40 saat siniri kaldirildi; 4. birey (HG01361) beklenecek ve etiketi hazir olur olmaz afis kosusu baslayacak. Karar, hicbir skor/analiz sonucu gorulmeden (3 bireyle yalnizca onbellek isitildi) verildi. |
