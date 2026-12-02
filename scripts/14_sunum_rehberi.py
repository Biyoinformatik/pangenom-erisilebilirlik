"""Sunum rehberi (A4 PDF): afisi anlamak ve anlatmak icin. Sayilar results/*.json dosyalarindan okunur.
Cikti: poster/sunum-rehberi.html, poster/sunum-rehberi.pdf
"""
import importlib, json, os, subprocess, sys

sys.path.insert(0, os.path.dirname(__file__))
po = importlib.import_module("10_poster")
tr, iv, n, pf, pct, img = po.tr, po.iv, po.n, po.pf, po.pct, po.img


def main():
    L = lambda k: json.load(open(f"results/{k}.json", encoding="utf-8"))
    M, C, R, X, G, K = L("metrics"), L("filter_cascade"), L("label_reliability"), L("posthoc"), L("saglamlik"), L("kesif_motif")
    P, H = M["performance"], M["H1b"]
    hc, hk = H["chrombpnet"], H["kmer"]
    reg = M["regression_identity"]["chrombpnet_temel"]
    cls, lab, hq, gcb, eu = X["tekrar_sinifi"], X["etiket_gucu"], X["H1b_etiket_niteligi"], X["gc_baseline"], X["etiket_uyumu"]
    core, oth = cls["LINE+SINE+LTR"], cls["diger (satellit, basit tekrar, SVA, TE disi...)"]
    sf, snr, sr = lab["fark_guclu_pozitif"], lab["referans_disi"]["auroc_guclu_pozitif"], lab["referans_ici"]["auroc_guclu_pozitif"]
    nb = len(C["bireyler"])
    A = lambda s: tr(P[s]["chrombpnet"]["auroc"])
    g1, g2 = G["H1b_ekleme_noktasi_yani_haric"], G["H1b_paralog_basina_tek_cift"]
    rx = G["regresyon"]["eslesmesizler_haric"]
    pos_agree = pct(eu["acik_acik"], eu["acik_acik"] + eu["uyusmayan"])

    html = f"""<!doctype html><html lang="tr"><head><meta charset="utf-8"><title>Sunum rehberi</title>
<style>
@page {{ size: A4; margin: 17mm 16mm 16mm; }}
body {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 10.4pt; line-height: 1.45; color: #191919; }}
h1 {{ font-size: 21pt; margin: 0 0 4pt; color: #0e3d7e; }}
h2 {{ font-size: 14pt; color: #0e3d7e; border-bottom: 1.2pt solid #257de0; padding-bottom: 2pt; margin: 18pt 0 7pt; break-after: avoid; }}
h3 {{ font-size: 11.5pt; margin: 12pt 0 4pt; color: #0e3d7e; break-after: avoid; }}
p {{ margin: 0 0 6pt; }} ul, ol {{ margin: 0 0 7pt; padding-left: 16pt; }} li {{ margin-bottom: 2.5pt; }}
.sub {{ color: #555; font-size: 10pt; margin-bottom: 10pt; }}
.say {{ background: #eef5fe; border-left: 3pt solid #257de0; padding: 6pt 9pt; margin: 5pt 0 8pt; border-radius: 2pt; break-inside: avoid; }}
.say:before {{ content: "Söyleyin: "; font-weight: 700; color: #0e3d7e; }}
.warn {{ background: #fff6e0; border-left: 3pt solid #f2a600; padding: 6pt 9pt; margin: 5pt 0 8pt; border-radius: 2pt; break-inside: avoid; }}
.warn:before {{ content: "Dikkat: "; font-weight: 700; }}
table {{ border-collapse: collapse; width: 100%; font-size: 9.6pt; margin: 4pt 0 9pt; }}
th, td {{ border-bottom: 0.5pt solid #d8d8d8; padding: 3.5pt 5pt; text-align: left; vertical-align: top; }}
th {{ background: #f3f3f3; }}
tr {{ break-inside: avoid; }}
.fig img {{ width: 100%; }} .fig {{ margin: 4pt 0 6pt; break-inside: avoid; }}
.q {{ font-weight: 700; margin-top: 8pt; }} .qa {{ break-inside: avoid; }}
.toc li {{ margin-bottom: 1pt; }}
.pb {{ break-before: page; }}
.small {{ font-size: 9pt; color: #555; }}
</style></head><body>

<h1>Sunum rehberi</h1>
<div class="sub">“Referans genomla eğitilen kromatin modelleri pangenomu görebiliyor mu?” afişi için ·
Ada Günay Yıldız ve Serdar Ulaş Budak · {nb} bireyli ara analiz (afiş sürümü v1.0.1)</div>

<p>Bu rehber iki iş görür: afişteki her şeyi <b>sizin</b> rahatça anlamanızı sağlar ve afişin başında <b>ne söyleyeceğinizi</b> hazır verir.
Mavi kutular doğrudan söyleyebileceğiniz cümlelerdir; sarı kutular fazla ileri gitmemeniz gereken yerleri gösterir.
Buradaki bütün sayılar afiştekilerle aynı dosyalardan okunmuştur.</p>

<ol class="toc">
<li>Otuz saniyede proje</li><li>Bilmeniz gereken kavramlar</li><li>Afişi bölüm bölüm anlatmak</li>
<li>Hazır konuşma: 2 dakika ve 5 dakika</li><li>Sayılar: tek sayfalık kopya kâğıdı</li>
<li>Gelebilecek sorular ve yanıtları</li><li>Söylemeyin / böyle söyleyin</li><li>İş bölümü ve son kontrol</li>
</ol>

<h2>1. Otuz saniyede proje</h2>
<div class="say">Diziye bakarak DNA'nın hücrede açık mı kapalı mı olduğunu tahmin eden yapay zekâ modelleri yalnızca referans genomla eğitiliyor.
Biz bu modellerden birini, referans genomda hiç bulunmayan gerçek insan dizilerinde sınadık ve tahminlerini aynı kişilerde yapılmış
ölçümlerle karşılaştırdık. Model bu dizilerde genel olarak daha zayıf; ama zayıflık her dizi türünde değil, belirli tekrar sınıflarında toplanıyor.
Bu, {nb} kişilik bir ara analiz; kesin sonuç için 10 kişiye genişletiyoruz.</div>

<p><b>Tek cümlelik hâli:</b> “Referansla eğitilmiş bir model, referansta olmayan dizilerde ne kadar işe yarıyor ve yaramadığı yerde neden yaramıyor?”</p>

<h2>2. Bilmeniz gereken kavramlar</h2>
<table>
<tr><th style="width:24%">Kavram</th><th>Sade anlatım</th><th style="width:30%">Afişte nerede</th></tr>
<tr><td>Referans genom (GRCh38)</td><td>Herkesin karşılaştırma için kullandığı tek bir “örnek” insan genomu. Kimsenin genomu tam olarak bu değildir.</td><td>Soru</td></tr>
<tr><td>Pangenom (HPRC)</td><td>Çok sayıda insanın genomunun bir arada tutulduğu koleksiyon. Referansta olmayan diziler burada görünür.</td><td>Soru, Veri</td></tr>
<tr><td>Referans dışı ekleme</td><td>Bir kişinin genomunda olup referansta hiç bulunmayan DNA parçası. Biz 250 bp – 50 kb arasındakilere baktık.</td><td>Yöntem 1</td></tr>
<tr><td>Haplotip</td><td>Anneden ve babadan gelen iki kromozom kopyasından her biri. Her kişide iki haplotip ayrı ayrı okunmuş durumda.</td><td>Veri, (a)</td></tr>
<tr><td>Kromatin erişilebilirliği (açık / kapalı)</td><td>DNA hücrede paketlidir. Paketin gevşek olduğu “açık” bölgelere proteinler bağlanabilir; genleri açıp kapatan düzenleyici bölgeler buralardadır.</td><td>Her yerde</td></tr>
<tr><td>Fiber-seq</td><td>Tek tek DNA moleküllerinde (fiber) açık yerleri işaretleyip uzun okumayla okuyan deney. Uzun okuma sayesinde referansta olmayan dizilerde de ölçüm yapılabilir; bu çalışmayı mümkün kılan şey bu.</td><td>Veri</td></tr>
<tr><td>ChromBPNet</td><td>2.114 bazlık bir DNA dizisini alıp o bölgenin ne kadar açık olacağını tahmin eden derin öğrenme modeli. Biz eğitmedik; GM12878 hücre hattının ATAC-seq verisiyle eğitilmiş hazır modeli kullandık.</td><td>Veri, Yöntem 7</td></tr>
<tr><td>6-mer modeli</td><td>Yalnızca 6 harflik kelimelerin sıklığına bakan çok basit bir model. Karmaşık modelin gerçekten bir şey katıp katmadığını görmek için kullandık.</td><td>(b), (c)</td></tr>
<tr><td>Paralog ve özdeşlik</td><td>Paralog: genomun başka bir yerindeki benzer kopya. Özdeşlik: iki dizinin yüzde kaçının aynı olduğu. Her elemanı referansa hizalayıp en benzer kopyasını bulduk.</td><td>Yöntem 6</td></tr>
<tr><td>Katmanlar (A, B, C)</td><td>A: referansta benzeri yok ya da %80'den az benziyor. B: %80–95. C: %95'ten fazla, yani neredeyse aynısı referansta var.</td><td>(b)</td></tr>
<tr><td>Kontrol bölgeleri</td><td>Aynı kişilerin referansta <i>bulunan</i> bölgeleri. Modelin “normal” koşullardaki başarısını verir; referans dışı sonuçları bununla kıyaslıyoruz.</td><td>Yöntem 8</td></tr>
<tr><td>AUROC</td><td>Rastgele bir açık ve bir kapalı eleman alındığında modelin açık olana daha yüksek puan verme olasılığı. 0,5 yazı-tura, 1 kusursuz.</td><td>(b)</td></tr>
<tr><td>Güven aralığı (GA)</td><td>Tahminin belirsizliği. “0,73 [0,65; 0,80]”: en iyi tahmin 0,73, gerçek değer büyük olasılıkla 0,65 ile 0,80 arasında. Az veri → geniş aralık.</td><td>Tablolar</td></tr>
<tr><td>Ön kayıt</td><td>Analiz kurallarını sonuçları görmeden önce yazıp tarih atmak. Amaç, sonuca göre kural değiştirme şüphesini ortadan kaldırmak.</td><td>Ön kayıt bölümü</td></tr>
<tr><td>Tekrar sınıfları</td><td>Genomun yarısı kendini kopyalamış “tekrar” dizilerinden oluşur: LINE, SINE, LTR (sık ve iyi bilinen aileler), SVA (genç ve karmaşık), satellit ve basit tekrarlar (art arda dizilmiş kısa birimler).</td><td>Düşüş nereden geliyor?</td></tr>
</table>

<h2 class="pb">3. Afişi bölüm bölüm anlatmak</h2>
<p>Afiş soldan sağa okunuyor: <b>soru ve yöntem → etiketler ve ana sonuç → ezber testi → çıkarımlar</b>. Ziyaretçiyi bu sırayla gezdirin.</p>

<h3>Sol sütun: Soru, Veri, Yöntem, Ön kayıt</h3>
<p><b>Ne gösteriyor:</b> neyi neden sorduğumuzu, hangi veriyi kullandığımızı ve dokuz adımda ne yaptığımızı.</p>
<div class="say">Elimizde {nb} kişinin tam genomu ve aynı kişilerde yapılmış Fiber-seq ölçümü var. Önce her kişinin genomunda referansta olmayan
parçaları bulduk: {n(C["nonref_lokus"])} ayrı konum. Sonra her birinin açık mı kapalı mı olduğuna ölçümden karar verdik, güvenilir olmayanları eledik
ve {n(C["birincil_lokus"])} konumla devam ettik; bunların {n(C["birincil_etiket"]["pos"])}'si açık. Modele bu dizileri verdik ve tahminini ölçümle karşılaştırdık.</div>
<p><b>Yöntem tablosunu anlatırken</b> her satırı okumayın; şu üç noktayı vurgulayın:</p>
<ul>
<li><b>Dizi kişinin kendi genomundan alınıyor</b> (adım 5). Referansa hiç dokunmadan modelin gördüğü şey tamamen o kişiye ait.</li>
<li><b>Kontrol aynı kişilerden</b> (adım 8). Böylece “model başka kişilerde zaten kötü” itirazını ayırabiliyoruz.</li>
<li><b>Kuralları önceden yazdık</b> (Ön kayıt). Ama bu sunulan, planlanan 10 kişilik analizin {nb} kişilik ara hâli.</li>
</ul>
<div class="warn">“Ön kayıtlı çalışma” deyip geçmeyin. Doğrusu: kurallar önceden yazıldı, ancak ön kayda göre bağlayıcı analiz 10 kişiyle yapılacak;
bu bir ara analiz ve kesim noktası 2 kişilik bir ilk bakıştan sonra belirlendi. Afişte de böyle yazıyor.</div>

<h3>(a) Etiketler güvenilir mi?</h3>
<div class="fig">{img("results/fig_a.png")}</div>
<p><b>Ne gösteriyor:</b> aynı konum bir kişinin iki haplotipinde de varsa iki ölçüm aynı etiketi veriyor mu? Sağdaki tablo, her katmanda kaç açık ve kapalı eleman olduğunu gösteriyor.</p>
<div class="say">Modeli sınamadan önce ölçümün kendisine güvenebilir miyiz diye baktık. Kapalı etiketler çok tutarlı. Açık etiketler ise orta düzeyde:
en az bir haplotipte açık görünen konumların yalnızca yüzde {pos_agree}'ı ikisinde de açık. Yani “açık” dediklerimizin bir kısmı gürültü olabilir; bunu sonuçları yorumlarken hesaba kattık.</div>
<div class="warn">Yüzde {tr(R["bireyici_hap1_hap2"]["uyum"] * 100, 0)} uyum rakamını tek başına söylemeyin; yanıltıcı. Elemanların çoğu kapalı olduğu için bu oran kendiliğinden yüksek çıkıyor.</div>

<h3>(b) Özdeşlik azaldıkça başarı düşüyor mu? (H1)</h3>
<div class="fig">{img("results/fig_b.png")}</div>
<p><b>Ne gösteriyor:</b> yatay eksende dört grup (kontrol, A, B, C), dikey eksende başarı. Mavi nokta ChromBPNet, turuncu 6-mer modeli; çubuklar güven aralığı.</p>
<div class="say">Model, referansta bulunan bölgelerde çok iyi: AUROC {A("R")}. Referans dışı dizilerde belirgin biçimde düşüyor: {A("A")}, {A("B")} ve {A("C")}.
Beklentimiz, referansa benzerlik azaldıkça başarının da azalmasıydı. Bunu göremedik: hiç benzeri olmayan A grubu ile neredeyse aynısı referansta olan
C grubu arasında güvenilir bir fark yok. Ama elimizdeki veriyle bunu dışlayamıyoruz da; aralıklar geniş.</div>
<div class="warn">“H1 yanlış çıktı” demeyin. Doğrusu: “H1'i destekleyen kanıt bulamadık; örneklem bunu kesin söylemeye yetmiyor.”
B grubunda yalnızca {P["B"]["n_pos"]} açık eleman var; o noktaya ağırlık vermeyin.</div>

<h3>Düşüş nereden geliyor? (inceleme sonrası ek analiz)</h3>
<p><b>Ne gösteriyor:</b> referans dışındaki düşüşün gerçekten “referansta olmamaktan” mı kaynaklandığını ayırmak için iki kontrol.</p>
<table>
<tr><th>Alt küme</th><th>Referans dışı</th><th>Kontrol</th><th>Fark</th></tr>
<tr><td>LINE, SINE, LTR kökenli eklemeler</td><td>{tr(core["referans_disi"]["auroc"])}</td><td>{tr(core["referans_ici"]["auroc"])}</td><td>{tr(core["fark"]["fark"])} {iv(core["fark"]["ci"])}</td></tr>
<tr><td>Satellit, basit tekrar, SVA, tekrar dışı</td><td>{tr(oth["referans_disi"]["auroc"])}</td><td>{tr(oth["referans_ici"]["auroc"])}</td><td>{tr(oth["fark"]["fark"])} {iv(oth["fark"]["ci"])}</td></tr>
<tr><td>Yalnızca güçlü açık etiketler (≥ %40)</td><td>{tr(snr["auroc"])}</td><td>{tr(sr["auroc"])}</td><td>{tr(sf["fark"])} {iv(sf["ci"])}</td></tr>
</table>
<div class="say">Asıl ilginç bulgu burada. Düşüş her dizide yok. Sık görülen tekrar ailelerinden gelen eklemelerde, yani LINE, SINE ve LTR'de, model
referanstaki kadar iyi: {tr(core["referans_disi"]["auroc"])}. Sorun satellit, basit tekrar ve SVA gibi dizilerde; orada model neredeyse yazı-tura atıyor:
{tr(oth["referans_disi"]["auroc"])}. Demek ki mesele “referansta olmamak” değil, dizinin türü. Ayrıca yalnızca güçlü etiketlere bakınca fark küçülüyor;
yani düşüşün bir kısmı da ölçüm gürültüsünden geliyor.</div>
<div class="warn">Bu analizler ön kayıtta yoktu; sonuçları gördükten sonra, bir iç inceleme üzerine eklendi. Sorulursa açıkça söyleyin. Afişte de etiketli.</div>

<h3 class="pb">(c) Ezber testi (H1b)</h3>
<div class="fig">{img("results/fig_c.png")}</div>
<p><b>Fikir:</b> Bazı referans dışı elemanların neredeyse aynısı referansta da var (C grubu). Bunların bir kısmında durum uyuşmuyor: bizdeki kopya açık,
referanstaki kopya kapalı. Model bu durumda hangisini söylüyor? Gözleneni mi, eğitimde gördüğü kopyanın durumunu mu?</p>
<p><b>Ne gösteriyor:</b> soldaki çubuklar, uyuşmayan çiftlerde modelin referanstaki kopyanın etiketini verme oranı (T). Sağdaki grafik, her çift için
modelin iki kopyaya verdiği puanı karşılaştırıyor; noktalar köşegen üzerindeyse model ikisine aynı puanı veriyor demektir.</p>
<div class="say">{H["n_pairs"]} çiftin {H["n_discordant"]}'inde durum uyuşmuyor. Model bunların {hc["k"]}'unda referanstaki kopyanın etiketini veriyor; bu istatistiksel olarak anlamlı.
İlk bakışta “model ezberlemiş” gibi görünüyor. Ama biz bunu ezber kanıtı saymıyoruz, çünkü aynı tabloyu üretebilecek üç açıklama var ve bu veriyle
ayıramıyoruz. Birincisi, diziler zaten neredeyse aynı; model ikisine aynı puanı veriyor, sağdaki grafikte noktalar köşegenin üzerinde.
İkincisi, bu {hq["n"]} “açık” etiketin {hq["pct_le_27"]}'i eşiğin hemen üstünde, yani etiketin kendisi yanlış olabilir. Üçüncüsü gerçekten ezber.</div>
<p><b>İki ek bilgi, sorulursa:</b></p>
<ul>
<li>Bu genel bir başarısızlık değil: model bu çiftlerde açık elemanların {hc["k"]}/{hc["n"]}'ini kaçırırken A grubunda {hq["kacirma_vs_A"]["diger"]}'unu kaçırıyor.</li>
<li>Çok basit 6-mer modeli de aynı şeyi yapıyor ({hk["k"]}/{hk["n"]}). Tek tek konumları ezberleyemeyecek kadar basit olduğu için bu, “konum ezberi” açıklamasını
zayıflatıyor; ama “bu dizi ailesi genelde kapalıdır” gibi bir aile düzeyinde öğrenmeyi dışlamıyor. {hq["n"]} çiftin {hq["te"].get("SVA/Retroposon", 0)}'si SVA ailesinden.</li>
</ul>
<div class="warn">En riskli yer burası. “Model ezberliyor” da demeyin, “ezberlemiyor” da. Doğrusu: “Test anlamlı çıktı, ama ezberi diğer iki açıklamadan ayıramıyoruz.
Ayırmak için daha güçlü etiketler ve 10 kişilik analiz gerekiyor.”</div>

<h3>(d) Örnek lokus</h3>
<div class="fig">{img("results/fig_d.png")}</div>
<div class="say">Bu, verinin neye benzediğini gösteren tek bir örnek. Açık mavi alan bu kişinin genomunda olup referansta olmayan 32 bin bazlık bir parça.
Dikey çizgiler, DNA moleküllerinin yüzde kaçının o noktada açık olduğunu gösteriyor; ortadaki yüksek tepe açık bir bölge. Siyah çizgi modele verdiğimiz pencere.
Alttaki yeşil kutular bu dizinin hangi tekrar ailelerinden oluştuğunu gösteriyor.</div>

<h3>Diğer bulgular, Sınırlar, Sıradaki adımlar</h3>
<ul>
<li><b>Tekrar sınıfı:</b> model en çok SVA elemanlarında zorlanıyor (açık olanların {X["yakalama_sinif_n10"]["tablo"].get("SVA/Retroposon", "–")}'ünü yakalıyor).</li>
<li><b>GC oranı:</b> şaşırtıcı biçimde, referans dışında yalnızca G ve C harflerinin oranına bakmak ({tr(gcb["referans_disi"]["gc"]["auroc"])}) iki modelden de iyi ayırıyor
({tr(gcb["referans_disi"]["chrombpnet"])} ve {tr(gcb["referans_disi"]["kmer"])}). Nedenini bilmiyoruz; biyolojik de olabilir, ölçümden de kaynaklanabilir.</li>
<li><b>Sınırları kendiniz söyleyin.</b> Dinleyici sormadan söylemek güven verir: {nb} kişi, açık etiketlerin bir kısmı zayıf, danışman onayı yok.</li>
</ul>

<h2 class="pb">4. Hazır konuşma</h2>
<h3>2 dakikalık sürüm (ayaküstü ziyaretçi)</h3>
<div class="say">Genomun hangi bölgelerinin hücrede açık, yani etkin olduğunu diziden tahmin eden derin öğrenme modelleri var. Hepsi tek bir referans genomla eğitiliyor.
Oysa her insanın genomunda referansta bulunmayan parçalar var. Biz şunu sorduk: bu modeller o parçalarda da çalışıyor mu?</div>
<div class="say">Bunu sınamak için İnsan Pangenomu projesinin açık verisini kullandık: {nb} kişinin tam genomu ve aynı kişilerde tek molekül düzeyinde erişilebilirlik ölçümü.
Referansta olmayan yaklaşık {n(round(C["birincil_lokus"], -2))} parçayı modele verdik, tahminini ölçümle karşılaştırdık.</div>
<div class="say">Üç şey bulduk. Bir: model bu dizilerde genel olarak daha zayıf; başarı {A("R")}'ten {A("A")} dolayına düşüyor. İki: bu düşüş her dizide yok.
Yaygın tekrar ailelerinde model referanstaki kadar iyi; sorun satellit ve SVA gibi dizilerde toplanıyor. Üç: modelin referanstaki benzer kopyayı “hatırlayıp”
hatırlamadığını sınadık; test anlamlı çıktı ama bunu ezberden kesin olarak ayıramıyoruz.</div>
<div class="say">Bu bir ara analiz. 10 kişiye, sonra tüm veri setine genişletiyoruz.</div>

<h3>5 dakikalık sürüm (jüri ya da ilgili dinleyici)</h3>
<ol>
<li><b>Sorun (40 sn).</b> Otuz saniyelik özeti söyleyin; “neden önemli” ekleyin: bu modeller hastalıkla ilişkili varyantların etkisini tahmin etmek için kullanılıyor.
Referansta olmayan dizilerde güvenilmezlerse, kişisel genomlarda kör noktaları var demektir.</li>
<li><b>Veri ve yöntem (60 sn).</b> Sol sütun. Üç vurgu: dizi kişinin kendi genomundan, kontrol aynı kişilerden, kurallar önceden yazıldı ama bu bir ara analiz.</li>
<li><b>Etiketler (30 sn).</b> (a) paneli. Kapalı etiketler sağlam, açık etiketler orta; bunu bilerek ilerledik.</li>
<li><b>Ana sonuç (75 sn).</b> (b) paneli ve altındaki tablo. Önce genel düşüş, sonra “ama her dizide değil” ve güçlü etiket kontrolü. Konuşmanın ağırlık merkezi burası.</li>
<li><b>Ezber testi (60 sn).</b> (c) paneli. Sonucu söyleyin, hemen ardından üç açıklamayı sayın. Sağdaki grafikte noktaların köşegende dizildiğini gösterin.</li>
<li><b>Kapanış (35 sn).</b> “Ne öğrendik?” kutusunu özetleyin, sınırları kendiniz söyleyin, sıradaki adımı belirtin.</li>
</ol>

<h2>5. Sayılar: kopya kâğıdı</h2>
<table>
<tr><th style="width:44%">Ne</th><th>Değer</th></tr>
<tr><td>Birey sayısı</td><td>{nb} ({", ".join(C["bireyler"])}); hedef 10</td></tr>
<tr><td>Referans dışı konum (lokus)</td><td>{n(C["nonref_lokus"])}; etiketli {n(C["lokus_etiketli"])}; süzme sonrası {n(C["birincil_lokus"])}</td></tr>
<tr><td>Analizdeki eleman</td><td>{P["A"]["n_pos"] + P["B"]["n_pos"] + P["C"]["n_pos"]} açık, {P["A"]["n_neg"] + P["B"]["n_neg"] + P["C"]["n_neg"]} kapalı (kapalılar 4 : 1 alt örneklendi)</td></tr>
<tr><td>Kontrol bölgeleri</td><td>{n(P["R"]["n_pos"])} açık, {n(P["R"]["n_neg"])} kapalı</td></tr>
<tr><td>AUROC — kontrol</td><td>{A("R")} {iv(P["R"]["chrombpnet"]["auroc_ci"])}</td></tr>
<tr><td>AUROC — A / B / C</td><td>{A("A")} {iv(P["A"]["chrombpnet"]["auroc_ci"])} / {A("B")} {iv(P["B"]["chrombpnet"]["auroc_ci"])} / {A("C")} {iv(P["C"]["chrombpnet"]["auroc_ci"])}</td></tr>
<tr><td>LINE+SINE+LTR — referans dışı / kontrol</td><td>{tr(core["referans_disi"]["auroc"])} / {tr(core["referans_ici"]["auroc"])}; fark {tr(core["fark"]["fark"])} {iv(core["fark"]["ci"])}</td></tr>
<tr><td>Diğer diziler — referans dışı / kontrol</td><td>{tr(oth["referans_disi"]["auroc"])} / {tr(oth["referans_ici"]["auroc"])}; fark {tr(oth["fark"]["fark"])} {iv(oth["fark"]["ci"])}</td></tr>
<tr><td>Güçlü etiketlerle fark</td><td>{tr(sf["fark"])} {iv(sf["ci"])} ({snr["n_pos"]} açık eleman)</td></tr>
<tr><td>Özdeşlik etkisi (H1)</td><td>OR {tr(reg["or_per_10pct"])} {iv(reg["ci"])}, p {pf(reg["p"])}; eşleşmesizler hariç {tr(rx["or_per_10"])} {iv(rx["ci"])}</td></tr>
<tr><td>Ezber testi (H1b)</td><td>{hc["k"]}/{hc["n"]}; T = {tr(hc["T"])} {iv(hc["wilson"])}; p {pf(hc["p"])}</td></tr>
<tr><td>H1b sağlamlık</td><td>yakın paraloglar hariç {g1["k"]}/{g1["n"]}; paralog başına tek çift {g2["k"]}/{g2["n"]}</td></tr>
<tr><td>6-mer modeli, aynı test</td><td>{hk["k"]}/{hk["n"]}</td></tr>
<tr><td>Eleman–paralog skor ilişkisi</td><td>r = {tr(hc["eleman_paralog_skor_r"])}</td></tr>
<tr><td>Zayıf etiket (H1b çiftleri)</td><td>{hq["pct_le_27"]}/{hq["n"]} eşiğe yakın; {hq["tek_gozlemde_acik"]}/{hq["n"]} tek gözlem</td></tr>
<tr><td>Etiket uyumu</td><td>genel %{tr(R["bireyici_hap1_hap2"]["uyum"] * 100, 1)} (κ = {tr(R["bireyici_hap1_hap2"]["kappa"])}); açıklarda %{pos_agree}</td></tr>
<tr><td>GC oranı tek başına (referans dışı)</td><td>{tr(gcb["referans_disi"]["gc"]["auroc"])}; ChromBPNet {tr(gcb["referans_disi"]["chrombpnet"])}</td></tr>
</table>

<h2 class="pb">6. Gelebilecek sorular ve yanıtları</h2>

<div class="qa"><p class="q">Neden yalnızca {nb} kişi?</p>
<p>Kişi başına yaklaşık 8 GB veri indirmek gerekiyor ve süremiz kısıtlıydı. Plan 10 kişi; indirme sürüyor. Bu yüzden afişi “ara analiz” olarak etiketledik.
Veri setinde toplam 38 kişi var.</p></div>

<div class="qa"><p class="q">Model başka kişilerde, başka bir deneyle ölçülmüş veride zaten kötü olmaz mı?</p>
<p>Bu yüzden kontrol bölgelerini aynı kişilerden, aynı ölçümle aldık. Model orada {A("R")} yapıyor; yani kişi ve deney farkı tek başına düşüşü açıklamıyor.</p></div>

<div class="qa"><p class="q">Düşüş referansta olmamaktan mı, tekrar dizisi olmaktan mı?</p>
<p>Verimiz ikincisini gösteriyor. Aynı tekrar sınıfı içinde karşılaştırınca LINE, SINE ve LTR'de fark yok
({tr(core["fark"]["fark"])} {iv(core["fark"]["ci"])}). Düşüş satellit, basit tekrar ve SVA'da. Bunlar referansta da az temsil edilen ve kısa okumayla zor ölçülen diziler;
model eğitimde bunlardan az örnek görmüş olabilir.</p></div>

<div class="qa"><p class="q">“Açık” ve “kapalı” etiketlerini nasıl verdiniz? Güvenilir mi?</p>
<p>Bir bölgede moleküllerin en az %25'i açıksa ve bu en az 3 moleküle dayanıyorsa “açık”; hiçbir noktada birden fazla açık molekül yoksa “kapalı” dedik; arada kalanları attık.
Kapalı etiketler çok tutarlı. Açık etiketler orta düzeyde: iki haplotipte de görülme oranı %{pos_agree}. Derinlik haplotip başına yaklaşık {tr(X["derinlik"]["medyan_tum_gozlem"], 0)} molekül olduğu için
“açık” kararı bazen 3–4 moleküle dayanıyor. Bunu bir sınır olarak yazdık ve güçlü etiketlerle ayrıca analiz yaptık.</p></div>

<div class="qa"><p class="q">Model ezberliyor mu, ezberlemiyor mu?</p>
<p>Bu veriyle söyleyemiyoruz. Test anlamlı ({hc["k"]}/{hc["n"]}), genel başarısızlıkla da açıklanamıyor. Ama diziler neredeyse aynı olduğu için model ikisine aynı puanı veriyor,
çok basit bir model de aynı sonucu üretiyor ve ilgili açık etiketlerin çoğu zayıf. Ezberi bunlardan ayırmak için daha güçlü etiketlere ve daha çok kişiye ihtiyaç var.</p></div>

<div class="qa"><p class="q">Uyuşmayan çiftlerin hepsi neden tek yönde?</p>
<p>Referanstaki kopyaların açık olup bizdeki kopyanın kapalı olduğu hiç çift çıkmadı. Bunun bir nedeni, neredeyse aynı kopyalarda kısa okumalı ATAC-seq'in hangi kopyaya ait olduğunu
ayıramaması; referanstaki kopya gerçekte açık olsa bile “kapalı” görünebilir. Bu, paralog etiketimizin zayıf yanı; sıradaki adımda onu da Fiber-seq'ten almak istiyoruz.</p></div>

<div class="qa"><p class="q">Ön kayıt yaptınız ama sonradan analiz eklemişsiniz. Bu çelişki değil mi?</p>
<p>Ön kayıtlı analizleri aynen raporladık. Sonradan eklenenler afişte “inceleme sonrası ek analiz” ve “keşifsel” diye işaretli; bunlar doğrulama değil, sonuçların alternatif
açıklamalarını sınamak için. Kuralları sonuca göre değiştirmedik; sapmaların hepsi tarihli bir günlükte.</p></div>

<div class="qa"><p class="q">Neden ChromBPNet? AlphaGenome ya da Enformer?</p>
<p>ChromBPNet açık, hazır eğitilmiş ve grafik kartı olmadan çalışıyor; bizim kullandığımız hücre tipine uygun bir modeli var. AlphaGenome karşılaştırması planımızda,
ama bu sürümde yok.</p></div>

<div class="qa"><p class="q">GC oranı neden modelden iyi çıkıyor?</p>
<p>Bilmiyoruz ve afişte de böyle yazdık. İki olasılık var: açık bölgeler gerçekten GC bakımından zenginse model bu basit sinyali referans dışında kullanamıyor demektir;
ya da ölçüm yönteminin GC'ye bağlı bir eğilimi vardır. İkisini ayırmak ayrı bir analiz gerektiriyor.</p></div>

<div class="qa"><p class="q">Bu daha önce yapılmamış mı?</p>
<p>2 Aralık 2026'da bioRxiv ve Europe PMC'de sabit bir sorgu listesiyle taradık; gerçek referans dışı pangenom eklemelerinde modeli ölçümle karşılaştıran bir çalışma bulamadık.
En yakınları: FiberTron (pangenom değerlendirmesi yok), hashFrag (ezberi yalnızca referans içinde ölçüyor), Zhang ve ark. 2026 (400 eklemede tahmin var, ölçüm yok).
Tarama kapsamlı ama eksiksiz değil; HPRC'nin hazırlık aşamasındaki eşlik makaleleri olası rakip.</p></div>

<div class="qa"><p class="q">Sonuçlar 10 kişiyle değişirse?</p>
<p>Değişebilir; özellikle B grubu ve ezber testi az sayıya dayanıyor. Bu yüzden ara analiz diyoruz ve 10 kişilik sonucu, ne çıkarsa çıksın, aynı kurallarla raporlayacağız.</p></div>

<h2>7. Söylemeyin / böyle söyleyin</h2>
<table>
<tr><th style="width:42%">Söylemeyin</th><th>Böyle söyleyin</th></tr>
<tr><td>Model referans dışı dizilerde çalışmıyor.</td><td>Model toplamda daha zayıf; yaygın tekrar ailelerinde referanstaki kadar iyi, belirli dizi türlerinde başarısız.</td></tr>
<tr><td>Modelin ezberlediğini gösterdik.</td><td>Ezber testi anlamlı çıktı ama ezberi dizi özdeşliğinden ve etiket hatasından ayıramıyoruz.</td></tr>
<tr><td>Benzerliğin etkisi yok.</td><td>Benzerliğin etkisini gösteremedik; örneklem bunu dışlamaya da yetmiyor.</td></tr>
<tr><td>Etiketler %99 güvenilir.</td><td>Kapalı etiketler çok tutarlı; açık etiketlerin %{pos_agree}'ı iki haplotipte de doğrulanıyor.</td></tr>
<tr><td>Ön kayıtlı, kesin bir sonuç.</td><td>Kuralları önceden yazdık; bu, planlanan 10 kişilik analizin {nb} kişilik ara hâli.</td></tr>
<tr><td>GC oranı modelden daha iyi bir model.</td><td>Referans dışında tek başına GC oranı daha iyi ayırıyor; nedenini henüz bilmiyoruz.</td></tr>
</table>

<h2>8. İş bölümü ve son kontrol</h2>
<p><b>Önerilen paylaşım</b> (ikiniz de her soruyu yanıtlayabilecek durumda olun; bu yalnızca akış için):</p>
<ul>
<li><b>Ada:</b> biyolojik çerçeve (açık kromatin, tekrar aileleri, neden önemli), (a) ve (d) panelleri, SVA ve satellit yorumu, motifler.</li>
<li><b>Serdar:</b> veri ve yöntem tablosu, model ve 6-mer karşılaştırması, (b) ve (c) panelleri, istatistik ve ön kayıt soruları.</li>
</ul>
<p><b>Sunumdan önce:</b></p>
<ul>
<li>Otuz saniyelik özeti ezbere söyleyebiliyor musunuz?</li>
<li>AUROC'u ve güven aralığını bir cümleyle açıklayabiliyor musunuz?</li>
<li>Ezber testindeki üç açıklamayı sayabiliyor musunuz?</li>
<li>“Ara analiz” ifadesini ve nedenini biliyor musunuz?</li>
<li>Kopya kâğıdındaki ilk altı satır aklınızda mı?</li>
<li>Bilmediğiniz bir soru gelirse: “Bunu bu veriyle söyleyemiyoruz; şu analizle bakılabilir” demek, tahmin yürütmekten iyidir.</li>
</ul>
<p class="small">Bu rehberdeki sayılar <code>results/</code> altındaki dosyalardan üretilmiştir (<code>scripts/14_sunum_rehberi.py</code>). Veri 10 bireye genişlediğinde rehber aynı komutla yenilenebilir.
Ayrıntılar: <code>docs/on-kayit.md</code>, <code>docs/sapmalar.md</code>, <code>docs/inceleme-bulgulari.md</code>.</p>
</body></html>"""
    os.makedirs("poster", exist_ok=True)
    open("poster/sunum-rehberi.html", "w", encoding="utf-8").write(html)
    edge = r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe"
    subprocess.run([edge, "--headless", "--disable-gpu", "--no-pdf-header-footer",
                    "--print-to-pdf=" + os.path.abspath("poster/sunum-rehberi.pdf"), os.path.abspath("poster/sunum-rehberi.html")],
                   capture_output=True, timeout=180)
    import re
    d = open("poster/sunum-rehberi.pdf", "rb").read()
    print("poster/sunum-rehberi.pdf sayfa =", len(re.findall(rb"/Type\s*/Page[^s]", d)))


if __name__ == "__main__":
    main()
