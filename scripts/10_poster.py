"""Afis: results/ altindaki olcum ve sekillerden A0 dikey HTML + PDF uretir.

Kullanim: 10_poster.py [durum-etiketi]     (ornek: "ARA SONUC - 4 birey")
Cikti   : poster/afis.html, poster/afis.pdf
"""
import base64, json, os, subprocess, sys


def tr(x, nd=2):
    return ("%.*f" % (nd, x)).replace(".", ",") if x == x else "–"


def n(x):
    return f"{int(x):,}".replace(",", ".")


def img(path):
    if not os.path.exists(path):
        return '<div class="missing">Bu şekil henüz üretilmedi.</div>'
    return '<img src="data:image/png;base64,%s">' % base64.b64encode(open(path, "rb").read()).decode()


def main():
    status = sys.argv[1] if len(sys.argv) > 1 else "PİLOT"
    M = json.load(open("results/metrics.json", encoding="utf-8"))
    C = json.load(open("results/filter_cascade.json", encoding="utf-8"))
    R = json.load(open("results/label_reliability.json", encoding="utf-8"))
    S = json.load(open("results/setup_check.json", encoding="utf-8"))
    P, H = M["performance"], M["H1b"]
    hc, hk = H["chrombpnet"], H["kmer"]
    reg = M["regression_identity"].get("chrombpnet_temel", {})
    nb = len(C["bireyler"])

    def perf_row(s, name):
        p = P[s]; c = p["chrombpnet"]; k = p["kmer"]
        d = "" if s == "R" else f"{tr(c['d_auroc'])} [{tr(c['d_auroc_ci'][0])}; {tr(c['d_auroc_ci'][1])}] — {c['d_auroc_karar']}"
        flag = " *" if p["yetersiz_n"] else ""
        return (f"<tr><td>{name}{flag}</td><td>{n(p['n_pos'])} / {n(p['n_neg'])}</td>"
                f"<td>{tr(c['auroc'])} [{tr(c['auroc_ci'][0])}; {tr(c['auroc_ci'][1])}]</td>"
                f"<td>{tr(k['auroc'])}</td><td>{tr(c['recall'])}</td><td>{d}</td></tr>")

    rows = "".join(perf_row(s, nm) for s, nm in (("R", "Referans içi (kontrol)"), ("A", "A: eşleşme yok / &lt;%80"),
                                                   ("B", "B: %80–95"), ("C", "C: &gt;%95")))

    # --- sonuc cumleleri (on kayitli adlandirma)
    if hc["n"] < 20:
        h1b_txt = (f"Uyuşmayan çift sayısı {hc['n']} (&lt; 20): ön kayıtlı kurala göre sonuç <b>belirsiz</b>. "
                   f"Gözlenen oran T = {tr(hc['T'])} ({hc['k']}/{hc['n']}).")
    else:
        h1b_txt = (f"T = {tr(hc['T'])} ({hc['k']}/{hc['n']}; Wilson %95 GA {tr(hc['wilson'][0])}–{tr(hc['wilson'][1])}; "
                   f"kesin binom p = {tr(hc['p'], 4)}). Ön kayıtlı adlandırma: <b>{hc['sonuc']}</b>.")
    ae, r_err = hc.get("hata_acik_eleman_A", {}), hc.get("hata_acik_eleman_R", {})
    ctrl = ""
    if ae.get("n") and r_err.get("n"):
        ctrl = (f"Kontrol: açık elemanları kaçırma oranı A katmanında {tr(ae['k'] / ae['n'])} ({ae['k']}/{ae['n']}), "
                f"referans içinde {tr(r_err['k'] / r_err['n'])} ({r_err['k']}/{r_err['n']}). ")
    di = hc["delta_isaret"]
    ctrl += (f"Eleman ve paraloğunun ChromBPNet skorları neredeyse aynı (r = {tr(hc['eleman_paralog_skor_r'])}); "
             f"uyuşmayan çiftlerde skor farkının yönü gözlenen farkla {di['k']}/{di['n']} çiftte uyumlu (p = {tr(di['p'])}).")
    reg_txt = (f"Karıştırıcılar kontrol edilince özdeşliğin doğru tahmine etkisi: %10 özdeşlik artışı başına OR = "
               f"{tr(reg['or_per_10pct'])} [{tr(reg['ci'][0])}; {tr(reg['ci'][1])}], p = {tr(reg['p'], 3)} (n = {reg['n']})."
               if "or_per_10pct" in reg else "Karıştırıcı regresyonu kestirilemedi.")
    h2 = M["H2"].get("hata~TE (tum)")
    h2_txt = ""
    if h2:
        worst = sorted(h2["tablo"].items(), key=lambda kv: kv[1]["dogru_ya_da_yakalanan"] / kv[1]["n"])[:3]
        h2_txt = ("H2: doğruluk TE sınıfları arasında eşit değil (ki-kare q = %s). En düşük doğruluk: " % ("%.1e" % h2["q"]).replace(".", ",") +
                  "; ".join(f"{k} {tr(v['dogru_ya_da_yakalanan'] / v['n'])} (n={v['n']})" for k, v in worst) + ".")
    sg = M["duyarlilik_genis"]
    sens_txt = (f"Duyarlılık (birincil + genişletilmiş küme): ChromBPNet AUROC A/B/C = {tr(sg['A']['chrombpnet'])} / "
                f"{tr(sg['B']['chrombpnet'])} / {tr(sg['C']['chrombpnet'])}; H1b T = {tr(sg['H1b_chrombpnet']['T'])} "
                f"({sg['H1b_chrombpnet']['k']}/{sg['H1b_chrombpnet']['n']}).")
    # --- kesifsel motif blogu
    mot_html = ""
    if os.path.exists("results/kesif_motif.json"):
        K = json.load(open("results/kesif_motif.json", encoding="utf-8"))
        hm = K["h2_motif"].get("referans disi | lcl_motif")
        hr = K["h2_motif"].get("referans ici | lcl_motif")
        a, b = K["referans_disi_acik_lcl_motif_orani"], K["referans_ici_acik_lcl_motif_orani"]
        parts = [f"Açık elemanların LCL'ye özgü TF motifi (PU.1, IRF4/8, NF-κB, EBF1, RUNX3, AP-1, OCT2) taşıma oranı: "
                 f"referans dışı {a['k']}/{a['n']} (%{tr(100 * a['k'] / max(a['n'], 1), 0)}), referans içi {b['k']}/{b['n']} (%{tr(100 * b['k'] / max(b['n'], 1), 0)})."]
        if hm:
            parts.append(f"Referans dışı açık elemanlarda ChromBPNet motif taşıyanların {hm['yakalama_motif_var']}'ini, "
                         f"taşımayanların {hm['yakalama_motif_yok']}'ini yakalıyor (Fisher q = {('%.1e' % hm['q']).replace('.', ',')}).")
        if hr:
            parts.append(f"Referans içinde: {hr['yakalama_motif_var']} ve {hr['yakalama_motif_yok']}.")
        mot_html = ('<section><h2>Keşifsel: motifler <span class="tag">ön kayıtta yok</span></h2><p>' + " ".join(parts) +
                    '</p><p class="small">JASPAR 2024 matrisleri, merkezî 1 kb, ampirik p ≈ 10⁻⁴ eşiği. Hipotez üretmek içindir.</p></section>')

    # --- cikarimlar (sayilardan kurala bagli uretilir)
    take = []
    worse = [s for s in ("A", "B", "C") if P[s]["chrombpnet"].get("d_auroc_karar") == "fark var" and P[s]["chrombpnet"]["d_auroc"] < 0]
    if worse:
        take.append(f"<b>Model referans dışında daha zayıf.</b> ChromBPNet referans içi kontrolde AUROC {tr(P['R']['chrombpnet']['auroc'])}; "
                    f"referans dışı katmanlarda {' / '.join(tr(P[s]['chrombpnet']['auroc']) for s in ('A', 'B', 'C'))} (A / B / C). "
                    f"Fark aralığı sıfırı dışlayan katmanlar: {', '.join(worse)}.")
    else:
        take.append("<b>Referans dışı katmanlarda referans içine göre güvenilir bir düşüş gösterilemedi</b> (fark aralıkları sıfırı kapsıyor).")
    if "or_per_10pct" in reg:
        if reg["ci"][1] < 1:
            take.append(f"<b>Beklenenin tersi:</b> paraloğa benzerlik arttıkça doğru tahmin olasılığı düşüyor (OR = {tr(reg['or_per_10pct'])} / %10). "
                        "Model, referansta hiç benzeri olmayan dizilerde, çok benzeri olanlardan daha iyi.")
        elif reg["ci"][0] > 1:
            take.append(f"<b>H1 ile uyumlu:</b> paraloğa benzerlik arttıkça doğru tahmin olasılığı artıyor (OR = {tr(reg['or_per_10pct'])} / %10).")
        else:
            take.append(f"<b>Benzerliğin düzeltilmiş etkisi belirsiz</b> (OR = {tr(reg['or_per_10pct'])} / %10; aralık 1'i kapsıyor).")
    take.append(f"<b>Ezber testi:</b> {hc['sonuc']} (T = {tr(hc['T'])}, {hc['k']}/{hc['n']}). Eleman ve paralog skorları neredeyse aynı "
                f"(r = {tr(hc['eleman_paralog_skor_r'])}): model çok benzer iki kopyayı diziden ayırt edemiyor; açık/kapalı farkını belirleyen bilgi "
                "2 kb'lik pencerenin dışında (kromatin bağlamı, metilasyon) olabilir.")
    take_html = "".join(f"<li>{t}</li>" for t in take)

    bi, ba = R["bireyici_hap1_hap2"], R["bireylerarasi"]
    rel_txt = f"Aynı bireyin iki haplotipi arasında etiket uyumu %{tr(bi['uyum'] * 100, 1)} (κ = {tr(bi['kappa'])}, n = {n(bi['n'])})"
    if ba["n"]:
        rel_txt += f"; farklı bireyler arasında %{tr(ba['uyum'] * 100, 1)} (κ = {tr(ba['kappa'])}, n = {n(ba['n'])})"
    rel_txt += "."

    html = f"""<!doctype html><html lang="tr"><head><meta charset="utf-8"><title>Afiş — pangenom erişilebilirlik</title>
<style>
@page {{ size: 841mm 1189mm; margin: 0; }}
* {{ box-sizing: border-box; }}
body {{ margin: 0; width: 841mm; height: 1189mm; font-family: "Segoe UI", Arial, sans-serif; color: #191919; background: #fff;
       font-size: 9mm; line-height: 1.4; }}
header {{ background: #0e3d7e; color: #fff; padding: 22mm 28mm 16mm; }}
header h1 {{ font-size: 27mm; line-height: 1.08; margin: 0 0 7mm; font-weight: 700; letter-spacing: -0.3mm; }}
header .sub {{ font-size: 10mm; opacity: .92; }}
header .who {{ font-size: 9mm; margin-top: 5mm; }}
.badge {{ display: inline-block; background: #f2a600; color: #0b0b0b; font-weight: 700; padding: 1.5mm 5mm; border-radius: 2mm;
          font-size: 8mm; margin-left: 4mm; vertical-align: middle; }}
main {{ display: grid; grid-template-columns: 1fr 1.3fr 1.3fr; gap: 12mm; padding: 14mm 28mm 0; }}
section {{ margin-bottom: 9mm; }}
h2 {{ font-size: 13mm; margin: 0 0 3.5mm; color: #0e3d7e; border-bottom: 0.8mm solid #257de0; padding-bottom: 1.5mm; }}
p {{ margin: 0 0 3.5mm; }} ul, ol {{ margin: 0 0 3.5mm; padding-left: 8mm; }} li {{ margin-bottom: 1.6mm; }}
.box {{ background: #eef5fe; border-left: 2mm solid #257de0; padding: 5mm 6mm; border-radius: 1.5mm; }}
.key {{ background: #fff6e0; border-left: 2mm solid #f2a600; padding: 5mm 6mm; border-radius: 1.5mm; }}
.fig img {{ width: 100%; display: block; }}
.fig .cap {{ font-size: 7.4mm; color: #444; margin-top: 2mm; }}
.tag {{ font-size: 6.5mm; background: #e7e7e7; color: #444; padding: 0.8mm 3mm; border-radius: 1.5mm; font-weight: 400; vertical-align: middle; }}
.missing {{ border: 0.6mm dashed #c2c2c2; color: #666; padding: 16mm; text-align: center; }}
table {{ border-collapse: collapse; width: 100%; font-size: 7.2mm; }}
th, td {{ border-bottom: 0.3mm solid #e0e0e0; padding: 1.6mm 2mm; text-align: left; vertical-align: top; }}
th {{ background: #f3f3f3; }}
.flow {{ display: flex; flex-direction: column; gap: 2mm; }}
.flow div {{ background: #f6f6f6; border: 0.4mm solid #d6d6d6; border-radius: 1.5mm; padding: 2.5mm 4mm; }}
.flow div b {{ color: #0e3d7e; }}
.small {{ font-size: 7.4mm; color: #444; }}
footer {{ position: absolute; bottom: 10mm; left: 28mm; right: 28mm; font-size: 5.6mm; color: #555; border-top: 0.4mm solid #ccc; padding-top: 3mm; }}
</style></head><body>
<header>
<h1>Referansta eğitilmiş kromatin modelleri pangenomu görebiliyor mu?</h1>
<div class="sub">GRCh38'de bulunmayan dizilerde ChromBPNet'in erişilebilirlik tahmini, tek molekül Fiber-seq ölçümüyle karşılaştırıldı
<span class="badge">{status}</span></div>
<div class="who">Serdar Ulaş Budak (Bilgisayar Mühendisliği) · Ada (Moleküler Biyoloji ve Genetik)</div>
</header>
<main>
<div>
<section><h2>Soru</h2>
<p>İnsan pangenomu (HPRC sürüm 2), referans genom GRCh38'de hiç bulunmayan binlerce DNA parçası içeriyor ve bunların bir kısmı
hücrede "açık" (düzenleyici olmaya aday). Diziden kromatin erişilebilirliği tahmin eden derin modeller ise yalnızca
referans genomda eğitiliyor.</p>
<div class="box"><b>Model, hiç görmediği bu dizilerde de çalışıyor mu — yoksa referansta gördüğü benzer kopyayı mı
"hatırlıyor"?</b></div></section>

<section><h2>Veri</h2>
<ul>
<li><b>{nb} birey</b> ({", ".join(C["bireyler"])}), lenfoblastoid hücre; HPRC epigenom kovası (açık veri).</li>
<li><b>Ölçüm:</b> PacBio Fiber-seq — her DNA molekülünde açık bölgeler (FIRE). Haplotip başına medyan derinlik ≈ 16 fiber.</li>
<li><b>Referans dışı eleman:</b> haplotip assembly'sinde GRCh38'e hizalanmayan temiz ekleme (250 bp – 50 kb).
{n(C["nonref_gozlem"])} gözlem → {n(C["nonref_lokus"])} lokus.</li>
<li><b>Model:</b> ChromBPNet, GM12878 ATAC-seq (ENCODE ENCSR637XSC, fold 0), yalnızca çıkarım, CPU.</li>
</ul></section>

<section><h2>Yöntem</h2>
<div class="flow">
<div><b>1 · Etiket.</b> Açık: tepe noktasında fiberlerin ≥ %25'i erişilebilir (≥ 3 fiber). Kapalı: hiçbir noktada 1'den fazla FIRE fiberi yok. Derinlik ≥ 10.</div>
<div><b>2 · Süzme.</b> Etiketli {n(C["lokus_etiketli"])} lokus → segmental duplikasyon dışı {n(C["lokus_sd_disi"])} → pencerenin yarısından fazlası referans dışı: <b>{n(C["birincil_lokus"])} lokus</b> ({n(C["birincil_etiket"].get("pos", 0))} açık).</div>
<div><b>3 · Girdi.</b> Tepe ± 1.057 bp, <i>haplotipin kendi dizisinden</i>; referans flankı yok.</div>
<div><b>4 · Benzerlik katmanı.</b> Pencerenin merkezî 1 kb'si GRCh38'e megablast ile hizalanır: A (eşleşme yok / &lt;%80), B (%80–95), C (&gt;%95).</div>
<div><b>5 · Karşılaştırma.</b> Aynı bireylerin referans <i>içi</i> kontrol aralıkları (modelin test kromozomları chr1/3/6) taban çizgisidir.</div>
<div><b>6 · Ezber testi (H1b).</b> &gt;%95 özdeş çiftlerde eleman ile referans paraloğunun durumu uyuşmuyorsa model hangisini izliyor?</div>
</div></section>

<section><h2>Ön kayıt</h2>
<p>Tüm kurallar, eşikler ve tek birincil test, <b>hiçbir model skoru üretilmeden önce</b> Git etiketi
<code>prereg-v1</code> ile zaman damgalandı (2 Aralık 2026). El kitabına göre 10 sapma belgede gerekçeleriyle kayıtlı
(FIRE peak dosyası yerine izlerden etiket; minimap2/nhmmer yerine megablast; gkm-SVM yerine 6-mer lojistik regresyon;
AlphaGenome, motif ve m6A analizleri yok).</p>
<p class="small">Kurulum kontrolü (yalnızca GRCh38): ENCODE peak'leri vs GC eşleşmeli arka plan, test kromozomları —
ChromBPNet AUROC {tr(S["chrombpnet_auroc"])}, 6-mer {tr(S["kmer_auroc"])}.</p></section>

<section><h2>KÄ±sa sÃ¶zlÃ¼k</h2>
<p class="small"><b>Fiber-seq / FIRE:</b> tek DNA molekÃ¼lÃ¼nde aÃ§Ä±k kromatini iÅaretleyen uzun okuma deneyi ve onun aÃ§Ä±k bÃ¶lge Ã§aÄÄ±rÄ±cÄ±sÄ±. <b>Haplotip:</b> anneden ya da babadan gelen kromozom kopyasÄ±.
<b>Paralog:</b> genomun baÅka yerindeki benzer kopya. <b>AUROC:</b> modelin aÃ§Ä±k elemanÄ± kapalÄ±dan yÃ¼ksek puanlama olasÄ±lÄ±ÄÄ± (0,5 = rastgele, 1 = kusursuz).
<b>Segmental duplikasyon (SD):</b> genomda bÃ¼yÃ¼k, neredeyse aynÄ± tekrar bloklarÄ±; Ã¶lÃ§Ã¼m gÃ¼rÃ¼ltÃ¼lÃ¼ olduÄu iÃ§in dÄ±ÅlanmÄ±ÅtÄ±r.</p></section>
</div>

<div>
<section class="fig"><h2>(a) Etiketler güvenilir mi?</h2>{img("results/fig_a.png")}
<div class="cap">{rel_txt} Açık gözlem oranı: referans dışı %{tr(R["acik_oran_nonref"] * 100, 1)}, referans içi kontrol %{tr(R["acik_oran_refin"] * 100, 1)}.</div></section>

<section class="fig"><h2>(b) Benzerlik azaldıkça başarı düşüyor mu? (H1)</h2>{img("results/fig_b.png")}
<table><tr><th>Katman</th><th>açık / kapalı</th><th>ChromBPNet AUROC [%95 GA]</th><th>6-mer</th><th>Duyarlılık</th><th>ΔAUROC (katman − referans içi)</th></tr>{rows}</table>
<div class="cap">* açık lokus sayısı &lt; 30: yetersiz n. Eşik: referans içi kontrolde Youden J. {reg_txt}</div></section>

<section><h2>Kör noktalar (H2)</h2><p>{h2_txt or "TE sınıfı analizi için yeterli n yok."}</p>
<p class="small">{sens_txt} Değişken (bir bireyde açık, diğerinde kapalı) lokus: {M["degisken"]["n"]}; birincil analize girmedi.</p></section>
{mot_html}
</div>

<div>
<section class="fig"><h2>(c) Ezber testi: model hangi kopyayı izliyor? (H1b)</h2>{img("results/fig_c.png")}
<div class="cap">Sol: uyuşmayan çiftlerde modelin ikili tahmininin <i>paraloğun</i> GM12878 ATAC etiketine eşit olma oranı; çizgi Wilson %95 GA.
Sağ: C katmanındaki her çift için eleman ve paralog dizisinin skoru; kesikli çizgiler karar eşiği.</div>
<div class="key" style="margin-top:4mm"><b>Birincil test.</b> C katmanında {H["n_pairs"]} çift, {H["n_discordant"]} uyuşmayan
({H["n_acik_eleman_kapali_paralog"]} eleman açık/paralog kapalı; {H["n_kapali_eleman_acik_paralog"]} tersi). {h1b_txt}</div>
<p style="margin-top:3.5mm">{ctrl}</p></section>

<section class="fig"><h2>(d) Örnek lokus</h2>{img("results/fig_d.png")}
<div class="cap">Referansta olmayan bir eklemenin içinde, haplotip koordinatında Fiber-seq erişilebilirliği ve RepeatMasker anotasyonu.</div></section>

<section><h2>Ne öğrendik?</h2><div class="key"><ol style="margin:0">{take_html}</ol></div></section>

<section><h2>Sınırlar</h2>
<ul class="small">
<li>Model GM12878 ATAC-seq ile eğitildi; etiketler başka bireylerin Fiber-seq ölçümü. Referans içi kontrol bu farkın tabanını verir.</li>
<li>&gt;%95 özdeş kopyalarda kısa okuma ATAC haritalanabilirliği düşük: "kapalı paralog" kısmen ölçülememe olabilir.</li>
<li>Dizi neredeyse aynıysa yalnızca diziye bakan model iki kopyayı ayıramaz; "paraloğu izlemek" tek başına ezber kanıtı değildir.</li>
<li>{nb} birey; güven aralıkları geniş. Danışman onayı ve dış gözden geçirme yok.</li>
</ul></section>

<section><h2>Özgünlük ve sıradaki adımlar</h2>
<p class="small">2 Aralık 2026 taramasında (bioRxiv / Europe PMC, sabit sorgu listesi) gerçek referans dışı pangenom eklemelerinde
dizi→erişilebilirlik modelini ölçümle karşılaştıran bir çalışma bulunmadı; en yakınlar FiberTron (pangenom değerlendirmesi yok),
hashFrag v2 (yalnızca referans içi ezber) ve Zhang ve ark. 2026 (400 ekleme, RNA çıktısı, ölçüm yok).</p>
<ul class="small">
<li>10 bireye, sonra 38 bireyin tamamına genişletme; B ve C katmanlarında yeterli n.</li>
<li>Paralog etiketini Fiber-seq'ten almak (ATAC haritalanabilirlik sorununu kaldırır).</li>
<li>AlphaGenome ve gkm-SVM; DeepSHAP ile kaçırılan elemanlarda motif çözümlemesi; KZFP kaçışı (H3).</li>
</ul></section>
</div>
</main>
<footer>Veri: HPRC Release 2 epigenom (s3://hprc-epigenome), HPRC assembly'leri (s3://human-pangenomics), ENCODE ENCSR637XSC · Model: ChromBPNet (Pampari ve ark. 2024),
kundajelab/encode-chrombpnet-ATAC-ENCSR637XSC-ENCSR389HIH · Kavram: Rafi ve ark. (hashFrag) homoloji sızıntısı · Etiketleme: FIRE (Vollger ve ark. 2024) ·
Kod ve ön kayıt: yerel Git deposu, etiketler prereg-v1 → v1.0 · Tüm şekiller <code>scripts/09_analysis.py</code> ile yeniden üretilir.</footer>
</body></html>"""
    os.makedirs("poster", exist_ok=True)
    open("poster/afis.html", "w", encoding="utf-8").write(html)
    edge = r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe"
    subprocess.run([edge, "--headless", "--disable-gpu", "--no-pdf-header-footer",
                    "--print-to-pdf=" + os.path.abspath("poster/afis.pdf"), os.path.abspath("poster/afis.html")],
                   capture_output=True, timeout=120)
    print("poster/afis.pdf", os.path.getsize("poster/afis.pdf") if os.path.exists("poster/afis.pdf") else "YOK")


if __name__ == "__main__":
    main()
