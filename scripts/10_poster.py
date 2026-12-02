"""Afis: results/ altindaki olcumlerden A0 yatay HTML + PDF uretir; yerlesim (tasma/cakisma) denetimi yapar.

Kullanim: 10_poster.py [durum-etiketi]     (ornek: "ARA ANALİZ — 4 birey")
Girdi   : results/{metrics,filter_cascade,label_reliability,setup_check,posthoc}.json, results/fig_*.png
          (istege bagli: results/saglamlik.json, results/kesif_motif.json)
Cikti   : poster/afis.html, poster/afis.pdf
Metindeki her sayi JSON dosyalarindan okunur; yorum cumleleri sayilara bagli kosullarla secilir.
"""
import base64, json, os, re, subprocess, sys

MINUS = "\u2212"


def tr(x, nd=2):
    """Ondalik virgul ve gercek eksi isareti."""
    if x != x:
        return "–"
    s = ("%.*f" % (nd, x)).replace(".", ",")
    if s.strip("-0,") == "":
        s = s.lstrip("-")
    return s.replace("-", MINUS)


def iv(c, nd=2):
    return f"[{tr(c[0], nd)}; {tr(c[1], nd)}]"


def n(x):
    return f"{int(x):,}".replace(",", ".")


def pf(x):
    """p/q degeri; '<' HTML'e guvenli yazilir."""
    return "&lt; 0,001" if x < 0.001 else "= " + tr(x, 3 if x < 0.1 else 2)


def pct(k, nn, nd=0):
    return tr(100 * k / nn, nd) if nn else "–"


def b64(path, mime):
    return 'data:%s;base64,%s' % (mime, base64.b64encode(open(path, "rb").read()).decode())


def img(path):
    if not os.path.exists(path):
        return '<div class="missing">Bu şekil henüz üretilmedi.</div>'
    return '<img src="%s">' % b64(path, "image/png")


def logo(path, mime):
    return '<img src="%s">' % b64(path, mime) if os.path.exists(path) else ""


def load(name, required=True):
    p = f"results/{name}.json"
    if not os.path.exists(p):
        if required:
            raise SystemExit(p + " yok")
        return None
    return json.load(open(p, encoding="utf-8"))


def main():
    status = sys.argv[1] if len(sys.argv) > 1 else "ARA ANALİZ"
    M, C, R, S, X = load("metrics"), load("filter_cascade"), load("label_reliability"), load("setup_check"), load("posthoc")
    G, K = load("saglamlik", False), load("kesif_motif", False)
    P, H = M["performance"], M["H1b"]
    hc, hk = H["chrombpnet"], H["kmer"]
    reg = M["regression_identity"].get("chrombpnet_temel", {})
    nb = len(C["bireyler"])
    gcb, cls, lab, hq = X["gc_baseline"], X["tekrar_sinifi"], X["etiket_gucu"], X["H1b_etiket_niteligi"]
    PR = P["R"]["chrombpnet"]

    # ------------------------------------------------------------ (b) tablosu
    def perf_row(s, name, gkey):
        p = P[s]; c = p["chrombpnet"]
        d = "" if s == "R" else f"{tr(c['auroc'] - PR['auroc'])} {iv(c['d_auroc_ci'])}"
        return (f"<tr><td>{name}{' *' if p['yetersiz_n'] else ''}</td><td>{n(p['n_pos'])} / {n(p['n_neg'])}</td>"
                f"<td>{tr(c['auroc'])} {iv(c['auroc_ci'])}</td><td>{tr(p['kmer']['auroc'])}</td><td>{tr(gcb[gkey]['gc']['auroc'])}</td>"
                f"<td>{tr(c['recall'])}</td><td>{d}</td></tr>")

    rows = "".join(perf_row(s, nm, g) for s, nm, g in (("R", "Referans içi (kontrol)", "referans_ici"), ("A", "A: eşleşme yok ya da &lt; %80", "A"),
                                                         ("B", "B: %80–95", "B"), ("C", "C: &gt; %95", "C")))
    reg_txt = (f"Özdeşlikteki her 10 yüzde puanlık artış için olasılık oranı (OR) {tr(reg['or_per_10pct'])} {iv(reg['ci'])}, "
               f"p {pf(reg['p'])}, n = {reg['n']}" if "or_per_10pct" in reg else "kestirilemedi")

    # ------------------------------------------------------------ (a) etiketler
    bi, ba, eu = R["bireyici_hap1_hap2"], R["bireylerarasi"], X["etiket_uyumu"]
    rel_txt = (f"Aynı bireyin iki haplotipi, {n(bi['n'])} lokusta %{tr(bi['uyum'] * 100, 1)} oranında aynı etiketi taşıyor (Cohen κ = {tr(bi['kappa'])}); "
               f"farklı bireyler arasında κ = {tr(ba['kappa'])} (n = {n(ba['n'])}). Bu yüksek oranın çoğu kapalı–kapalı çiftlerden geliyor "
               f"({n(eu['kapali_kapali'])}). En az bir haplotipte açık görünen {eu['acik_acik'] + eu['uyusmayan']} lokusun yalnızca "
               f"%{pct(eu['acik_acik'], eu['acik_acik'] + eu['uyusmayan'])}'ı iki haplotipte de açık: kapalı etiketler güvenilir, açık etiketler orta düzeyde.")

    # ------------------------------------------------------------ (c) H1b
    disc_A, disc_B = hq["kacirma_vs_A"], hq["kacirma_vs_B"]
    h1b_box = (f"C katmanındaki {H['n_pairs']} çiftin {H['n_discordant']}'i uyuşmuyor; hepsi aynı yönde (eleman açık, paralog kapalı). "
               f"ChromBPNet'in ikili tahmini bunların {hc['k']}'unda paraloğun etiketiyle örtüşüyor: T = {tr(hc['T'])}, "
               f"Wilson %95 GA {iv(hc['wilson'])}, kesin binom testi (0,5'e karşı) p {pf(hc['p'])}."
               if hc["n"] >= 20 else
               f"C katmanındaki {H['n_pairs']} çiftin {H['n_discordant']}'i uyuşmuyor; ön kayıtlı alt sınır (20) altında olduğu için sonuç belirsiz "
               f"(T = {tr(hc['T'])}, {hc['k']}/{hc['n']}).")
    rob = ""
    if G:
        g1, g2 = G["H1b_ekleme_noktasi_yani_haric"], G["H1b_paralog_basina_tek_cift"]
        rob = (f" Ekleme noktasının 10 kb yakınındaki paraloglar çıkarılınca {g1['k']}/{g1['n']}, aynı paraloğu paylaşan çiftler teke "
               f"indirilince {g2['k']}/{g2['n']}.")
    ctrl = (f"<b>Genel bir başarısızlık değil.</b> Tüm uyuşmayan çiftlerde eleman açık olduğu için T aslında bir kaçırma oranı. Bu oran "
            f"({disc_A['C_uyusmayan']}), A katmanındaki açık elemanlardan ({disc_A['diger']}; Fisher kesin testi p {pf(disc_A['fisher_p'])}) ve "
            f"B katmanından ({disc_B['diger']}; p {pf(disc_B['fisher_p'])}) belirgin biçimde yüksek.{rob}"
            f"<br><b>Ama üç açıklama birbirinden ayrılamıyor.</b> "
            f"(1) <i>Dizi aynı:</i> model eleman ile paraloğuna neredeyse aynı skoru veriyor (Pearson r = {tr(hc['eleman_paralog_skor_r'])}); "
            f"{hq['n']} çiftin {hq['te'].get('SVA/Retroposon', 0)}'si SVA ve {hq['hit_ge100']}'inin GRCh38'de 100'den fazla kopyası var, yani "
            f"“paralog” tek bir kopya değil, bir aile. Lokus ezberleyemeyecek kadar basit 6-mer modeli de aynı sonucu veriyor "
            f"({hk['k']}/{hk['n']}); bu, lokus düzeyinde ezberi gereksiz kılıyor ama aile düzeyinde öğrenmeyi dışlamıyor. "
            f"(2) <i>Etiket hatası:</i> bu {hq['n']} açık etiketin {hq['pct_le_27']}'i eşiğin hemen üstünde (≤ %27) ve "
            f"{hq['tek_gozlemde_acik']}'si tek bir gözleme dayanıyor; paraloğu da açık olan çiftlerde medyan %{tr(hq['medyan_pct_uyusan_acik'], 0)}. "
            f"(3) <i>Ezber.</i>")

    # ------------------------------------------------------------ dusus nereden geliyor (inceleme sonrasi)
    def crow(name, d):
        a, b, f = d["referans_disi"], d["referans_ici"], d["fark"]
        return (f"<tr><td>{name}</td><td>{tr(a['auroc'])} {iv(a['ci'])}<br><span class='small'>{a['n_pos']} / {a['n_neg']}</span></td>"
                f"<td>{tr(b['auroc'])}</td><td>{tr(f['fark'])} {iv(f['ci'])}</td></tr>")
    s_nr, s_r, s_f = lab["referans_disi"]["auroc_guclu_pozitif"], lab["referans_ici"]["auroc_guclu_pozitif"], lab["fark_guclu_pozitif"]
    why_rows = (crow("LINE, SINE ve LTR kökenli", cls["LINE+SINE+LTR"]) +
                crow("Diğer: satellit, basit tekrar, SVA, tekrar dışı", cls["diger (satellit, basit tekrar, SVA, TE disi...)"]) +
                f"<tr><td>Yalnızca güçlü açık etiketler (≥ %40)</td><td>{tr(s_nr['auroc'])} {iv(s_nr['ci'])}<br><span class='small'>{s_nr['n_pos']} / {s_nr['n_neg']}</span></td>"
                f"<td>{tr(s_r['auroc'])}</td><td>{tr(s_f['fark'])} {iv(s_f['ci'])}</td></tr>")
    comp = cls["bilesim"]
    share = lambda d: sum(d.get(k, 0) for k in ("LINE", "SINE", "LTR"))
    why_txt = (f"Kontrol bölgelerinin %{tr(100 * share(comp['referans_ici']), 0)}'i LINE, SINE ya da LTR; referans dışı elemanlarda bu pay "
               f"%{tr(100 * share(comp['referans_disi']), 0)}, satellit payı ise %{tr(100 * comp['referans_disi'].get('Satellite', 0), 0)}. "
               f"Referans dışı açık etiketlerin %{tr(100 * lab['referans_disi']['pct_lt30'], 0)}'ü eşiğe yakın (&lt; %30); kontrolde %{tr(100 * lab['referans_ici']['pct_lt30'], 0)}.")

    # ------------------------------------------------------------ H2 + motif (kisa)
    h2 = M["H2"].get("hata~TE (tum)"); yk = X["yakalama_sinif_n10"]
    h2_txt = ""
    if h2:
        h2_txt = (f"<b>Tekrar sınıfı (H2).</b> İkili tahmin doğruluğu sınıflar arasında farklı (ki-kare, Benjamini–Hochberg q {pf(h2['q'])}). "
                  f"Açık elemanları yakalama oranı: " + "; ".join(f"{k} {v}" for k, v in sorted(yk["tablo"].items(), key=lambda kv: eval(kv[1]))) +
                  f" (en az 10 açık elemanı olan sınıflar; ki-kare p {pf(yk['chi2_p'])}, ön kayıtta yok). En zayıf sınıf SVA.")
    mot_txt = ""
    if K:
        a, c0 = K["referans_disi_acik_lcl_motif_orani"], K["referans_disi_kapali_lcl_motif_orani"]
        hm = K["h2_motif"].get("referans disi | lcl_motif")
        mot_txt = (f"<b>Motifler (keşifsel, ön kayıtta yok).</b> Lenfoblastoid hücrelerle ilişkili transkripsiyon faktörü motiflerinden "
                   f"(PU.1, IRF4/8, NF-κB, EBF1, RUNX3, AP-1, OCT2) en az birini taşıma oranı açık referans dışı elemanlarda %{pct(a['k'], a['n'])}, "
                   f"kapalılarda %{pct(c0['k'], c0['n'])}; zenginleşme zayıf." +
                   (f" Model, motif taşıyan açık elemanların {hm['yakalama_motif_var']}'ini, taşımayanların {hm['yakalama_motif_yok']}'sini yakalıyor; "
                    "ancak motifsiz elemanlar aynı zamanda daha zayıf etiketli ve SVA ağırlıklı olduğu için bu ilişki nedensel okunamaz." if hm else ""))

    # ------------------------------------------------------------ cikarimlar
    take = []
    core, oth = cls["LINE+SINE+LTR"], cls["diger (satellit, basit tekrar, SVA, TE disi...)"]
    worse = [s for s in ("A", "B", "C") if P[s]["chrombpnet"]["d_auroc_ci"][1] < 0]
    if worse and core["fark"]["ci"][0] <= 0 <= core["fark"]["ci"][1] and oth["fark"]["ci"][1] < 0:
        take.append(f"<b>ChromBPNet referans dışı elemanlarda toplamda daha düşük başarı gösteriyor, ama düşüş her dizi türünde görülmüyor.</b> "
                    f"AUROC kontrol bölgelerinde {tr(PR['auroc'])}, referans dışı katmanlarda {tr(P['A']['chrombpnet']['auroc'])} / "
                    f"{tr(P['B']['chrombpnet']['auroc'])} / {tr(P['C']['chrombpnet']['auroc'])} (A / B / C). LINE, SINE ve LTR kökenli eklemelerde "
                    f"başarı kontrolle aynı düzeyde ({tr(core['referans_disi']['auroc'])}; fark {tr(core['fark']['fark'])} {iv(core['fark']['ci'])}). "
                    f"Düşüş satellit, basit tekrar, SVA ve tekrar dışı dizilerde toplanıyor ({tr(oth['referans_disi']['auroc'])} {iv(oth['referans_disi']['ci'])}).")
    elif worse:
        take.append(f"<b>ChromBPNet referans dışı elemanlarda daha düşük başarı gösteriyor.</b> AUROC kontrol bölgelerinde {tr(PR['auroc'])}, "
                    f"referans dışı katmanlarda {tr(P['A']['chrombpnet']['auroc'])} / {tr(P['B']['chrombpnet']['auroc'])} / {tr(P['C']['chrombpnet']['auroc'])}.")
    else:
        take.append("<b>Referans dışı elemanlarda kontrol bölgelerine göre güvenilir bir düşüş gösterilemedi.</b>")
    if s_f["ci"][1] < 0 and abs(s_f["fark"]) < abs(P["A"]["chrombpnet"]["auroc"] - PR["auroc"]):
        take.append(f"<b>Farkın bir bölümü etiket gürültüsüyle açıklanabilir.</b> Yalnızca güçlü açık etiketler (fiberlerin ≥ %40'ı erişilebilir) "
                    f"kullanıldığında fark {tr(s_f['fark'])} {iv(s_f['ci'])} düzeyine iniyor ({tr(s_nr['auroc'])} ve {tr(s_r['auroc'])}); "
                    f"ancak bu alt kümede yalnızca {s_nr['n_pos']} açık eleman var.")
    ac = X["A_eksi_C"]
    if "or_per_10pct" in reg and reg["ci"][0] <= 1 <= reg["ci"][1]:
        take.append(f"<b>Özdeşlik azaldıkça başarının düştüğünü (H1) gösteremedik; dışlayamadık da.</b> {reg_txt}. A ile C katmanı arasındaki "
                    f"AUROC farkı {tr(ac['fark'])} {iv(ac['ci'])}." +
                    (f" GRCh38'de hiç eşleşmesi olmayan {G['regresyon']['eslesmesiz_n']} eleman çıkarıldığında OR "
                     f"{tr(G['regresyon']['eslesmesizler_haric']['or_per_10'])} {iv(G['regresyon']['eslesmesizler_haric']['ci'])}."
                     if G and "or_per_10" in G["regresyon"].get("eslesmesizler_haric", {}) else "") +
                    " Aralıklar, H1 yönünde orta büyüklükte bir etkiyle de bağdaşıyor.")
    elif "or_per_10pct" in reg:
        take.append(f"<b>Özdeşliğin düzeltilmiş etkisi ({'H1 ile uyumlu' if reg['ci'][0] > 1 else 'H1 ile ters yönde'}).</b> {reg_txt}.")
    if hc["n"] >= 20 and hc["p"] < 0.05 and hc["T"] > 0.5:
        take.append(f"<b>Ezber testinde (H1b) model, uyuşmayan çiftlerin {hc['k']}/{hc['n']}'inde paraloğun etiketini veriyor; bu, ezberi kanıtlamıyor.</b> "
                    "Sonuç genel bir başarısızlıkla açıklanamıyor, ama dizi özdeşliği, aile düzeyinde öğrenme ve hatalı açık etiketler de aynı tabloyu "
                    "üretir. Ön kayda göre bağlayıcı test 10 bireyli analizdir; bu, ara analizdir.")
    else:
        take.append(f"<b>Ezber testi (H1b) sonuçsuz.</b> T = {tr(hc['T'])} ({hc['k']}/{hc['n']}), p {pf(hc['p'])}.")
    g_nr = gcb["referans_disi"]
    if g_nr["gc"]["ci"][0] > g_nr["chrombpnet"]:
        take.append(f"<b>Beklenmedik bir gözlem:</b> referans dışında tek başına GC oranı (AUROC {tr(g_nr['gc']['auroc'])} {iv(g_nr['gc']['ci'])}) "
                    f"iki modelden de iyi ayırıyor (ChromBPNet {tr(g_nr['chrombpnet'])}, 6-mer {tr(g_nr['kmer'])}). Bunun biyolojik mi yoksa "
                    "ölçüm kaynaklı mı olduğunu bilmiyoruz.")
    take_html = "".join(f"<li>{t}</li>" for t in take)
    dp = X["derinlik"]
    qr_html = ""
    if os.path.exists("poster/qr.svg"):
        url = open("poster/qr.txt").read().strip().replace("https://", "") if os.path.exists("poster/qr.txt") else ""
        qr_html = (f'<div class="qr"><img src="{b64("poster/qr.svg", "image/svg+xml")}">'
                   f'<div><b>Kod, ön kayıt ve sonuçlar</b><br>{url}</div></div>')

    html = f"""<!doctype html><html lang="tr"><head><meta charset="utf-8"><title>Afiş — pangenom erişilebilirlik</title>
<style>
@page {{ size: 1189mm 841mm; margin: 0; }}
* {{ box-sizing: border-box; }}
body {{ margin: 0; width: 1189mm; height: 838mm; font-family: "Segoe UI", Arial, sans-serif; color: #191919; background: #fff;
       font-size: 8.5mm; line-height: 1.38; position: relative; overflow: hidden; }}
header {{ background: #0e3d7e; color: #fff; padding: 10mm 24mm 9mm; display: flex; align-items: center; gap: 16mm; }}
header .txt {{ flex: 1; }}
header h1 {{ font-size: 21mm; line-height: 1.08; margin: 0 0 4mm; font-weight: 700; letter-spacing: -0.3mm; }}
header .sub {{ font-size: 8.6mm; opacity: .92; }}
header .who {{ font-size: 8mm; margin-top: 3mm; }}
.logos {{ display: flex; gap: 8mm; }}
.logos div {{ background: #fff; border-radius: 50%; width: 58mm; height: 58mm; display: flex; align-items: center; justify-content: center; }}
.logos img {{ width: 50mm; height: 50mm; object-fit: contain; }}
.qr {{ display: flex; flex-direction: column; align-items: center; gap: 1.5mm; font-size: 4.6mm; line-height: 1.25; text-align: center; max-width: 76mm; }}
.qr img {{ width: 41mm; height: 41mm; background: #fff; border-radius: 2mm; padding: 1mm; }}
.badge {{ display: inline-block; background: #f2a600; color: #0b0b0b; font-weight: 700; padding: 1.2mm 4mm; border-radius: 2mm;
          font-size: 7mm; margin-left: 4mm; vertical-align: middle; }}
main {{ display: grid; grid-template-columns: 1fr 1.08fr 1.1fr 1.1fr; gap: 10mm; padding: 8mm 24mm 0; }}
main > div {{ min-width: 0; }}
section {{ margin-bottom: 6mm; }}
h2 {{ font-size: 12mm; margin: 0 0 2.4mm; color: #0e3d7e; border-bottom: 0.7mm solid #257de0; padding-bottom: 1mm; }}
p {{ margin: 0 0 2.4mm; }} ul, ol {{ margin: 0 0 2.4mm; padding-left: 7mm; }} li {{ margin-bottom: 1.4mm; }}
.box {{ background: #eef5fe; border-left: 2mm solid #257de0; padding: 3mm 5mm; border-radius: 1.5mm; }}
.key {{ background: #fff6e0; border-left: 2mm solid #f2a600; padding: 3mm 5mm; border-radius: 1.5mm; }}
.fig img {{ width: 100%; display: block; }}
.cap {{ font-size: 7.1mm; color: #444; margin-top: 1.5mm; }}
.tag {{ font-size: 5.4mm; background: #e7e7e7; color: #444; padding: 0.6mm 2.5mm; border-radius: 1.5mm; font-weight: 400; vertical-align: middle; white-space: nowrap; }}
.missing {{ border: 0.6mm dashed #c2c2c2; color: #666; padding: 16mm; text-align: center; }}
table {{ border-collapse: collapse; width: 100%; font-size: 7mm; }}
th, td {{ border-bottom: 0.3mm solid #e0e0e0; padding: 1mm 1.5mm; text-align: left; vertical-align: top; }}
th {{ background: #f3f3f3; }}
.steps td:first-child, .steps th:first-child {{ width: 6mm; color: #0e3d7e; font-weight: 700; }}
.steps td:nth-child(2) {{ font-weight: 600; width: 22%; }}
.steps td:nth-child(4) {{ width: 27%; }}
.small {{ font-size: 7.1mm; color: #444; }}
footer {{ position: absolute; bottom: 5mm; left: 24mm; right: 24mm; font-size: 4.7mm; color: #555; border-top: 0.4mm solid #ccc; padding-top: 1.6mm; }}
</style></head><body>
<header>
<div class="txt">
<h1>Referans genomla eğitilen kromatin modelleri pangenomu görebiliyor mu?</h1>
<div class="sub">GRCh38'de bulunmayan dizilerde ChromBPNet'in erişilebilirlik tahmini, tek molekül Fiber-seq ölçümüyle karşılaştırıldı
<span class="badge">{status}</span></div>
<div class="who">Ada Günay Yıldız (Moleküler Biyoloji ve Genetik) · Serdar Ulaş Budak (Bilgisayar Mühendisliği) — Yıldız Teknik Üniversitesi</div>
</div>
{qr_html}
<div class="logos"><div>{logo("poster/logo/ytu.svg", "image/svg+xml")}</div><div>{logo("poster/logo/biyogen.png", "image/png")}</div></div>
</header>
<main>
<div>
<section><h2>Soru</h2>
<p>İnsan pangenomu (HPRC sürüm 2), referans genom GRCh38'de hiç bulunmayan binlerce DNA parçası içeriyor. Bunların bir kısmı hücrede
"açık", yani erişilebilir durumda; düzenleyici bölge adayı. Diziden kromatin erişilebilirliğini tahmin eden derin öğrenme modelleri ise
yalnızca referans genomla eğitiliyor.</p>
<div class="box"><b>Model, hiç görmediği bu dizilerde de işe yarıyor mu, yoksa referansta gördüğü benzer kopyayı mı "hatırlıyor"?</b></div></section>

<section><h2>Veri</h2>
<ul>
<li><b>{nb} birey</b> ({", ".join(C["bireyler"])}); lenfoblastoid hücre hattı (LCL). HPRC epigenom veri deposu, açık erişimli.</li>
<li><b>Ölçüm:</b> PacBio Fiber-seq; her DNA molekülünde (fiber) açık bölgeler ayrı ayrı görülür. Haplotip başına medyan derinlik
{tr(dp["medyan_tum_gozlem"], 0)} fiber; gözlemlerin %{tr(100 * dp["bilinmiyor_orani"], 0)}'sı derinlik ya da belirsizlik nedeniyle etiketlenemedi.</li>
<li><b>Model:</b> GM12878 ATAC-seq verisiyle eğitilmiş hazır ChromBPNet (ENCODE ENCSR637XSC, fold 0); yeniden eğitilmedi.</li>
</ul></section>

<section><h2>Yöntem</h2>
<table class="steps">
<tr><th>#</th><th>Adım</th><th>Ne yapıldı</th><th>Çıktı</th></tr>
<tr><td>1</td><td>Referans dışı dizileri bul</td><td>Haplotip–GRCh38 hizalama bloklarının örtmediği, iki yanı aynı kromozoma oturan 250 bp – 50 kb'lik eklemeler; aynı noktadaki gözlemler tek lokusta birleştirildi</td><td>{n(C["nonref_gozlem"])} gözlem, {n(C["nonref_lokus"])} lokus</td></tr>
<tr><td>2</td><td>Açık / kapalı etiketi</td><td>Tepe noktasında fiberlerin ≥ %25'i erişilebilir (en az 3 fiber) → açık; hiçbir noktada birden fazla erişilebilir fiber yok → kapalı; derinlik ≥ 10</td><td>{n(C["lokus_etiketli"])} etiketli lokus</td></tr>
<tr><td>3</td><td>Süzme</td><td>Ekleme noktası segmental duplikasyon dışında; model penceresinin yarısından fazlası referans dışı (fiilen ≥ {n(X["birincil_uzunluk_min"])} bp'lik eklemeler)</td><td>{n(C["birincil_lokus"])} lokus: {n(C["birincil_etiket"].get("pos", 0))} açık, {n(C["birincil_etiket"].get("neg", 0))} kapalı</td></tr>
<tr><td>4</td><td>Alt örnekleme</td><td>Hesaplama bütçesi nedeniyle kapalı lokuslardan rastgele 4 : 1 oranında seçim (sabit tohum)</td><td>{n(P["A"]["n_pos"] + P["B"]["n_pos"] + P["C"]["n_pos"])} açık, {n(P["A"]["n_neg"] + P["B"]["n_neg"] + P["C"]["n_neg"])} kapalı eleman</td></tr>
<tr><td>5</td><td>Model girdisi</td><td>Açıkta tepe, kapalıda aralık ortası ± 1.057 bp; haplotipin kendi dizisinden</td><td>2.114 bp'lik pencere</td></tr>
<tr><td>6</td><td>Benzerlik katmanı</td><td>Pencerenin merkezindeki 1 kb megablast ile GRCh38'e hizalandı; en yüksek özdeşlikli kopya "paralog" sayıldı</td><td>A: eşleşme yok ya da &lt; %80 · B: %80–95 · C: &gt; %95</td></tr>
<tr><td>7</td><td>Tahmin</td><td>ChromBPNet; karşılaştırma için 6-mer lojistik regresyon ve yalnızca GC oranı</td><td>Pencere başına skor</td></tr>
<tr><td>8</td><td>Kontrol</td><td>Aynı bireylerin referans <i>içi</i>, uzunluğu eşleştirilmiş bölgeleri (modelin test kromozomları: chr1, chr3, chr6)</td><td>{n(P["R"]["n_pos"])} açık, {n(P["R"]["n_neg"])} kapalı</td></tr>
<tr><td>9</td><td>Ezber testi (H1b)</td><td>C katmanında eleman ile paraloğunun durumu uyuşmuyorsa model hangisinin etiketini veriyor?</td><td>T oranı; kesin binom testi</td></tr>
</table></section>

<section><h2>Ön kayıt ve analizin durumu</h2>
<p>Kurallar, eşikler ve tek birincil test, <b>hiçbir model skoru üretilmeden önce</b> yerel bir Git etiketiyle (<code>prereg-v1</code>,
2 Aralık 2026) sabitlendi. Ön kayda göre bağlayıcı analiz 10 bireyle yapılacak; <b>bu afiş {nb} bireyli bir ara analizdir.</b>
Kesim noktası, 2 bireyli bir ilk bakıştan sonra ve veri indirme hızına göre belirlendi. Proje planından sapmalar
(FIRE tepe dosyası yerine sinyal izlerinden etiket, minimap2 yerine megablast, gkm-SVM yerine 6-mer regresyon) kayıtlıdır.</p>
<p class="small">Kurulum kontrolü (yalnızca GRCh38): ENCODE tepeleri ile GC içeriği eşleştirilmiş arka plan arasında ChromBPNet AUROC
{tr(S["chrombpnet_auroc"])}, 6-mer {tr(S["kmer_auroc"])}. AUROC: ROC eğrisi altındaki alan (0,5 = rastgele, 1 = kusursuz).</p></section>
</div>

<div>
<section class="fig"><h2>(a) Etiketler güvenilir mi?</h2>{img("results/fig_a.png")}
<div class="cap">{rel_txt}</div></section>

<section class="fig"><h2>(b) Özdeşlik azaldıkça başarı düşüyor mu? (H1)</h2>{img("results/fig_b.png")}
<table><tr><th>Katman</th><th>açık / kapalı</th><th>ChromBPNet AUROC [%95 GA]</th><th>6-mer</th><th>GC</th><th>Yakalama</th><th>ΔAUROC (katman {MINUS} kontrol)</th></tr>{rows}</table>
<div class="cap">GA: güven aralığı (lokus düzeyinde özyükleme, 1.000 tekrar). Yakalama: açık elemanların doğru tahmin edilen oranı (duyarlılık);
eşik kontrol bölgelerinde Youden J ile seçildi. * Açık eleman sayısı 30'un altında; kestirim güvenilir değil.</div></section>

<section><h2>Düşüş nereden geliyor? <span class="tag">inceleme sonrası ek analiz</span></h2>
<table><tr><th>Alt küme</th><th>Referans dışı AUROC [%95 GA]<br><span class="small">açık / kapalı</span></th><th>Kontrol</th><th>Fark [%95 GA]</th></tr>{why_rows}</table>
<div class="cap">{why_txt}</div></section>
</div>

<div>
<section class="fig"><h2>(c) Ezber testi: model hangi kopyanın etiketini veriyor? (H1b)</h2>{img("results/fig_c.png")}
<div class="cap">Sol: uyuşmayan çiftlerde modelin ikili tahmininin, paraloğun GM12878 ATAC etiketiyle örtüşme oranı (T); hata çubuğu Wilson %95 GA.
Sağ: C katmanındaki her çift için eleman ve paralog dizisinin skoru; kesikli çizgiler karar eşiği.</div>
<div class="key" style="margin-top:3mm"><b>Birincil test (ara analiz).</b> {h1b_box}</div>
<p style="margin-top:2.6mm">{ctrl}</p></section>

<section><h2>Diğer bulgular</h2>
<p>{h2_txt}</p>
<p>{mot_txt}</p></section>

<section><h2>Sınırlar</h2>
<ul class="small">
<li>Model GM12878 ATAC-seq ile eğitildi; etiketler başka bireylerin Fiber-seq ölçümü. Kontrol bölgeleri aynı uyumsuzluğu taşıdığı için karşılaştırma düzeyi olarak kullanıldı.</li>
<li>Açık etiketler 3–4 fibere dayanabiliyor; kapalı etiket yalnızca ekleme aralığında denetlendi, pencerenin yan dizisi denetlenmedi.</li>
<li>Özdeşliği &gt; %95 olan kopyalarda kısa okumalı ATAC-seq'in haritalanabilirliği düşük; "kapalı" görünen paralogların bir kısmı ölçülememiş olabilir.</li>
<li>Yalnızca {nb} birey ve ≥ {n(X["birincil_uzunluk_min"])} bp'lik eklemeler. Segmental duplikasyon süzgeci ekleme noktasına göre; çok kopyalı diziler kümede kalıyor.</li>
<li>"İnceleme sonrası" ve "keşifsel" işaretli analizler sonuçlar görüldükten sonra eklendi. Danışman onayı ve dış değerlendirme yok; ön kayıt etiketi yerel.</li>
</ul></section>
</div>

<div>
<section class="fig"><h2>(d) Örnek lokus</h2>{img("results/fig_d.png")}
<div class="cap">Referansta bulunmayan bir eklemenin içinde, haplotip koordinatında Fiber-seq erişilebilirliği ve RepeatMasker anotasyonu.</div></section>

<section><h2>Ne öğrendik?</h2><div class="key"><ol style="margin:0">{take_html}</ol></div></section>
<section><h2>Özgünlük ve sıradaki adımlar</h2>
<p class="small">2 Aralık 2026'da bioRxiv ve Europe PMC'de sabit sorgu listesiyle yapılan taramada, gerçek referans dışı pangenom eklemelerinde
diziden erişilebilirlik tahminini ölçümle karşılaştıran bir çalışma bulunmadı. En yakın çalışmalar: FiberTron (pangenom değerlendirmesi yok),
hashFrag v2 (yalnızca referans içi ezber), Zhang ve ark. 2026 (400 ekleme, RNA çıktısı, ölçüm yok).</p>
<ul class="small">
<li>Örneklemi 10, sonra 38 bireye genişletmek; açık etiketi en az iki gözlemle doğrulamak.</li>
<li>Kontrol bölgelerini tekrar sınıfına göre eşleştirmek; paralog etiketini de Fiber-seq'ten almak.</li>
<li>AlphaGenome ve gkm-SVM ile karşılaştırmak; kaçırılan elemanlarda DeepSHAP ile motif analizi yapmak.</li>
</ul></section>
</div>
</main>
<footer>Veri: HPRC sürüm 2 epigenom (s3://hprc-epigenome), HPRC genom derlemeleri (s3://human-pangenomics), ENCODE ENCSR637XSC · Model: ChromBPNet (Pampari ve ark. 2024),
kundajelab/encode-chrombpnet-ATAC-ENCSR637XSC-ENCSR389HIH · Kavram: Rafi ve ark. (hashFrag), homoloji sızıntısı · Etiketleme: FIRE (Vollger ve ark. 2024) ·
Kod, ön kayıt ve inceleme kaydı: yerel Git deposu (docs/on-kayit.md, docs/sapmalar.md, docs/inceleme-bulgulari.md) · Tüm sayılar ve şekiller betiklerle yeniden üretilir.</footer>
<script>
window.addEventListener("load", function () {{
  var f = document.querySelector("footer").getBoundingClientRect().top, bad = [];
  document.querySelectorAll("main > div").forEach(function (c, ci) {{
    var prev = 0;
    c.querySelectorAll(":scope > section").forEach(function (s) {{
      var r = s.getBoundingClientRect(), h = s.querySelector("h2").textContent.trim();
      if (r.bottom > f - 2) bad.push("TASMA sutun " + (ci + 1) + ": " + h + " (" + Math.round(r.bottom - f) + " px)");
      if (r.top < prev - 1) bad.push("CAKISMA sutun " + (ci + 1) + ": " + h);
      if (s.scrollWidth > s.clientWidth + 2) bad.push("YATAY TASMA sutun " + (ci + 1) + ": " + h);
      prev = r.bottom;
    }});
    var last = c.querySelector(":scope > section:last-child").getBoundingClientRect().bottom;
    bad.push("bosluk" + (ci + 1) + "=" + Math.round(f - last));
  }});
  var d = document.createElement("div"); d.id = "fitcheck"; d.style.display = "none";
  d.textContent = "FIT:" + bad.join(" | "); document.body.appendChild(d);
}});
</script>
</body></html>"""
    os.makedirs("poster", exist_ok=True)
    open("poster/afis.html", "w", encoding="utf-8").write(html)
    edge = r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe"
    subprocess.run([edge, "--headless", "--disable-gpu", "--no-pdf-header-footer",
                    "--print-to-pdf=" + os.path.abspath("poster/afis.pdf"), os.path.abspath("poster/afis.html")],
                   capture_output=True, timeout=180)
    dom = subprocess.run([edge, "--headless", "--disable-gpu", "--virtual-time-budget=5000", "--window-size=4494,3179",
                          "--dump-dom", "file:///" + os.path.abspath("poster/afis.html").replace("\\", "/")],
                         capture_output=True, timeout=180).stdout.decode("utf-8", "replace")
    m = re.search(r'id="fitcheck"[^>]*>(FIT:[^<]*)', dom)
    msg = m.group(1) if m else "calistirilamadi"
    pdf = open("poster/afis.pdf", "rb").read() if os.path.exists("poster/afis.pdf") else b""
    pages = len(re.findall(rb"/Type\s*/Page[^s]", pdf))
    sys.stdout.buffer.write(("poster/afis.pdf sayfa=%d | yerlesim: %s\n" % (pages, msg)).encode("utf-8"))


if __name__ == "__main__":
    main()
