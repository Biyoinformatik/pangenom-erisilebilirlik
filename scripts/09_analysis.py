"""On kayitli analiz (docs/on-kayit.md) ve asgari afis seti sekilleri.

Girdi : data/dataset/{units,paralog,scores,paralog_scores}.tsv, results/{label_reliability,filter_cascade}.json
Cikti : results/metrics.json, results/tables/*.tsv, results/fig_{a,b,c,d}.png
"""
import json, os, sys, warnings
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score, average_precision_score, roc_curve
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
SEED, B, RATIO = 20261202, 1000, 4
MODELS = {"chrombpnet": "ChromBPNet", "kmer": "6-mer LR"}
COL = {"chrombpnet": "#257de0", "kmer": "#f47230"}
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
STRATA = ["R", "A", "B", "C"]
SHORT = {"R": "Ref. içi", "A": "A: <%80", "B": "B: %80–95", "C": "C: >%95"}
SNAME = {"R": "Referans içi\n(kontrol)", "A": "A: eşleşme yok\nya da <%80", "B": "B: %80–95", "C": "C: >%95"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 15, "axes.edgecolor": AXIS, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
                     "axes.axisbelow": True, "savefig.dpi": 200, "figure.dpi": 100, "axes.titlesize": 16,
                     "axes.titleweight": "bold", "axes.titlelocation": "left"})


def wauprc(y, s):
    npos, nneg = y.sum(), (1 - y).sum()
    if npos == 0 or nneg == 0:
        return np.nan
    w = np.where(y == 1, 1.0, RATIO * npos / nneg)
    ap = average_precision_score(y, s, sample_weight=w)
    prev = 1 / (1 + RATIO)
    return (ap - prev) / (1 - prev)


def auroc(y, s):
    return roc_auc_score(y, s) if 0 < y.sum() < len(y) else np.nan


def boot(y, s, rng):
    out = np.full((B, 2), np.nan)
    n = len(y)
    for b in range(B):
        i = rng.integers(0, n, n)
        out[b] = auroc(y[i], s[i]), wauprc(y[i], s[i])
    return out


def ci(a):
    a = a[~np.isnan(a)]
    return [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))] if len(a) > 50 else [np.nan, np.nan]


def wilson(k, n, z=1.96):
    if n == 0:
        return [np.nan, np.nan]
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [float(c - h), float(c + h)]


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def te_group(c):
    c = str(c)
    for k in ("SINE", "LINE", "LTR", "Retroposon", "Satellite", "Simple_repeat", "DNA", "Low_complexity"):
        if c.startswith(k):
            return {"Retroposon": "SVA/Retroposon", "Simple_repeat": "Basit tekrar"}.get(k, k)
    return "TE dışı" if c in ("none", "nan") else "Diğer"


def main():
    rng = np.random.default_rng(SEED)
    os.makedirs("results/tables", exist_ok=True)
    u = pd.read_csv("data/dataset/units.tsv", sep="\t")
    sc = pd.read_csv("data/dataset/scores.tsv", sep="\t")
    par = pd.read_csv("data/dataset/paralog.tsv", sep="\t")
    ps = pd.read_csv("data/dataset/paralog_scores.tsv", sep="\t").rename(columns={"chrombpnet": "par_chrombpnet", "kmer": "par_kmer", "gc": "par_gc"})
    d = u.merge(sc, on="uid", how="inner").merge(par, on="uid", how="left").merge(ps, on="uid", how="left")
    d["te"] = d.rep_class.map(te_group)
    d.loc[d.kind == "refin", "stratum"] = "R"
    d = d[d.stratum.notna()].copy()
    d["y"] = (d.label == "pos").astype(int)
    dfull = d.copy()                                   # birincil + genisletilmis (duyarlilik)
    d = d[d["set"].isin(["birincil", "refin"])].copy() # on kayit: birincil analiz nonref_frac > 0.5
    M = dict(n_units_scored=int(len(d)))
    P = d[d.label.isin(["pos", "neg"])].copy()          # birincil kume + R
    V = d[d.label == "var"]

    # ---- esik: referans ici kontrolde Youden J
    thr = {}
    R = P[P.stratum == "R"]
    for m in MODELS:
        f, t, th = roc_curve(R.y, R[m])
        thr[m] = float(th[np.argmax(t - f)])
        P["pred_" + m] = (P[m] >= thr[m]).astype(int)
        P["ok_" + m] = (P["pred_" + m] == P.y).astype(int)
    M["thresholds"] = thr

    # ---- katman tablosu
    tab = d.groupby(["stratum", "label"]).size().unstack(fill_value=0).reindex(STRATA).fillna(0).astype(int)
    tab.to_csv("results/tables/katman_tablosu.tsv", sep="\t")
    M["stratum_table"] = tab.to_dict("index")

    # ---- H1: katman basarisi
    perf, bs = {}, {}
    for s in STRATA:
        x = P[P.stratum == s]
        perf[s] = dict(n_pos=int(x.y.sum()), n_neg=int((1 - x.y).sum()), yetersiz_n=bool(x.y.sum() < 30))
        for m in MODELS:
            y, v = x.y.to_numpy(), x[m].to_numpy()
            bs[s, m] = boot(y, v, rng) if len(x) else np.full((B, 2), np.nan)
            perf[s][m] = dict(auroc=float(auroc(y, v)) if len(x) else np.nan, auroc_ci=ci(bs[s, m][:, 0]),
                              nauprc=float(wauprc(y, v)) if len(x) else np.nan, nauprc_ci=ci(bs[s, m][:, 1]),
                              acc=float(x["ok_" + m].mean()) if len(x) else np.nan,
                              recall=float(x.loc[x.y == 1, "pred_" + m].mean()) if x.y.sum() else np.nan,
                              specificity=float(1 - x.loc[x.y == 0, "pred_" + m].mean()) if (1 - x.y).sum() else np.nan)
        if s != "R":
            for m in MODELS:
                diff = bs[s, m] - bs["R", m]
                for j, nm in enumerate(["d_auroc", "d_nauprc"]):
                    c = ci(diff[:, j]); perf[s][m][nm] = float(np.nanmean(diff[:, j])); perf[s][m][nm + "_ci"] = c
                    perf[s][m][nm + "_karar"] = ("fark var" if (c[0] > 0 or c[1] < 0) else
                                                 "belirsiz" if (c[0] < -0.05 or c[1] > 0.05) else "eşdeğer (±0,05)")
            if len(x) > 5:
                perf[s]["spearman_models"] = float(stats.spearmanr(x.chrombpnet, x.kmer)[0])
    M["performance"] = perf

    # ---- karistirici regresyonu
    import statsmodels.formula.api as smf
    N = P[P.stratum != "R"].copy()
    N["id10"] = N.identity * 10; N["ldepth"] = np.log(N.depth_est); N["llen"] = np.log(N.length)
    N["lhits"] = np.log1p(N.n_hits); N["div"] = N.rep_div.fillna(N.rep_div.median())
    keep = N.te.value_counts(); N["te_g"] = np.where(N.te.map(keep) >= 15, N.te, "Diğer")
    reg = {}
    for m in MODELS:
        for name, extra in (("temel", ""), ("etiketli", " + y")):
            for form in (f"ok_{m} ~ id10 + C(te_g) + div + ldepth + gc + llen + lhits{extra}",
                         f"ok_{m} ~ id10 + div + ldepth + gc + llen + lhits{extra}"):
                try:
                    r = smf.logit(form, N).fit(disp=0, maxiter=200)
                    c = r.conf_int().loc["id10"]
                    reg[f"{m}_{name}"] = dict(or_per_10pct=float(np.exp(r.params["id10"])), ci=[float(np.exp(c[0])), float(np.exp(c[1]))],
                                              p=float(r.pvalues["id10"]), n=int(r.nobs), formul=form)
                    break
                except Exception as e:
                    reg[f"{m}_{name}"] = dict(hata=repr(e)[:100])
    M["regression_identity"] = reg

    # ---- H1b (tek birincil test)
    C = P[(P.stratum == "C") & P.par_atac.isin([0, 1])].copy()
    C["disc"] = (C.y != C.par_atac).astype(int)
    D = C[C.disc == 1]
    h1b = dict(n_pairs=int(len(C)), n_discordant=int(len(D)),
               n_acik_eleman_kapali_paralog=int((D.y == 1).sum()), n_kapali_eleman_acik_paralog=int((D.y == 0).sum()))
    for m in MODELS:
        k = int((D["pred_" + m] == D.par_atac).sum()); n = len(D)
        p = float(stats.binomtest(k, n, 0.5).pvalue) if n else np.nan
        T = k / n if n else np.nan
        name = ("belirsiz" if (n < 20 or not p < 0.05) else
                "H1b ile uyumlu: model paraloğu izliyor" if T > 0.5 else "H1b desteklenmedi: model gözlenen kopyayı izliyor")
        r = dict(T=T, k=k, n=n, wilson=wilson(k, n), p=p, sonuc=name)
        for lab, yy in (("acik_eleman", 1), ("kapali_eleman", 0)):
            dd = D[D.y == yy]
            r["T_" + lab] = dict(k=int((dd["pred_" + m] == dd.par_atac).sum()), n=int(len(dd)))
            # kontrol (ii): ayni gozlenen etikette A ve B katmanlarindaki hata orani
            for s in ("A", "B", "R"):
                o = P[(P.stratum == s) & (P.y == yy)]
                r[f"hata_{lab}_{s}"] = dict(k=int((o["pred_" + m] != o.y).sum()), n=int(len(o)))
            cc = C[(C.disc == 0) & (C.y == yy)]
            r[f"hata_{lab}_C_uyusan"] = dict(k=int((cc["pred_" + m] != cc.y).sum()), n=int(len(cc)))
        # kontrol (iii): delta = skor(eleman) - skor(paralog dizisi); gozlenen yon
        dd = D[D["par_" + m].notna()]
        delta = dd[m] - dd["par_" + m]; right = int((np.sign(delta) == np.where(dd.y == 1, 1, -1)).sum())
        r["delta_isaret"] = dict(k=right, n=int(len(dd)), p=float(stats.binomtest(right, len(dd), 0.5).pvalue) if len(dd) else np.nan,
                                 medyan_delta=float(delta.median()) if len(dd) else np.nan)
        ca = C[C["par_" + m].notna()]
        r["eleman_paralog_skor_r"] = float(np.corrcoef(ca[m], ca["par_" + m])[0, 1]) if len(ca) > 3 else np.nan
        h1b[m] = r
    M["H1b"] = h1b
    C.to_csv("results/tables/h1b_ciftler.tsv", sep="\t", index=False)

    # ---- H2
    h2, pv = {}, []
    for key, sub, col in (("hata~TE (tum)", N, "ok_chrombpnet"), ("kacirma~TE (pozitifler)", N[N.y == 1], "pred_chrombpnet")):
        t = sub.groupby("te")[col].agg(["sum", "count"]); t = t[t["count"] >= 20]
        if len(t) >= 2:
            chi = stats.chi2_contingency(np.c_[t["sum"], t["count"] - t["sum"]] + 0.5)
            h2[key] = dict(p=float(chi[1]), tablo={k: dict(dogru_ya_da_yakalanan=int(a), n=int(b)) for k, (a, b) in t.iterrows()})
            pv.append((key, chi[1]))
    try:
        N["div_t"] = pd.qcut(N.rep_div, 3, labels=["genç", "orta", "yaşlı"])
        t = N.groupby("div_t")["ok_chrombpnet"].agg(["sum", "count"])
        chi = stats.chi2_contingency(np.c_[t["sum"], t["count"] - t["sum"]] + 0.5)
        h2["hata~ıraksama üçte birlikleri"] = dict(p=float(chi[1]), tablo={str(k): dict(dogru=int(a), n=int(b)) for k, (a, b) in t.iterrows()})
        pv.append(("hata~ıraksama üçte birlikleri", chi[1]))
    except Exception as e:
        h2["hata~ıraksama"] = dict(hata=repr(e)[:100])
    for (k, _), q in zip(pv, bh([p for _, p in pv]) if pv else []):
        h2[k]["q"] = float(q)
    M["H2"] = h2
    # ---- duyarlilik: birincil + genisletilmis kume (0.25 < nonref_frac)
    F = dfull[dfull.label.isin(["pos", "neg"])].copy()
    sens = {}
    for s_ in ("A", "B", "C"):
        x = F[F.stratum == s_]
        sens[s_] = dict(n_pos=int(x.y.sum()), n_neg=int((1 - x.y).sum()),
                        **{m: float(auroc(x.y.to_numpy(), x[m].to_numpy())) for m in MODELS})
    Fc = F[(F.stratum == "C") & F.par_atac.isin([0, 1]) & (F.y != F.par_atac)]
    for m in MODELS:
        k = int(((Fc[m] >= thr[m]).astype(int) == Fc.par_atac).sum())
        sens["H1b_" + m] = dict(k=k, n=int(len(Fc)), T=k / len(Fc) if len(Fc) else np.nan,
                                p=float(stats.binomtest(k, len(Fc), 0.5).pvalue) if len(Fc) else np.nan)
    M["duyarlilik_genis"] = sens
    M["degisken"] = dict(n=int(len(V)), medyan_chrombpnet=float(V.chrombpnet.median()) if len(V) else np.nan,
                         katman=V.stratum.value_counts().to_dict())
    json.dump(M, open("results/metrics.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False, default=float)
    P.to_csv("results/tables/birimler_skorlu.tsv", sep="\t", index=False)
    figures(M, P, C, d)
    print(json.dumps(M, indent=1, ensure_ascii=False, default=float))


def figures(M, P, C, d):
    rel = json.load(open("results/label_reliability.json", encoding="utf-8"))
    # (a) etiket guvenilirligi + katman tablosu
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw={"width_ratios": [1, 1.5]})
    keys = [("bireyici_hap1_hap2", "Aynı birey\nhap1 – hap2"), ("bireylerarasi", "Farklı\nbireyler")]
    v = [rel[k]["uyum"] for k, _ in keys]
    v = [x if x == x else 0.0 for x in v]
    ax[0].bar(range(2), v, width=0.4, color="#257de0")
    for i, (k, _) in enumerate(keys):
        txt = ("veri yok" if not rel[k]["n"] else
               f"%{v[i]*100:.1f}\nκ = {rel[k]['kappa']:.2f}\nn = {rel[k]['n']:,}".replace(".", "!").replace(",", ".").replace("!", ","))
        ax[0].text(i, v[i] + 0.02, txt, ha="center", va="bottom", fontsize=14)
    ax[0].set_xlim(-0.7, 1.7)
    ax[0].set_xticks(range(2)); ax[0].set_xticklabels([n for _, n in keys]); ax[0].set_ylim(0, 1.3); ax[0].set_yticks([0, .5, 1])
    ax[0].set_ylabel("Açık/kapalı etiket uyumu"); ax[0].set_title("Etiket tekrarlanabilirliği"); ax[0].grid(axis="x", visible=False)
    t = pd.DataFrame(M["stratum_table"]).T.reindex(STRATA)
    for c in ("pos", "neg", "var"):
        if c not in t:
            t[c] = 0
    ax[1].axis("off"); ax[1].set_title("Katman tablosu (lokus sayısı)")
    cells = [[SNAME[s].replace("\n", " "), int(t.loc[s, "pos"]), int(t.loc[s, "neg"]), int(t.loc[s, "var"])] for s in STRATA]
    tb = ax[1].table(cellText=cells, colLabels=["Katman", "Açık", "Kapalı", "Değişken"], loc="center", cellLoc="center", colWidths=[0.46, 0.18, 0.18, 0.18])
    tb.auto_set_font_size(False); tb.set_fontsize(11); tb.scale(1, 2.4)
    for (r, c), cell in tb.get_celld().items():
        cell.set_edgecolor(GRID); cell.set_text_props(color=INK, weight="bold" if r == 0 else "normal")
        if r == 0:
            cell.set_facecolor("#f3f3f3")
    fig.tight_layout(); fig.savefig("results/fig_a.png"); plt.close(fig)

    # (b) katman basarisi
    perf = M["performance"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 5.6))
    for j, (met, lab) in enumerate((("auroc", "AUROC"), ("nauprc", "Normalize AUPRC (4:1)"))):
        for i, m in enumerate(MODELS):
            xs = np.arange(len(STRATA)) + (i - 0.5) * 0.22
            ys = np.array([perf[s][m][met] for s in STRATA], float)
            lo = np.array([perf[s][m][met + "_ci"][0] for s in STRATA], float); hi = np.array([perf[s][m][met + "_ci"][1] for s in STRATA], float)
            ax[j].errorbar(xs, ys, yerr=[ys - lo, hi - ys], fmt="o", ms=11, lw=3, color=COL[m], label=MODELS[m], capsize=0, mec="white", mew=1.5)
            for x, y in zip(xs, ys):
                if not np.isnan(y):
                    ax[j].text(x + (0.06 if i else -0.06), y, f"{y:.2f}".replace(".", ","), ha="left" if i else "right", va="center", fontsize=10.5, color=INK)
        ax[j].set_xticks(range(len(STRATA)))
        ax[j].set_xticklabels([SHORT[s] + "\n" + f"{perf[s]['n_pos']} / {perf[s]['n_neg']}" for s in STRATA], fontsize=13)
        ax[j].axhline(0.5 if met == "auroc" else 0, color=AXIS, lw=1, ls="--"); ax[j].set_ylabel(lab); ax[j].grid(axis="x", visible=False)
        ax[j].set_title(lab); ax[j].set_xlim(-0.6, len(STRATA) - 0.4)
    ax[0].legend(frameon=False, loc="lower left")
    fig.text(0.5, 0.005, "Katman = en yakın GRCh38 paraloğuna özdeşlik · n = açık / kapalı lokus · çubuklar: %95 bootstrap GA", ha="center", fontsize=13, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig("results/fig_b.png"); plt.close(fig)

    # (c) H1b
    h = M["H1b"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 5.6), gridspec_kw={"width_ratios": [1, 1.25]})
    for i, m in enumerate(MODELS):
        r = h[m]
        if r["n"]:
            ax[0].bar(i, r["T"], width=0.4, color=COL[m])
            ax[0].plot([i, i], r["wilson"], color=INK, lw=1.5)
            ax[0].text(i, 1.12, (f"T = {r['T']:.2f}" + "\n" + f"{r['k']}/{r['n']}" + "\n" + ("p < 0.001" if r['p'] < 0.001 else f"p = {r['p']:.3f}")).replace(".", ","), ha="center", va="bottom", fontsize=13)
    ax[0].axhline(0.5, color=INK2, lw=1, ls="--"); ax[0].text(-0.68, 0.51, "0,5", fontsize=13, color=INK2, ha="left")
    ax[0].axhline(1.0, color=INK2, lw=1, ls=":"); ax[0].text(-0.68, 1.01, "paralog-kopyala", fontsize=13, color=INK2, ha="left")
    ax[0].set_xticks(range(2)); ax[0].set_xticklabels(MODELS.values()); ax[0].set_ylim(0, 1.6); ax[0].set_yticks([0, .25, .5, .75, 1]); ax[0].set_xlim(-0.7, 1.7)
    ax[0].set_ylabel("Paraloğun etiketini izleme oranı (T)"); ax[0].set_title("Uyuşmayan çiftler (>%95 özdeş)"); ax[0].grid(axis="x", visible=False)
    cc = C[C.par_chrombpnet.notna()]
    groups = [("Eleman açık, paralog kapalı", (cc.y == 1) & (cc.par_atac == 0), "#f47230", "o"),
              ("Eleman kapalı, paralog açık", (cc.y == 0) & (cc.par_atac == 1), "#6a4ce2", "s"),
              ("Uyuşan çift", cc.y == cc.par_atac, "#c2c2c2", "o")]
    for lab, mk, col, sh in groups[::-1]:
        ax[1].scatter(cc.par_chrombpnet[mk], cc.chrombpnet[mk], s=42 if col != "#c2c2c2" else 16, c=col, marker=sh, edgecolors="white", linewidths=0.8, label=f"{lab} (n={int(mk.sum())})", zorder=3 if col != "#c2c2c2" else 2)
    if len(cc):
        lim = [min(cc.par_chrombpnet.min(), cc.chrombpnet.min()) - 0.2, max(cc.par_chrombpnet.max(), cc.chrombpnet.max()) + 0.2]
        ax[1].plot(lim, lim, color=AXIS, lw=1); ax[1].set_xlim(lim); ax[1].set_ylim(lim)
        t = M["thresholds"]["chrombpnet"]; ax[1].axhline(t, color=INK2, lw=0.8, ls="--"); ax[1].axvline(t, color=INK2, lw=0.8, ls="--")
    ax[1].set_xlabel("ChromBPNet skoru — GRCh38 paralog dizisi"); ax[1].set_ylabel("ChromBPNet skoru — referans dışı eleman")
    ax[1].set_title("Model iki kopyayı ayırt ediyor mu?"); ax[1].legend(frameon=False, fontsize=13, loc="upper left")
    fig.tight_layout(); fig.savefig("results/fig_c.png"); plt.close(fig)

    # (d) ornek lokus
    try:
        cand = d[(d.kind == "nonref") & (d.label == "pos")].sort_values("pct_at_max", ascending=False)
        for r in cand.itertuples():
            f = f"data/tracks/{r.sample}.npz"; key = f"{r.contig}:{r.start}-{r.end}"
            if not os.path.exists(f):
                continue
            z = np.load(f)
            if key + "|pct" not in z:
                continue
            a = int(z[key + "|a"][0]); pct = z[key + "|pct"]; x = (np.arange(len(pct)) + a - r.start) / 1000
            rm = json.load(open(f"data/tracks/{r.sample}.rmsk.json")).get(key, [])
            fig, ax = plt.subplots(2, 1, figsize=(11, 5.0), sharex=True, gridspec_kw={"height_ratios": [4, 1]})
            ax[0].axvspan(0, (r.end - r.start) / 1000, color="#cce3fd", lw=0, zorder=0)
            ax[0].fill_between(x, pct, step="mid", color="#257de0", lw=0)
            ax[0].axvspan((r.center - 1057 - r.start) / 1000, (r.center + 1057 - r.start) / 1000, ymin=0.96, ymax=1, color=INK, lw=0)
            ax[0].text((r.center + 1200 - r.start) / 1000, 97, "model penceresi (2.114 bp)", ha="left", va="center", fontsize=12)
            ax[0].set_ylim(0, 100); ax[0].set_ylabel("Erişilebilir fiber (%)")
            ax[0].set_title(f"{r.sample} hap{r.hap} · GRCh38 {r.hg38_chr}:{int(r.hg38_pos):,} noktasına {int(r.length):,} bp ekleme".replace(",", ".") +
                            f" · katman {r.stratum}\nChromBPNet skoru {r.chrombpnet:.2f}, eşik {M['thresholds']['chrombpnet']:.2f}".replace(".", ","), fontsize=14)
            for s, e, name, cls in rm:
                ax[1].barh(0, (e - s) / 1000, left=(s - r.start) / 1000, height=0.6, color="#00b894" if s >= r.start and e <= r.end else "#c2c2c2", edgecolor="white", lw=1)
                if (e - s) > 0.035 * (x[-1] - x[0]) * 1000:
                    ax[1].text(((s + e) / 2 - r.start) / 1000, 0, name, ha="center", va="center", fontsize=11, color=INK)
            ax[1].set_yticks([]); ax[1].set_ylim(-0.6, 0.6); ax[1].grid(False); ax[1].set_ylabel("RepeatMasker", rotation=0, ha="right", va="center")
            ax[1].set_xlabel("Ekleme başlangıcına göre konum (kb) — açık mavi alan: referansta olmayan dizi"); ax[1].set_xlim(x[0], x[-1])
            fig.tight_layout(); fig.savefig("results/fig_d.png"); plt.close(fig)
            M["ornek_lokus"] = dict(uid=r.uid, sample=r.sample, contig=r.contig, start=int(r.start), end=int(r.end), stratum=r.stratum)
            json.dump(M, open("results/metrics.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False, default=float)
            break
    except Exception as e:
        print("fig_d hata:", repr(e))


if __name__ == "__main__":
    main()
