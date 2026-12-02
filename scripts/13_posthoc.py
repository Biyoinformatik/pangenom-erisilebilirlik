"""INCELEME SONRASI EK ANALIZLER (on kayitta yok; docs/inceleme-bulgulari.md).
Ana bulgularin alternatif aciklamalarini olcer: tekrar sinifi bilesimi, etiket gucu, GC, tek gozleme dayali etiketler.
Girdi : results/tables/birimler_skorlu.tsv, data/dataset/observations.tsv
Cikti : results/posthoc.json
"""
import json, os, sys
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

SEED, B = 20261202, 1000


def auc(y, s):
    y = np.asarray(y); s = np.asarray(s)
    return float(roc_auc_score(y, s)) if 0 < y.sum() < len(y) else float("nan")


def auc_ci(d, col, rng):
    y, s = d.y.to_numpy(), d[col].to_numpy()
    v = []
    for _ in range(B):
        i = rng.integers(0, len(y), len(y))
        if 0 < y[i].sum() < len(i):
            v.append(roc_auc_score(y[i], s[i]))
    return dict(auroc=auc(y, s), ci=[float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))] if len(v) > 50 else [float("nan")] * 2,
                n_pos=int(y.sum()), n_neg=int((1 - y).sum()))


def diff_ci(a, b, col, rng):
    ya, sa, yb, sb = a.y.to_numpy(), a[col].to_numpy(), b.y.to_numpy(), b[col].to_numpy()
    v = []
    for _ in range(B):
        i = rng.integers(0, len(ya), len(ya)); j = rng.integers(0, len(yb), len(yb))
        if 0 < ya[i].sum() < len(i) and 0 < yb[j].sum() < len(j):
            v.append(roc_auc_score(ya[i], sa[i]) - roc_auc_score(yb[j], sb[j]))
    return dict(fark=auc(ya, sa) - auc(yb, sb), ci=[float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))])


def main():
    rng = np.random.default_rng(SEED)
    P = pd.read_csv("results/tables/birimler_skorlu.tsv", sep="\t")
    NR, R = P[P.stratum != "R"].copy(), P[P.stratum == "R"].copy()
    out = {}

    # 1) tekrar sinifi bilesimi: ayni sinif icinde referans disi vs ici
    cls = {}
    for name, f in (("LINE", lambda d: d.te == "LINE"), ("SINE", lambda d: d.te == "SINE"), ("LTR", lambda d: d.te == "LTR"),
                    ("LINE+SINE+LTR", lambda d: d.te.isin(["LINE", "SINE", "LTR"])),
                    ("diger (satellit, basit tekrar, SVA, TE disi...)", lambda d: ~d.te.isin(["LINE", "SINE", "LTR"]))):
        a, b = NR[f(NR)], R[f(R)]
        cls[name] = dict(referans_disi=auc_ci(a, "chrombpnet", rng), referans_ici=auc_ci(b, "chrombpnet", rng),
                         fark=diff_ci(a, b, "chrombpnet", rng) if 0 < a.y.sum() < len(a) and 0 < b.y.sum() < len(b) else None)
    cls["bilesim"] = dict(referans_disi=NR.te.value_counts(normalize=True).round(3).to_dict(),
                          referans_ici=R.te.value_counts(normalize=True).round(3).to_dict())
    out["tekrar_sinifi"] = cls

    # 2) etiket gucu: acik etiketlerin esige yakinligi ve guclu etiketlerle AUROC
    lab = {}
    for name, d in (("referans_disi", NR), ("referans_ici", R)):
        p = d[d.y == 1]
        lab[name] = dict(n_acik=int(len(p)), pct_lt30=float((p.pct_at_max < 30).mean()), fire_le4=float((p.max_fire <= 4).mean()),
                         medyan_pct=float(p.pct_at_max.median()),
                         yakalama_pct={k: f"{int(q.pred_chrombpnet.sum())}/{len(q)}" for k, q in
                                       (("<30", p[p.pct_at_max < 30]), ("30-40", p[(p.pct_at_max >= 30) & (p.pct_at_max < 40)]), (">=40", p[p.pct_at_max >= 40]))},
                         auroc_guclu_pozitif=auc_ci(d[(d.y == 0) | (d.pct_at_max >= 40)], "chrombpnet", rng))
    lab["fark_guclu_pozitif"] = diff_ci(NR[(NR.y == 0) | (NR.pct_at_max >= 40)], R[(R.y == 0) | (R.pct_at_max >= 40)], "chrombpnet", rng)
    for s_ in ("A", "B", "C"):
        d = NR[NR.stratum == s_]
        lab["auroc_guclu_" + s_] = auc_ci(d[(d.y == 0) | (d.pct_at_max >= 40)], "chrombpnet", rng)
        lab["tek_gozlem_orani_" + s_] = float((d.n_obs == 1).mean())
    out["etiket_gucu"] = lab

    # 3) GC tek basina ve model farklari
    gc = {}
    for name, d in (("referans_ici", R), ("referans_disi", NR), ("A", NR[NR.stratum == "A"]), ("B", NR[NR.stratum == "B"]), ("C", NR[NR.stratum == "C"])):
        gc[name] = dict(gc=auc_ci(d, "gc", rng), chrombpnet=auc(d.y, d.chrombpnet), kmer=auc(d.y, d.kmer), uzunluk=auc(d.y, d.length),
                        spearman_chrombpnet_gc=float(stats.spearmanr(d.chrombpnet, d.gc)[0]))
    out["gc_baseline"] = gc
    out["A_eksi_C"] = diff_ci(NR[NR.stratum == "A"], NR[NR.stratum == "C"], "chrombpnet", rng)

    # 4) H1b: uyusmayan ciftlerdeki acik etiketlerin niteligi
    C = P[(P.stratum == "C") & P.par_atac.isin([0, 1])]
    D = C[C.y != C.par_atac]; Cc = C[(C.y == 1) & (C.par_atac == 1)]
    h = dict(n=int(len(D)), pct_esikte_25=int((D.pct_at_max <= 25.0).sum()), pct_le_27=int((D.pct_at_max <= 27.3).sum()),
             fire_le4=int((D.max_fire <= 4).sum()), tek_gozlemde_acik=int((D.n_open == 1).sum()),
             medyan_pct_uyusmayan=float(D.pct_at_max.median()), medyan_pct_uyusan_acik=float(Cc.pct_at_max.median()),
             mannwhitney_p=float(stats.mannwhitneyu(D.pct_at_max, Cc.pct_at_max).pvalue) if len(Cc) else float("nan"),
             te=D.te.value_counts().to_dict(), rep_name=D.rep_name.value_counts().head(5).to_dict(),
             hit_ge100=int((D.n_hits >= 100).sum()), paralog_test_kromozomunda=int(D.par_chr.isin(["chr1", "chr3", "chr6"]).sum()),
             birey=D["sample"].value_counts().to_dict())
    strong = D[(D.pct_at_max >= 30) | (D.n_open >= 2)]
    k = int((strong.pred_chrombpnet == strong.par_atac).sum())
    h["guclu_etiket_alt_kumesi"] = dict(k=k, n=int(len(strong)))
    uniq = D[D.n_hits <= 5]; multi = D[D.n_hits > 5]
    h["tek_kopya_paralog"] = dict(k=int((uniq.pred_chrombpnet == uniq.par_atac).sum()), n=int(len(uniq)))
    h["cok_kopya_aile"] = dict(k=int((multi.pred_chrombpnet == multi.par_atac).sum()), n=int(len(multi)))
    for s_ in ("A", "B"):
        o = P[(P.stratum == s_) & (P.y == 1)]
        kk, nn = int((o.pred_chrombpnet == 0).sum()), len(o)
        kd = int((D.pred_chrombpnet == 0).sum())
        h["kacirma_vs_" + s_] = dict(C_uyusmayan=f"{kd}/{len(D)}", diger=f"{kk}/{nn}", fisher_p=float(stats.fisher_exact([[kd, len(D) - kd], [kk, nn - kk]])[1]))
    out["H1b_etiket_niteligi"] = h

    # 5) etiket uyumu: pozitif uyum
    obs = pd.read_csv("data/dataset/observations.tsv", sep="\t")
    k_ = obs[obs.state != "unk"]
    w = k_.pivot_table(index=["locus", "sample"], columns="hap", values="state", aggfunc="first").dropna()
    oo = int(((w[1] == "open") & (w[2] == "open")).sum()); cc = int(((w[1] == "closed") & (w[2] == "closed")).sum()); dd = int((w[1] != w[2]).sum())
    out["etiket_uyumu"] = dict(acik_acik=oo, kapali_kapali=cc, uyusmayan=dd, pozitif_uyum=oo / (oo + dd) if oo + dd else float("nan"))
    out["derinlik"] = dict(medyan_tum_gozlem=float(obs.depth_est.median()), medyan_derinlik_ge10=float(obs.depth_est[obs.depth_est >= 10].median()),
                           bilinmiyor_orani=float((obs.state == "unk").mean()),
                           birey_medyan=obs.groupby("sample").depth_est.median().round(1).to_dict())
    # 6) H2: acik elemanlarda sinif bazinda yakalama (n>=10)
    pos = NR[NR.y == 1]
    t = pos.groupby("te").pred_chrombpnet.agg(["sum", "count"]); t = t[t["count"] >= 10]
    out["yakalama_sinif_n10"] = dict(tablo={k: f"{int(a)}/{int(b)}" for k, (a, b) in t.iterrows()},
                                     chi2_p=float(stats.chi2_contingency(np.c_[t["sum"], t["count"] - t["sum"]])[1]))
    out["birincil_uzunluk_min"] = int(NR.length.min())
    json.dump(out, open("results/posthoc.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
