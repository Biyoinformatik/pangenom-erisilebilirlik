"""SAGLAMLIK ANALIZLERI (on kayitta yok; inceleme bulgulari uzerine eklendi - docs/inceleme-bulgulari.md).

On kayitli birincil sonuclari DEGISTIRMEZ; onlarin hangi varsayimlara duyarli oldugunu olcer.
Girdi : results/tables/birimler_skorlu.tsv, data/dataset/blast/*.tsv, data/dataset/{units,queries}
Cikti : results/saglamlik.json
"""
import glob, hashlib, json, os, sys, warnings
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(__file__))
from seqs import read_fasta

COLS = "qseqid sseqid pident length qstart qend sstart send evalue bitscore nident qlen sstrand".split()


def wilson(k, n, z=1.96):
    if n == 0:
        return [float("nan")] * 2
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [float(c - h), float(c + h)]


def h1b(D, col="pred_chrombpnet"):
    k, n = int((D[col] == D.par_atac).sum()), int(len(D))
    return dict(k=k, n=n, T=k / n if n else float("nan"), wilson=wilson(k, n),
                p_05=float(stats.binomtest(k, n, 0.5).pvalue) if n else float("nan"))


def collinear_chain(h, qlen):
    """06'daki zincirleme + iki ek kosul: sorgu sirasinda denek konumlari tekduze (ardisik kopyalar toplanmaz),
    ve ozdeslik/kapsama sorgu araliklarinin BIRLESIMI uzerinden (cakisma cift sayilmaz)."""
    best = None
    for (chrom, strand), g in h.groupby(["sseqid", "sstrand"], sort=False):
        g = g.sort_values("bitscore", ascending=False).reset_index(drop=True)
        used = np.zeros(len(g), bool)
        for i in range(len(g)):
            if used[i]:
                continue
            chain = [i]; used[i] = True
            for j in range(i + 1, len(g)):
                if used[j]:
                    continue
                c = g.iloc[chain + [j]].sort_values("qstart")
                q0, q1, s0, s1 = c.qstart.to_numpy(), c.qend.to_numpy(), c.smin.to_numpy(), c.smax.to_numpy()
                if (q0[1:] <= q1[:-1] - 20).any():                 # sorguda cakisma
                    continue
                ok = (s0[1:] >= s1[:-1] - 20).all() if strand == "plus" else (s1[1:] <= s0[:-1] + 20).all()
                if not ok or (s1.max() - s0.min()) > 3 * qlen:      # es-dogrusal degil ya da cok dagilmis
                    continue
                chain.append(j); used[j] = True
            c = g.iloc[chain].sort_values("qstart")
            cov = np.zeros(qlen + 2, bool); nid = 0.0
            for r in c.itertuples():
                new = (~cov[r.qstart:r.qend + 1]).sum()
                nid += r.nident * new / (r.qend - r.qstart + 1)     # cakisan kisim orantili dusulur
                cov[r.qstart:r.qend + 1] = True
            cand = (min(1.0, nid / qlen), cov.sum() / qlen, chrom, int(c.smin.min()), int(c.smax.max()))
            if best is None or cand[0] > best[0]:
                best = cand
    return best


def main():
    P = pd.read_csv("results/tables/birimler_skorlu.tsv", sep="\t")
    M = json.load(open("results/metrics.json", encoding="utf-8"))
    thr = M["thresholds"]["chrombpnet"]
    out = {}

    # ---------- H1b: ciftlerin bagimsizligi ve dogru bos hipotez ----------
    C = P[(P.stratum == "C") & P.par_atac.isin([0, 1])].copy()
    D = C[C.y != C.par_atac].copy()
    out["H1b_on_kayitli"] = h1b(D)
    out["H1b_ekleme_noktasi_yani_haric"] = h1b(D[D.self_site == 0])            # paralog, ekleme noktasinin 10 kb yakininda degil
    D["pk"] = D.par_chr + ":" + (D.par_center // 1000).astype(str)
    out["H1b_paralog_basina_tek_cift"] = h1b(D.sort_values("uid").drop_duplicates("pk"))
    Dd = D[D.self_site == 0].sort_values("uid").drop_duplicates("pk")
    out["H1b_ikisi_birlikte"] = h1b(Dd)
    # yon: tum uyusmayan ciftler 'eleman acik' ise T = kacirma orani; dogru karsilastirma ayni etiketli diger elemanlar
    out["yon"] = dict(acik_eleman=int((D.y == 1).sum()), kapali_eleman=int((D.y == 0).sum()))
    A = P[(P.stratum == "A") & (P.y == 1)]; R = P[(P.stratum == "R") & (P.y == 1)]
    Cc = C[(C.y == 1) & (C.par_atac == 1)]
    miss = lambda x: (int((x.pred_chrombpnet == 0).sum()), int(len(x)))
    kd, nd = miss(D[D.y == 1])
    for name, ref in (("A_katmani_acik", A), ("referans_ici_acik", R), ("C_uyusan_acik", Cc)):
        kr, nr = miss(ref)
        out["kacirma_C_uyusmayan_vs_" + name] = dict(
            C_uyusmayan=f"{kd}/{nd}", karsilastirma=f"{kr}/{nr}",
            fisher_p=float(stats.fisher_exact([[kd, nd - kd], [kr, nr - kr]])[1]),
            binom_p_vs_oran=float(stats.binomtest(kd, nd, kr / nr).pvalue) if 0 < kr < nr else float("nan"))
    # skor duzeyi: uyusmayan ciftlerdeki acik elemanlar, diger acik referans disi elemanlardan dusuk mu skorlaniyor
    oth = P[(P.stratum.isin(["A", "B"])) & (P.y == 1)]
    out["skor_C_uyusmayan_acik_vs_AB_acik"] = dict(
        medyan_C=float(D[D.y == 1].chrombpnet.median()), medyan_AB=float(oth.chrombpnet.median()), esik=thr,
        mannwhitney_p=float(stats.mannwhitneyu(D[D.y == 1].chrombpnet, oth.chrombpnet).pvalue))

    # ---------- regresyon: 'eslesme yok' = %0 ozdeslik varsayimi ----------
    import statsmodels.formula.api as smf
    del C   # patsy formulundeki C() ile ad cakismasin
    N = P[P.stratum != "R"].copy()
    N["id10"] = N.identity * 10; N["ldepth"] = np.log(N.depth_est); N["llen"] = np.log(N.length)
    N["lhits"] = np.log1p(N.n_hits); N["div"] = N.rep_div.fillna(N.rep_div.median())
    N["nohit"] = (N.identity == 0).astype(int)
    keep = N.te.value_counts(); N["te_g"] = np.where(N.te.map(keep) >= 15, N.te, "Diger")
    reg = {}
    for name, sub, form in (
            ("on_kayitli", N, "ok_chrombpnet ~ id10 + C(te_g) + div + ldepth + gc + llen + lhits"),
            ("eslesmesizler_haric", N[N.nohit == 0], "ok_chrombpnet ~ id10 + C(te_g) + div + ldepth + gc + llen + lhits"),
            ("eslesme_gostergeli", N, "ok_chrombpnet ~ id10 + nohit + C(te_g) + div + ldepth + gc + llen + lhits"),
            ("hit_sayisi_haric", N, "ok_chrombpnet ~ id10 + C(te_g) + div + ldepth + gc + llen")):
        try:
            r = smf.logit(form, sub).fit(disp=0, maxiter=300)
            ci = r.conf_int().loc["id10"]
            reg[name] = dict(or_per_10=float(np.exp(r.params["id10"])), ci=[float(np.exp(ci[0])), float(np.exp(ci[1]))],
                             p=float(r.pvalues["id10"]), n=int(r.nobs), yakinsadi=bool(r.mle_retvals.get("converged", False)))
        except Exception as e:
            reg[name] = dict(hata=repr(e)[:120])
    reg["ozdeslik_hit_sayisi_korelasyonu"] = float(np.corrcoef(N.identity, N.lhits)[0, 1])
    reg["eslesmesiz_n"] = int(N.nohit.sum())
    out["regresyon"] = reg

    # ---------- katman atamasi: es-dogrusal zincir sarti ----------
    u = pd.read_csv("data/dataset/units.tsv", sep="\t").set_index("uid")
    q = read_fasta("data/dataset/queries.fa")
    md5 = lambda x: hashlib.md5(x.encode()).hexdigest()
    hits = pd.concat([pd.read_csv(f, sep="\t", header=None, names=COLS) for f in glob.glob("data/dataset/blast/q*.tsv") if os.path.getsize(f) > 0])
    hits = hits[~hits.sseqid.str.contains("_")]
    hits["smin"] = hits[["sstart", "send"]].min(axis=1); hits["smax"] = hits[["sstart", "send"]].max(axis=1)
    grp = dict(tuple(hits.groupby("qseqid", sort=False)))
    pk = pd.read_csv("data/encode/GM12878_ATAC_ENCFF748UZH.bed.gz", sep="\t", header=None).iloc[:, [0, 1, 2]]
    pk.columns = ["chr", "s", "e"]
    peaks = {c: g.sort_values("s")[["s", "e"]].to_numpy() for c, g in pk.groupby("chr")}
    pmax = int((pk.e - pk.s).max())

    def atac(c, a, b):
        p = peaks.get(c)
        if p is None:
            return -1
        i = np.searchsorted(p[:, 0], a - pmax); j = np.searchsorted(p[:, 0], b)
        s = p[i:j]
        return int(((s[:, 1] >= a) & (s[:, 0] < b)).any())

    alt = []
    for uid in P[P.stratum.isin(["A", "B", "C"])].uid:
        if uid not in q:
            continue
        h = grp.get(md5(q[uid])); qlen = len(q[uid])
        if h is None:
            alt.append((uid, "A", 0.0, -1)); continue
        idn, cov, chrom, lo, hi = collinear_chain(h, qlen)
        st = "C" if cov >= 0.8 and idn > 0.95 else ("B" if cov >= 0.8 and idn >= 0.80 else "A")
        alt.append((uid, st, idn, atac(chrom, lo, hi) if chrom not in ("chrY", "chrM") else -1))
    alt = pd.DataFrame(alt, columns=["uid", "stratum2", "identity2", "par_atac2"])
    X = P.merge(alt, on="uid")
    chg = X[X.stratum != X.stratum2]
    alt.to_csv("results/tables/esdogrusal_katman.tsv", sep="\t", index=False)
    res = dict(degisen_birim=int(len(chg)),
               gecisler={f"{a}->{b}": int(k_) for (a, b), k_ in chg.groupby(["stratum", "stratum2"]).size().items()}, auroc={})
    for s_ in ("A", "B", "C"):
        x = X[X.stratum2 == s_]
        res["auroc"][s_] = dict(n_pos=int(x.y.sum()), n_neg=int((1 - x.y).sum()),
                                chrombpnet=float(roc_auc_score(x.y, x.chrombpnet)) if 0 < x.y.sum() < len(x) else float("nan"))
    D2 = X[(X.stratum2 == "C") & X.par_atac2.isin([0, 1]) & (X.y != X.par_atac2)]
    k2 = int((D2.pred_chrombpnet == D2.par_atac2).sum())
    res["H1b"] = dict(k=k2, n=int(len(D2)), T=k2 / len(D2) if len(D2) else float("nan"), wilson=wilson(k2, len(D2)),
                      p_05=float(stats.binomtest(k2, len(D2), 0.5).pvalue) if len(D2) else float("nan"))
    out["esdogrusal_zincir"] = res

    json.dump(out, open("results/saglamlik.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
