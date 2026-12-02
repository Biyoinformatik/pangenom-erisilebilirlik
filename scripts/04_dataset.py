"""Etiketli veri seti: gozlem etiketleri, lokus kumeleri, temsilci alel, pencere merkezi, nonref_frac.

Model skoru ve benzerlik katmani KULLANMAZ. Esikler on kayitta (docs/on-kayit.md) sabittir.
Cikti: data/dataset/observations.tsv, data/dataset/units.tsv,
       results/filter_cascade.json, results/label_reliability.json
"""
import glob, gzip, json, os, sys
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from seqs import TEST_CHROMS, HALF

SEED = 20261202
MIN_DEPTH = 10        # haplotipe ozgu Fiber-seq derinligi (fiber)
OPEN_PCT = 25.0       # tepe noktasinda erisilebilir fiber yuzdesi >= -> acik
OPEN_MIN_FIRE = 3     # tepe noktasinda en az FIRE fiber sayisi
CLOSED_MAX_FIRE = 1   # araligin her yerinde en cok bu kadar FIRE fiberi -> kapali
LOCUS_GAP = 100       # hg38 ekleme noktasi yakinligi (bp)
LEN_RATIO = 0.8       # ayni lokus icin uzunluk orani
NEG_PER_POS = 4       # paralog aramasina girecek negatif:pozitif orani
REFIN_POS_MAX, REFIN_NEG_MAX = 1500, 3000


def state(d):
    ok = d.depth_est >= MIN_DEPTH
    op = ok & (d.pct_at_max >= OPEN_PCT) & (d.max_fire >= OPEN_MIN_FIRE)
    cl = ok & (d.max_fire <= CLOSED_MAX_FIRE)
    return np.where(op, "open", np.where(cl, "closed", "unk"))


def cluster(d):
    """hg38 ekleme noktasi +/- LOCUS_GAP ve uzunluk orani >= LEN_RATIO olan gozlemler ayni lokus."""
    d = d.sort_values(["hg38_chr", "hg38_pos", "length"]).reset_index(drop=True)
    ids = np.zeros(len(d), int); nxt = 0
    open_c = []   # (id, chr, pos, len)
    for i, r in enumerate(d.itertuples()):
        open_c = [c for c in open_c if c[1] == r.hg38_chr and r.hg38_pos - c[2] <= LOCUS_GAP]
        hit = next((c for c in open_c if min(c[3], r.length) / max(c[3], r.length) >= LEN_RATIO), None)
        if hit is None:
            hit = (nxt, r.hg38_chr, r.hg38_pos, r.length); open_c.append(hit); nxt += 1
        ids[i] = hit[0]
    d["locus"] = ["L%06d" % x for x in ids]
    return d


def segdup_index():
    sd = {}
    with gzip.open("data/ref/genomicSuperDups.txt.gz", "rt") as f:
        for line in f:
            a = line.split("\t")
            sd.setdefault(a[1], []).append((int(a[2]), int(a[3])))
    out = {}
    for c, iv in sd.items():
        iv.sort(); m = [list(iv[0])]
        for s, e in iv[1:]:
            if s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = np.array(m)
    return out


def in_sd(sd, c, p):
    m = sd.get(c)
    if m is None:
        return 0
    i = np.searchsorted(m[:, 0], p, side="right") - 1
    return int(i >= 0 and m[i, 1] > p)


def main():
    rng = np.random.default_rng(SEED)
    obs = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob("data/labels/*.tsv"))], ignore_index=True)
    obs["state"] = state(obs)
    obs["nonref_frac"] = (np.minimum(obs.center + HALF, obs.end) - np.maximum(obs.center - HALF, obs.start)) / (2 * HALF)
    sd = segdup_index()
    obs["sd"] = [in_sd(sd, c, p) for c, p in zip(obs.hg38_chr, obs.hg38_pos)]
    os.makedirs("data/dataset", exist_ok=True); os.makedirs("results", exist_ok=True)
    casc = {"bireyler": sorted(obs["sample"].unique().tolist())}

    # ---------------- referans disi ----------------
    nr = cluster(obs[obs.kind == "nonref"].copy())
    casc["nonref_gozlem"] = len(nr); casc["nonref_lokus"] = int(nr.locus.nunique())
    g = nr.groupby("locus")
    n_open = g.state.apply(lambda s: (s == "open").sum()); n_closed = g.state.apply(lambda s: (s == "closed").sum())
    lab = pd.Series(np.where((n_open > 0) & (n_closed == 0), "pos",
                    np.where((n_open == 0) & (n_closed > 0), "neg",
                    np.where((n_open > 0) & (n_closed > 0), "var", "unk"))), index=n_open.index)
    nr["label"] = nr.locus.map(lab); nr["n_open"] = nr.locus.map(n_open); nr["n_closed"] = nr.locus.map(n_closed)
    nr["n_obs"] = nr.locus.map(g.size())
    casc["lokus_etiket"] = lab.value_counts().to_dict()
    # temsilci alel: pos/var -> en yuksek erisilebilirlikli acik gozlem; neg -> en derin kapali gozlem
    nr["_k"] = np.where(nr.state == "open", 2e6 + nr.pct_at_max, np.where(nr.state == "closed", 1e6 + nr.depth_est, 0))
    nr.loc[(nr.label == "neg") & (nr.state != "closed"), "_k"] = -1
    rep = nr.sort_values(["locus", "_k", "sample", "hap"], ascending=[True, False, True, True]).drop_duplicates("locus")
    rep = rep[rep.label != "unk"].drop(columns="_k")
    rep["uid"] = "N_" + rep.locus
    casc["lokus_etiketli"] = len(rep)
    casc["lokus_sd_disi"] = int((rep.sd == 0).sum())
    rep["set"] = np.where((rep.sd == 0) & (rep.nonref_frac > 0.5), "birincil",
                  np.where((rep.sd == 0) & (rep.nonref_frac > 0.25), "genis", "disi"))
    rep["in_blast"] = 0
    for name in ("birincil", "genis"):
        prim = rep[rep.set == name]
        casc[f"{name}_lokus"] = len(prim)
        casc[f"{name}_etiket"] = prim.label.value_counts().to_dict()
        # paralog aramasi alt kumesi: tum pos + var; negatiflerden tohumlu rastgele NEG_PER_POS x pos
        negs = prim[prim.label == "neg"]
        k = min(len(negs), NEG_PER_POS * int((prim.label == "pos").sum()))
        pick = set(negs.uid.iloc[rng.choice(len(negs), k, replace=False)]) | set(prim.uid[prim.label != "neg"])
        rep.loc[rep.uid.isin(pick), "in_blast"] = 1
    casc["paralog_aramasi"] = rep[rep.in_blast == 1].groupby("set").label.value_counts().unstack(fill_value=0).to_dict("index")

    # ---------------- referans ici kontrol (yalnizca test kromozomlari, uzunluk >= 1057) ----------------
    ri = obs[(obs.kind == "refin") & obs.hg38_chr.isin(TEST_CHROMS) & (obs.length >= HALF) & (obs.state != "unk")].copy()
    ri = ri[ri.sd == 0]
    ri["label"] = np.where(ri.state == "open", "pos", "neg")
    casc["refin_test_krom"] = ri.label.value_counts().to_dict()
    parts = []
    for l, mx in (("pos", REFIN_POS_MAX), ("neg", REFIN_NEG_MAX)):
        s = ri[ri.label == l]
        parts.append(s.iloc[rng.choice(len(s), min(mx, len(s)), replace=False)])
    ri = pd.concat(parts).reset_index(drop=True)
    ri["uid"] = ["R_%05d" % i for i in range(len(ri))]
    ri["locus"] = ri.uid; ri["n_obs"] = 1; ri["n_open"] = (ri.label == "pos").astype(int)
    ri["n_closed"] = (ri.label == "neg").astype(int); ri["in_blast"] = 0; ri["set"] = "refin"
    casc["refin_secilen"] = ri.label.value_counts().to_dict()

    units = pd.concat([rep[rep.in_blast == 1], ri], ignore_index=True)
    units.to_csv("data/dataset/units.tsv", sep="\t", index=False)
    for f in ("windows.fa", "queries.fa", "scores.tsv", "paralog_scores.tsv", "paralog.tsv", "paralog_windows.fa"):
        if os.path.exists("data/dataset/" + f):      # uid'ler degisti: turetilmis dosyalar gecersiz
            os.remove("data/dataset/" + f)
    rep.to_csv("data/dataset/loci_all.tsv", sep="\t", index=False)
    nr.drop(columns="_k").to_csv("data/dataset/observations.tsv", sep="\t", index=False)

    # ---------------- etiket guvenilirligi (yalnizca etiketler) ----------------
    k = nr[nr.state != "unk"]
    rel = {}
    # ayni bireyin iki haplotipi (homozigot eklemeler)
    w = k.pivot_table(index=["locus", "sample"], columns="hap", values="state", aggfunc="first").dropna()
    rel["bireyici_hap1_hap2"] = dict(n=len(w), uyum=float((w[1] == w[2]).mean()), kappa=kappa(w[1], w[2]))
    # farkli bireyler: lokus basina bireyin ilk gozlemi, rastgele bir cift
    f = k.sort_values("hap").drop_duplicates(["locus", "sample"])
    pairs = []
    for _, gg in f.groupby("locus"):
        if len(gg) >= 2:
            i, j = rng.choice(len(gg), 2, replace=False)
            pairs.append((gg.state.iloc[i], gg.state.iloc[j]))
    pr = pd.DataFrame(pairs, columns=["a", "b"])
    rel["bireylerarasi"] = dict(n=len(pr), uyum=float((pr.a == pr.b).mean()), kappa=kappa(pr.a, pr.b))
    rel["gozlem_durum"] = nr.state.value_counts().to_dict()
    rel["acik_oran_nonref"] = float((k.state == "open").mean())
    ro = obs[(obs.kind == "refin") & (obs.state != "unk")]
    rel["acik_oran_refin"] = float((ro.state == "open").mean())
    rel["esikler"] = dict(MIN_DEPTH=MIN_DEPTH, OPEN_PCT=OPEN_PCT, OPEN_MIN_FIRE=OPEN_MIN_FIRE, CLOSED_MAX_FIRE=CLOSED_MAX_FIRE)
    json.dump(casc, open("results/filter_cascade.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    json.dump(rel, open("results/label_reliability.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps(casc, indent=1, ensure_ascii=False)); print(json.dumps(rel, indent=1, ensure_ascii=False))


def kappa(a, b):
    a = (np.asarray(a) == "open").astype(int); b = (np.asarray(b) == "open").astype(int)
    if len(a) == 0:
        return float("nan")
    po = (a == b).mean(); pa, pb = a.mean(), b.mean()
    pe = pa * pb + (1 - pa) * (1 - pb)
    return float((po - pe) / (1 - pe)) if pe < 1 else float("nan")


if __name__ == "__main__":
    main()
