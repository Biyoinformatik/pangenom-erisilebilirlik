"""Kurulum kontrolu (on kayittan ONCE calistirilabilir: yalnizca GRCh38 referans dizisi).

1) ChromBPNet (GM12878 ATAC, fold_0, nobias): test kromozomlarindaki ENCODE peak'leri ile
   GC eslesmeli arka plan arasinda AUROC; peak sinyali ile Spearman.
2) Basit baseline: 6-mer lojistik regresyon (gkm-SVM yerine), egitim kromozomlarinda egitilir,
   ayni test setinde degerlendirilir. Model data/model/kmer_lr.joblib'e yazilir.
Cikti: results/setup_check.json, data/setup/refset.tsv
"""
import json, os, sys, time
import numpy as np, pandas as pd, pyfaidx, joblib
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(__file__))
from seqs import gc_frac, TEST_CHROMS, HELDOUT, HALF, ChromBPNet
from kmer import kmer_features

SEED = 20261202
N_TEST, N_TRAIN = 2000, 15000


def main():
    rng = np.random.default_rng(SEED)
    fa = pyfaidx.Faidx("data/ref/hg38.primary.fa")
    pk = pd.read_csv("data/encode/GM12878_ATAC_ENCFF748UZH.bed.gz", sep="\t", header=None).iloc[:, [0, 1, 2, 6, 9]]
    pk.columns = ["chr", "s", "e", "signal", "summit"]
    autos = ["chr%d" % i for i in range(1, 23)]
    pk = pk[pk.chr.isin(autos)].copy()
    pk["c"] = pk.s + pk.summit
    pk = pk.sort_values("signal", ascending=False).drop_duplicates(["chr", "c"])
    occ = {c: np.sort(g.c.to_numpy()) for c, g in pk.groupby("chr")}

    def seq(c, mid):
        return str(fa.fetch(c, mid - HALF + 1, mid + HALF)).upper()

    def background(chroms, target_gc):
        """Peak'lere >=3 kb uzak, N'siz, GC'si (yuzde 2'lik kovalar) pozitiflerle eslesen rastgele pencereler."""
        want = pd.Series(np.floor(np.array(target_gc) * 50)).value_counts().to_dict()
        got, out = {}, []
        lens = np.array([fa.index[c].rlen for c in chroms], float)
        tries = 0
        while len(out) < len(target_gc) and tries < len(target_gc) * 400:
            tries += 1
            c = chroms[rng.choice(len(chroms), p=lens / lens.sum())]
            mid = int(rng.integers(HALF + 10000, fa.index[c].rlen - HALF - 10000))
            o = occ.get(c, np.array([]))
            j = np.searchsorted(o, mid)
            if (j < len(o) and o[j] - mid < 3000) or (j > 0 and mid - o[j - 1] < 3000):
                continue
            s = seq(c, mid)
            if "N" in s:
                continue
            b = np.floor(gc_frac(s[HALF - 500: HALF + 500]) * 50)
            if got.get(b, 0) < want.get(b, 0):
                got[b] = got.get(b, 0) + 1
                out.append((c, mid, s))
        return out

    def build(chroms, n):
        sub = pk[pk.chr.isin(chroms)]
        p = sub.sample(n=min(n, len(sub)), random_state=SEED)
        pos = [(r.chr, int(r.c), seq(r.chr, int(r.c)), r.signal) for r in p.itertuples()]
        pos = [x for x in pos if "N" not in x[2] and len(x[2]) == 2 * HALF]
        neg = background(list(chroms), [gc_frac(x[2][HALF - 500: HALF + 500]) for x in pos])
        rows = [dict(chr=c, mid=m, y=1, signal=sg, seq=s) for c, m, s, sg in pos] + \
               [dict(chr=c, mid=m, y=0, signal=0.0, seq=s) for c, m, s in neg]
        return pd.DataFrame(rows)

    train_chroms = [c for c in autos if c not in HELDOUT]
    test = build(TEST_CHROMS, N_TEST)
    train = build(train_chroms, N_TRAIN)
    print("test", test.y.value_counts().to_dict(), "train", train.y.value_counts().to_dict(), flush=True)

    Xtr = kmer_features([s[HALF - 500: HALF + 500] for s in train.seq])
    Xte = kmer_features([s[HALF - 500: HALF + 500] for s in test.seq])
    lr = LogisticRegression(C=0.1, max_iter=3000).fit(Xtr, train.y)
    test["kmer"] = lr.decision_function(Xte)
    joblib.dump(lr, "data/model/kmer_lr.joblib")

    m = ChromBPNet()
    t = time.time()
    f, r = m.score(list(test.seq), both=True)
    dt = time.time() - t
    test["chrombpnet"] = (f + r) / 2

    pos = test.y == 1
    res = dict(
        n_test_pos=int(pos.sum()), n_test_neg=int((~pos).sum()), n_train=int(len(train)),
        chrombpnet_auroc=float(roc_auc_score(test.y, test.chrombpnet)),
        kmer_auroc=float(roc_auc_score(test.y, test.kmer)),
        chrombpnet_spearman_signal=float(spearmanr(test.chrombpnet[pos], test.signal[pos])[0]),
        kmer_spearman_signal=float(spearmanr(test.kmer[pos], test.signal[pos])[0]),
        fwd_rc_pearson=float(np.corrcoef(f, r)[0, 1]),
        sec_per_1000_windows=round(dt / (2 * len(test)) * 1000, 1),
        test_chroms=list(TEST_CHROMS), peaks="ENCFF748UZH", seed=SEED,
    )
    os.makedirs("results", exist_ok=True)
    os.makedirs("data/setup", exist_ok=True)
    json.dump(res, open("results/setup_check.json", "w", encoding="utf-8"), indent=1)
    test.drop(columns="seq").to_csv("data/setup/refset.tsv", sep="\t", index=False)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
