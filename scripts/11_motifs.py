"""KESIFSEL EK (on kayitta yok; docs/sapmalar.md): JASPAR motif taramasi.

1) Motif sayimi baseline'i: pencerenin merkezi 1000 bp'sinde LCL ile iliskili TF motiflerinin sayisi.
2) H2 motif sinifi: acik referans disi elemanlarda ChromBPNet'in yakalama orani, motif var/yok'a gore.
Esik: her motif icin rastgele GRCh38 dizisinde p ~ 1e-4'e denk gelen log-odds skoru (ampirik).
Girdi : data/dataset/windows.fa, results/tables/birimler_skorlu.tsv
Cikti : data/dataset/motifs.tsv, results/kesif_motif.json
"""
import json, os, sys, urllib.request
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(__file__))
from seqs import read_fasta, HALF

TFS = {"SPI1 (PU.1)": "MA0080", "IRF4": "MA1419", "IRF8": "MA0652", "RELA (NF-kB)": "MA0107", "NFKB1": "MA0105",
       "EBF1": "MA0154", "RUNX3": "MA0684", "BATF (AP-1)": "MA1634", "POU2F2 (OCT2)": "MA0507", "CTCF": "MA0139",
       "ETS1": "MA0098", "SP1": "MA0079", "NRF1": "MA0506", "YY1": "MA0095"}
LCL = ["SPI1 (PU.1)", "IRF4", "IRF8", "RELA (NF-kB)", "NFKB1", "EBF1", "RUNX3", "BATF (AP-1)", "POU2F2 (OCT2)"]
CACHE = "data/model/jaspar.json"
SEED = 20261202


def get_json(url):
    for _ in range(20):
        try:
            return json.loads(urllib.request.urlopen(url, timeout=60).read())
        except Exception:
            import time; time.sleep(10)
    raise RuntimeError(url)


def load_pwms():
    if os.path.exists(CACHE):
        raw = json.load(open(CACHE))
    else:
        raw = {}
        for name, base in TFS.items():
            v = get_json(f"https://jaspar.elixir.no/api/v1/matrix/{base}/versions/?format=json")
            mid = sorted(v["results"], key=lambda r: int(r["version"]))[-1]["matrix_id"]
            m = get_json(f"https://jaspar.elixir.no/api/v1/matrix/{mid}/?format=json")
            raw[name] = dict(id=mid, pfm=m["pfm"])
        json.dump(raw, open(CACHE, "w"))
    out = {}
    for name, r in raw.items():
        pfm = np.array([r["pfm"][b] for b in "ACGT"], float).T + 0.8          # L x 4, sozde sayim
        out[name] = (r["id"], np.log2(pfm / pfm.sum(1, keepdims=True) / 0.25))
    return out


_LUT = np.full(256, 4, dtype=np.int64)
for _i, _c in enumerate("ACGT"):
    _LUT[ord(_c)] = _i


def scan(seq_idx, pwm):
    """Iki iplikte en iyi konum skorlari (N iceren konumlar -inf)."""
    L = len(pwm); n = len(seq_idx) - L + 1
    if n <= 0:
        return np.array([])
    win = np.lib.stride_tricks.sliding_window_view(seq_idx, L)
    ok = (win < 4).all(1)
    w = np.where(win < 4, win, 0)
    pos = np.arange(L)
    fwd = pwm[pos, w].sum(1)
    rc = pwm[::-1, ::-1]                                  # ters tumleyen PWM
    rev = rc[pos, w].sum(1)
    s = np.maximum(fwd, rev); s[~ok] = -np.inf
    return s


def main():
    pw = load_pwms()
    import pyfaidx
    fa = pyfaidx.Faidx("data/ref/hg38.primary.fa")
    rng = np.random.default_rng(SEED)
    bg = []
    while len(bg) < 400:                                   # 400 x 5 kb rastgele arka plan = 2 Mb
        c = "chr%d" % rng.integers(1, 23); p = int(rng.integers(1e6, fa.index[c].rlen - 1e6))
        s = str(fa.fetch(c, p, p + 4999)).upper()
        if s.count("N") == 0:
            bg.append(_LUT[np.frombuffer(s.encode(), dtype=np.uint8)])
    thr = {}
    for name, (mid, m) in pw.items():
        sc = np.concatenate([scan(b, m) for b in bg])
        thr[name] = float(np.quantile(sc[np.isfinite(sc)], 1 - 1e-4))
    w = read_fasta("data/dataset/windows.fa")
    rows = []
    for uid, s in w.items():
        core = _LUT[np.frombuffer(s[HALF - 500: HALF + 500].encode(), dtype=np.uint8)]
        r = dict(uid=uid)
        for name, (mid, m) in pw.items():
            r[name] = int((scan(core, m) >= thr[name]).sum())
        rows.append(r)
    mot = pd.DataFrame(rows)
    mot["lcl_motif"] = mot[LCL].sum(1); mot["tum_motif"] = mot[list(TFS)].sum(1)
    mot.to_csv("data/dataset/motifs.tsv", sep="\t", index=False)

    P = pd.read_csv("results/tables/birimler_skorlu.tsv", sep="\t").merge(mot, on="uid")
    res = dict(jaspar={k: v[0] for k, v in pw.items()}, esik_p="1e-4 (ampirik, 2 Mb rastgele GRCh38)", auroc={}, h2_motif={})
    for s_ in ("R", "A", "B", "C"):
        x = P[P.stratum == s_]
        if 0 < x.y.sum() < len(x):
            res["auroc"][s_] = dict(lcl_motif=float(roc_auc_score(x.y, x.lcl_motif)), tum_motif=float(roc_auc_score(x.y, x.tum_motif)),
                                    chrombpnet=float(roc_auc_score(x.y, x.chrombpnet)))
    pv = []
    for grp, sub in (("referans disi", P[(P.stratum != "R") & (P.y == 1)]), ("referans ici", P[(P.stratum == "R") & (P.y == 1)])):
        for name in list(TFS) + ["lcl_motif"]:
            has = sub[name] > 0
            a, b = int(sub.pred_chrombpnet[has].sum()), int(has.sum())
            c, d = int(sub.pred_chrombpnet[~has].sum()), int((~has).sum())
            if b >= 5 and d >= 5:
                p = float(stats.fisher_exact([[a, b - a], [c, d - c]])[1])
                res["h2_motif"][f"{grp} | {name}"] = dict(yakalama_motif_var=f"{a}/{b}", yakalama_motif_yok=f"{c}/{d}", p=p)
                pv.append((f"{grp} | {name}", p))
    if pv:
        ps = np.array([p for _, p in pv]); o = np.argsort(ps); q = np.empty(len(ps))
        q[o] = np.minimum.accumulate((ps[o] * len(ps) / np.arange(1, len(ps) + 1))[::-1])[::-1]
        for (k, _), qq in zip(pv, q):
            res["h2_motif"][k]["q"] = float(min(qq, 1))
    # acik elemanlarda LCL motifi tasima orani: referans disi vs ici
    for grp, sub in (("referans_disi_acik", P[(P.stratum != "R") & (P.y == 1)]), ("referans_disi_kapali", P[(P.stratum != "R") & (P.y == 0)]),
                     ("referans_ici_acik", P[(P.stratum == "R") & (P.y == 1)]), ("referans_ici_kapali", P[(P.stratum == "R") & (P.y == 0)])):
        res[grp + "_lcl_motif_orani"] = dict(k=int((sub.lcl_motif > 0).sum()), n=int(len(sub)))
    json.dump(res, open("results/kesif_motif.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps(res, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
