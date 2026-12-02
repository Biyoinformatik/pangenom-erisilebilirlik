"""Blok koordinatlarindan referans disi (hg38'e hizalanmayan) temiz eklemeleri cikarir.

Kural (on kayit): haplotip uzerinde hicbir blokla ortulmeyen aralik, uzunluk 250 bp - 50 kb;
iki yanindaki bloklar ayni hg38 kromozomu ve yonunde, aradaki hg38 boslugu |<=50 bp| ya da
ekleme uzunlugunun %10'undan kisa (temiz ekleme; karmasik yer degistirmeler dislanir).
Cikti: data/nonref/<S>.hap<h>.tsv
"""
import glob, os, sys
import numpy as np, pandas as pd

MIN_LEN, MAX_LEN = 250, 50_000

def nonref(path):
    b = pd.read_csv(path, sep="\t", header=None, names="rc rs re qc qs qe st".split())
    b = b[~b.rc.str.contains("_")]  # yalnizca birincil kromozomlar (alt/random/Un haric)
    rows = []
    for qc, g in b.groupby("qc", sort=False):
        g = g.sort_values("qs")
        qs, qe = g.qs.to_numpy(), g.qe.to_numpy()
        cummax = np.maximum.accumulate(qe)
        # i. bloktan sonra bosluk: sonraki blogun basi, o ana kadarki en buyuk bitisten buyukse
        idx = np.flatnonzero(qs[1:] > cummax[:-1])
        for i in idx:
            s, e = int(cummax[i]), int(qs[i + 1])
            L = e - s
            if not (MIN_LEN <= L <= MAX_LEN):
                continue
            left = g.iloc[int(np.argmax(qe[: i + 1]))]   # bitisi boslugun basina denk gelen blok
            right = g.iloc[i + 1]
            if left.rc != right.rc or left.st != right.st:
                continue
            if left.st == "+":
                rgap, rpos = right.rs - left.re, left.re
            else:
                rgap, rpos = left.rs - right.re, right.re
            if abs(rgap) > max(50, 0.1 * L):
                continue
            rows.append((qc, s, e, L, left.rc, int(rpos), left.st, int(rgap)))
    return pd.DataFrame(rows, columns="contig start end length hg38_chr hg38_pos strand hg38_gap".split())

if __name__ == "__main__":
    os.makedirs("data/nonref", exist_ok=True)
    for p in sorted(glob.glob("data/blocks/*.tsv.gz")):
        out = "data/nonref/" + os.path.basename(p).replace(".tsv.gz", ".tsv")
        if os.path.exists(out):
            continue
        d = nonref(p)
        d.to_csv(out, sep="\t", index=False)
        print(out, len(d), "ekleme;", int((d.length >= 1057).sum()), ">=1057 bp", flush=True)
