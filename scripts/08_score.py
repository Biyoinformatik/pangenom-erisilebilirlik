"""Model skorlari: ChromBPNet (log-sayim, ileri+ters tumleyen ortalamasi) ve 6-mer lojistik regresyon.

Kural: on kayit etiketi (git tag prereg-v1) yoksa calismaz.
Girdi : data/dataset/windows.fa (haplotip pencereleri), data/dataset/paralog_windows.fa (hg38 paralog pencereleri)
Cikti : data/dataset/scores.tsv (uid, chrombpnet, kmer, gc), data/dataset/paralog_scores.tsv
"""
import os, subprocess, sys
import joblib, pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from seqs import read_fasta, gc_frac, HALF, ChromBPNet
from kmer import kmer_features


def table(fa_path, model, lr):
    w = read_fasta(fa_path)
    ids = list(w)
    seqs = [w[k] for k in ids]
    core = [s[HALF - 500: HALF + 500] for s in seqs]
    return pd.DataFrame(dict(uid=ids, chrombpnet=model.score(seqs),
                             kmer=lr.decision_function(kmer_features(core)),
                             gc=[gc_frac(c) for c in core]))


if __name__ == "__main__":
    tags = subprocess.run(["git", "tag", "--list", "prereg-v1"], capture_output=True, text=True).stdout
    if "prereg-v1" not in tags:
        sys.exit("DUR: prereg-v1 etiketi yok; on kayittan once skor uretilmez.")
    model = ChromBPNet()
    lr = joblib.load("data/model/kmer_lr.joblib")
    for src, dst in (("data/dataset/windows.fa", "data/dataset/scores.tsv"),
                     ("data/dataset/paralog_windows.fa", "data/dataset/paralog_scores.tsv")):
        if os.path.exists(dst) or not os.path.exists(src):
            print(dst, "var ya da girdi yok"); continue
        t = table(src, model, lr)
        t.to_csv(dst, sep="\t", index=False)
        print(dst, len(t))
