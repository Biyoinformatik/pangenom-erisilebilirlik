"""Dizi yardimcilari ve ChromBPNet sarmalayicisi."""
import os
import numpy as np

TEST_CHROMS = ("chr1", "chr3", "chr6")      # ChromBPNet fold_0 test kromozomlari
HELDOUT = TEST_CHROMS + ("chr8", "chr20")   # test + dogrulama (egitimde yok)
HALF = 1057                                  # 2114 / 2
_COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(_COMP)[::-1]


def onehot(seqs, L=2114):
    lut = np.full(256, 4, dtype=np.int64)
    for i, ch in enumerate("ACGT"):
        lut[ord(ch)] = i
    x = np.zeros((len(seqs), L, 5), dtype=np.float32)
    for i, s in enumerate(seqs):
        idx = lut[np.frombuffer(s.encode("ascii"), dtype=np.uint8)]
        x[i, np.arange(L), idx] = 1
    return x[:, :, :4]


def gc_frac(s):
    n = sum(s.count(c) for c in "ACGT")
    return (s.count("G") + s.count("C")) / n if n else float("nan")


def read_fasta(path):
    name, out = None, {}
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
            out[name] = []
        elif name:
            out[name].append(line)
    return {k: "".join(v) for k, v in out.items()}


class ChromBPNet:
    """log-sayim cikisi; ileri ve ters tumleyenin ortalamasi."""
    def __init__(self, path="data/model/chrombpnet_nobias.fold_0.h5"):
        os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
        import tensorflow as tf
        self.m = tf.keras.models.load_model(path, compile=False, custom_objects={"tf": tf})

    def score(self, seqs, chunk=512, both=False):
        f, r = [], []
        for i in range(0, len(seqs), chunk):
            part = seqs[i:i + chunk]
            f.append(self.m.predict(onehot(part), batch_size=64, verbose=0)[1].ravel())
            r.append(self.m.predict(onehot([revcomp(s) for s in part]), batch_size=64, verbose=0)[1].ravel())
            print(f"  chrombpnet {min(i + chunk, len(seqs))}/{len(seqs)}", flush=True)
        f, r = np.concatenate(f), np.concatenate(r)
        return (f, r) if both else (f + r) / 2
