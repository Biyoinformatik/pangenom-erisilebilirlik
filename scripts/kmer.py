"""Ters tumleyenle birlestirilmis 6-mer frekans ozellikleri (basit dizi baseline'i)."""
import itertools
import numpy as np

K = 6
_COMP = str.maketrans("ACGT", "TGCA")
_kmers = ["".join(p) for p in itertools.product("ACGT", repeat=K)]
_canon = sorted({min(k, k.translate(_COMP)[::-1]) for k in _kmers})
_cidx = {k: i for i, k in enumerate(_canon)}
_MAP = np.array([_cidx[min(k, k.translate(_COMP)[::-1])] for k in _kmers])
_LUT = np.full(256, -1, dtype=np.int64)
for _i, _ch in enumerate("ACGT"):
    _LUT[ord(_ch)] = _i


def kmer_features(seqs):
    X = np.zeros((len(seqs), len(_canon)), dtype=np.float32)
    w = 4 ** np.arange(K - 1, -1, -1)
    for i, s in enumerate(seqs):
        a = _LUT[np.frombuffer(s.encode("ascii"), dtype=np.uint8)]
        if a.size < K:
            continue
        win = np.lib.stride_tricks.sliding_window_view(a, K)
        ok = (win >= 0).all(1)
        code = (win[ok] * w).sum(1)
        cnt = np.bincount(_MAP[code], minlength=len(_canon)).astype(np.float32)
        X[i] = cnt / max(1.0, cnt.sum()) * 1000
    return X
