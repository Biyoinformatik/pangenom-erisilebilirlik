"""Model girdisi pencerelerini haplotip assembly'sinden ceker (referans flanki yok).

Girdi : data/dataset/units.tsv  (uid, sample, contig, center, start, end, kind ...)
Cikti : data/dataset/windows.fa  -> uid : center +/- 1057 bp (2114 bp), haplotip dizisi
        data/dataset/queries.fa  -> yalnizca referans disi birimler: pencerenin merkezi 1000 bp'sinin
                                    ekleme icinde kalan kismi (>= 500 bp ise) - paralog aramasi sorgusu
Pencere contig ucuna tasiyor ya da N iceriyorsa birim atilir (windows_dropped.tsv).
"""
import os, sys, threading
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from common import RemoteFasta, assembly_urls
from seqs import HALF

_local = threading.local()
_fai_owner = {}


def fasta_for(sample, contig):
    """Contig adindan haplotipi bul (PanSN: ornek#hap#contig); her is parcacigi kendi tutamacini kullanir."""
    if not hasattr(_local, "fa"):
        _local.fa = {}
    hap = contig.split("#")[1]
    key = (sample, hap)
    if key not in _local.fa:
        _local.fa[key] = RemoteFasta(assembly_urls()[key])
    fa = _local.fa[key]
    if contig not in fa.fai:      # ad eslesmezse diger haplotipi dene
        other = (sample, "2" if hap == "1" else "1")
        if other not in _local.fa:
            _local.fa[other] = RemoteFasta(assembly_urls()[other])
        fa = _local.fa[other]
    return fa


def one(r):
    try:
        fa = fasta_for(r.sample, r.contig)
        clen = fa.fai[r.contig][0]
        a, b = r.center - HALF, r.center + HALF
        if a < 0 or b > clen:
            return r.uid, None, "contig ucu"
        s = fa.fetch(r.contig, a, b)
        if len(s) != 2 * HALF or "N" in s:
            return r.uid, None, "N ya da kisa"
        return r.uid, s, ""
    except Exception as e:
        return r.uid, None, "HATA " + repr(e)[:120]


if __name__ == "__main__":
    u = pd.read_csv("data/dataset/units.tsv", sep="\t")
    # kalici onbellek: anahtar = birey|contig|merkez (uid'ler her kosuda degisebilir)
    from seqs import read_fasta
    CACHE = "data/dataset/window_cache.fa"
    cache = read_fasta(CACHE) if os.path.exists(CACHE) else {}
    key = {r.uid: f"{r.sample}|{r.contig}|{r.center}" for r in u.itertuples()}
    done = {uid: cache[k] for uid, k in key.items() if k in cache}
    todo = u[~u.uid.isin(done)]
    print(len(u), "birim;", len(done), "onbellekte;", len(todo), "cekilecek", flush=True)
    dropped = []
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 12) as ex, open(CACHE, "a") as fc:
        for i, (uid, s, why) in enumerate(ex.map(one, todo.itertuples())):
            if s is None:
                dropped.append((uid, why))
            else:
                fc.write(f">{key[uid]}\n{s}\n")
                done[uid] = s
            if (i + 1) % 500 == 0:
                print(i + 1, "/", len(todo), "atilan", len(dropped), flush=True)
    with open("data/dataset/windows.fa", "w") as fo:
        for uid in u.uid:
            if uid in done:
                fo.write(f">{uid}\n{done[uid]}\n")
    pd.DataFrame(dropped, columns=["uid", "neden"]).to_csv("data/dataset/windows_dropped.tsv", sep="\t", index=False)
    nq = 0
    with open("data/dataset/queries.fa", "w") as fq:
        for r in u[u.kind == "nonref"].itertuples():
            s = done.get(r.uid)
            if s is None:
                continue
            a = max(r.center - 500, r.start) - (r.center - HALF)
            b = min(r.center + 500, r.end) - (r.center - HALF)
            if b - a >= 500:
                fq.write(f">{r.uid}\n{s[a:b]}\n")
                nq += 1
    print("pencere:", len(done), "sorgu:", nq, "atilan:", len(dropped))
