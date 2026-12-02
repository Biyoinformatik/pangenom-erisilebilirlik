"""Paralog aramasi: her referans disi sorguyu GRCh38 birincil montajina megablast ile hizalar,
benzerlik katmanini ve en yakin paralogun GM12878 ATAC etiketini cikarir.

On kayit kurallari:
  ozdeslik  = eslesen baz / sorgu uzunlugu  (ayni kromozom+yon uzerinde zincirlenmis HSP'ler)
  hit       = sorgunun >= %80'i hizalanmis zincir
  katman    = A: hit yok ya da ozdeslik < 0.80 | B: 0.80-0.95 (sinirlar dahil) | C: > 0.95
  coklu hit = en yuksek ozdeslik; hit sayisi (>= %80 ozdeslik, >= %50 kapsama HSP'ler) ortak degisken
Cikti: data/dataset/paralog.tsv, data/dataset/paralog_windows.fa (paralogun hg38 penceresi)
Kullanim: 06_paralog.py blast <surec> <is parcacigi>   |   06_paralog.py parse
"""
import glob, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from seqs import read_fasta, HALF

BLASTN = os.path.abspath("tools/ncbi-blast-2.17.0+/bin/blastn.exe")
FMT = "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore nident qlen sstrand"
COLS = FMT.split()[1:]
CHUNK = 20
D = "data/dataset/blast"


def md5(x):
    import hashlib
    return hashlib.md5(x.encode()).hexdigest()


def run_chunk(args):
    path, threads = args
    out = path.replace(".fa", ".tsv")
    if os.path.exists(out):
        return out
    subprocess.run([BLASTN, "-task", "megablast", "-db", "data/ref/hg38", "-query", path,
                    "-evalue", "1e-10", "-max_hsps", "10", "-num_threads", str(threads),
                    "-outfmt", FMT, "-out", out + ".tmp"], check=True)
    os.replace(out + ".tmp", out)
    return out


def blast(nproc, threads):
    os.makedirs(D, exist_ok=True)
    q = read_fasta("data/dataset/queries.fa")
    keep = set(pd.read_csv("data/dataset/units.tsv", sep="\t").query("in_blast == 1").uid)
    # sorgular dizi ozetiyle (md5) adlandirilir: birey eklenince onceki aramalar yeniden kullanilir
    seqs = {md5(q[k]): q[k] for k in q if k in keep}
    have = set()
    for f in glob.glob(f"{D}/q*.fa"):
        have |= set(read_fasta(f))
    names = sorted(k for k in seqs if k not in have)
    paths = [f for f in sorted(glob.glob(f"{D}/q*.fa")) if not os.path.exists(f.replace(".fa", ".tsv"))]
    for i in range(0, len(names), CHUNK):
        part = names[i:i + CHUNK]
        p = f"{D}/q{md5(''.join(part))[:12]}.fa"
        with open(p, "w") as f:
            for k in part:
                f.write(">" + k + "\n" + seqs[k] + "\n")
        paths.append(p)
    print(len(names), "sorgu,", len(paths), "parca", flush=True)
    with ThreadPoolExecutor(nproc) as ex:
        for i, o in enumerate(ex.map(run_chunk, [(p, threads) for p in paths])):
            print(i + 1, "/", len(paths), o, flush=True)


def best_chain(h, qlen):
    """Ayni kromozom+yon ve yakin konumdaki HSP'leri sorguda cakismayacak sekilde birlestir."""
    best = None
    for (chrom, strand), g in h.groupby(["sseqid", "sstrand"], sort=False):
        g = g.sort_values("bitscore", ascending=False)
        used = np.zeros(len(g), bool)
        arr = g[["qstart", "qend", "smin", "smax", "nident", "length"]].to_numpy()
        for i in range(len(g)):
            if used[i]:
                continue
            chain = [i]; used[i] = True
            lo, hi = arr[i, 2], arr[i, 3]
            for j in range(i + 1, len(g)):
                if used[j]:
                    continue
                if arr[j, 2] > hi + 2 * qlen or arr[j, 3] < lo - 2 * qlen:
                    continue
                if any(min(arr[j, 1], arr[k, 1]) - max(arr[j, 0], arr[k, 0]) > 20 for k in chain):
                    continue
                chain.append(j); used[j] = True
                lo, hi = min(lo, arr[j, 2]), max(hi, arr[j, 3])
            nid = arr[chain, 4].sum()
            cov = (arr[chain, 1] - arr[chain, 0] + 1).sum() / qlen
            cand = (min(1.0, nid / qlen), min(1.0, cov), chrom, strand, int(lo), int(hi), g.iloc[chain])
            if best is None or cand[0] > best[0]:
                best = cand
    return best


def parse():
    import pyfaidx
    fa = pyfaidx.Faidx("data/ref/hg38.primary.fa")
    u = pd.read_csv("data/dataset/units.tsv", sep="\t").set_index("uid")
    q = read_fasta("data/dataset/queries.fa")
    pk = pd.read_csv("data/encode/GM12878_ATAC_ENCFF748UZH.bed.gz", sep="\t", header=None).iloc[:, [0, 1, 2, 6]]
    pk.columns = ["chr", "s", "e", "signal"]
    peaks = {c: g.sort_values("s")[["s", "e", "signal"]].to_numpy() for c, g in pk.groupby("chr")}
    pmaxlen = int((pk.e - pk.s).max())

    def atac(c, a, b):
        p = peaks.get(c)
        if p is None:
            return 0, 0.0
        i = np.searchsorted(p[:, 0], a - pmaxlen); j = np.searchsorted(p[:, 0], b)
        sub = p[i:j]; sub = sub[(sub[:, 1] > a) & (sub[:, 0] < b)]
        return (1, float(sub[:, 2].max())) if len(sub) else (0, 0.0)

    files = sorted(glob.glob(f"{D}/q*.tsv"))
    done_q = set()
    for p in sorted(glob.glob(f"{D}/q*.fa")):
        if os.path.exists(p.replace(".fa", ".tsv")):
            done_q |= set(read_fasta(p))
    hits = pd.concat([pd.read_csv(f, sep="\t", header=None, names=COLS) for f in files if os.path.getsize(f) > 0])
    hits["smin"] = hits[["sstart", "send"]].min(axis=1); hits["smax"] = hits[["sstart", "send"]].max(axis=1)
    hits = hits[~hits.sseqid.str.contains("_")]
    grp = dict(tuple(hits.groupby("qseqid", sort=False)))
    rows = []
    with open("data/dataset/paralog_windows.fa", "w") as fo:
        for uid in sorted(k for k in q if k in u.index and md5(q[k]) in done_q):
            qlen = len(q[uid]); r = u.loc[uid]
            h = grp.get(md5(q[uid]))
            row = dict(uid=uid, qlen=qlen, identity=0.0, cov=0.0, n_hits=0, par_chr="", par_s=-1, par_e=-1,
                       par_strand="", par_center=-1, par_atac=-1, par_signal=np.nan, self_site=0)
            if h is not None:
                cov_h = (h.qend - h.qstart + 1) / qlen
                row["n_hits"] = int(((h.nident / (h.qend - h.qstart + 1) >= 0.8) & (cov_h >= 0.5)).sum())
                b = best_chain(h, qlen)
                idn, cov, chrom, strand, lo, hi, ch = b
                row.update(identity=float(idn), cov=float(cov), par_chr=chrom, par_s=lo, par_e=hi, par_strand=strand)
                # sorgu merkezinin (pencere merkezi) paralogdaki karsiligi
                qa = max(r.center - 500, r.start); qc = int(r.center - qa) + 1
                k = ch.iloc[int(np.argmin(np.minimum(abs(ch.qstart - qc), abs(ch.qend - qc)) *
                                           ~((ch.qstart <= qc) & (ch.qend >= qc))))]
                off = min(max(qc, k.qstart), k.qend) - k.qstart
                pc = int(k.sstart + off) if k.sstrand == "plus" else int(k.sstart - off)
                row["par_center"] = pc
                row["par_atac"], row["par_signal"] = atac(chrom, lo, hi)
                # ekleme noktasinin hemen yani mi? (tandem kopya; bilgi amacli)
                row["self_site"] = int(chrom == r.hg38_chr and abs(pc - r.hg38_pos) < 10000)
                if cov >= 0.8 and pc - HALF > 0 and pc + HALF < fa.index[chrom].rlen:
                    s = str(fa.fetch(chrom, pc - HALF + 1, pc + HALF)).upper()
                    if "N" not in s:
                        fo.write(f">{uid}\n{s}\n")
            hit = row["cov"] >= 0.8
            row["stratum"] = "C" if hit and row["identity"] > 0.95 else ("B" if hit and row["identity"] >= 0.80 else "A")
            rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv("data/dataset/paralog.tsv", sep="\t", index=False)
    print(len(out), "sorgu islendi")


if __name__ == "__main__":
    if sys.argv[1] == "blast":
        blast(int(sys.argv[2]), int(sys.argv[3]))
    else:
        parse()
