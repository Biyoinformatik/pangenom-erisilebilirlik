"""Birey basina: Fiber-seq izlerini indir, referans disi eklemeler ve referans ici
kontrol araliklari icin erisilebilirlik istatistiklerini ve TE anotasyonunu cikar, izleri sil.

Bu betik yalnizca ham istatistik uretir; acik/kapali esikleri 04_dataset.py'de uygulanir.
Cikti: data/labels/<S>.tsv
"""
import os, subprocess, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd
import pybigtools

sys.path.insert(0, os.path.dirname(__file__))
from common import EPI, fiber_tech

SEED = 20261201
CTRL_PER_INS = 3      # ekleme basina referans ici kontrol araligi
FLANK = 5000          # derinlik tahmini icin komsuluk


_SIZES = {}


def expected_size(url):
    """Kova listesindeki dosya boyutu (bozuk ya da yarim indirmeyi yakalamak icin)."""
    if not _SIZES:
        for line in open("data/bucket_listing.tsv", encoding="utf-8"):
            k, _, n = line.rstrip("\n").partition("\t")
            if k.startswith("samples/"):
                _SIZES[k] = int(n)
    return _SIZES.get(url.split(".amazonaws.com/")[1])


def fetch(url, dest):
    """Kilitli indirme: ayni dosyaya iki surec ayni anda yazamaz (on-indirme ile surucu cakismasin)."""
    lock = dest + ".lock"
    while True:
        try:
            os.close(os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY))
            break
        except FileExistsError:
            newest = max(os.path.getmtime(p) for p in (lock, dest) if os.path.exists(p)) if os.path.exists(lock) else 0
            if time.time() - newest > 600:          # 10 dk'dir yazilmiyor: eski kilit
                try: os.remove(lock)
                except OSError: pass
            else:
                time.sleep(15)
    try:
        return _fetch(url, dest)
    finally:
        try: os.remove(lock)
        except OSError: pass


def _fetch(url, dest):
    want = expected_size(url)
    size = lambda: os.path.getsize(dest) if os.path.exists(dest) else -1
    if os.path.exists(dest + ".ok") and want in (None, size()):
        return
    if want is not None:                         # parcali, cok baglantili indirme (dl.py)
        from dl import seg_download
        seg_download(url, dest, n=4, lock=dest + ".lock")
        open(dest + ".ok", "w").close()
        return
    for _ in range(3000):   # uzun ag kesintilerine dayanir (~1 gun)
        if want is not None and size() > want:
            os.remove(dest)                      # beklenenden buyuk = bozuk; bastan indir
        if want is None or size() != want:
            r = subprocess.run(["curl", "-s", "-f", "-C", "-", "--retry", "5", "--speed-limit", "2000",
                                "--speed-time", "120", "-o", dest, url])
            if want is None and r.returncode != 0:
                time.sleep(30); continue
        if want is None or size() == want:
            open(dest + ".ok", "w").close()
            return
        time.sleep(30)
    raise RuntimeError("indirilemedi: " + url)


def stats(fc, pa, contig, s, e, clen):
    """[s,e) icinde en yuksek FIRE kapsami, o noktadaki % erisilebilirlik, merkez, derinlik."""
    a = max(0, s - FLANK); b = min(clen, e + FLANK)
    f = np.nan_to_num(fc.values(contig, a, b, fillna=None))
    p = np.nan_to_num(pa.values(contig, a, b, fillna=None))
    fi, pi = f[s - a: e - a], p[s - a: e - a]
    if fi.size == 0:
        return None
    m = fi.max()
    if m > 0:
        top = np.flatnonzero(fi == m)
        # en yuksek % erisilebilirlige sahip plato noktalarinin ortasi
        best = top[pi[top] == pi[top].max()]
        c = int(best[len(best) // 2])
    else:
        c = fi.size // 2
    ok = p > 0
    dep = f[ok] / p[ok] * 100 if ok.any() else np.array([])
    dloc = fi[c] / pi[c] * 100 if pi[c] > 0 else np.nan
    return dict(max_fire=float(m), pct_at_max=float(pi[c]), center=s + c,
                depth_center=float(dloc), depth_est=float(np.median(dep)) if dep.size else np.nan,
                frac_fire_pos=float((fi > 0).mean()))


def te_annot(bb, contig, s, e):
    """Aralikla en cok ortusen RepeatMasker kaydi + TE kapsama orani."""
    best, cov = None, 0
    tot = 0
    for r in bb.records(contig, s, e):
        ov = min(e, r[1]) - max(s, r[0])
        if ov <= 0:
            continue
        tot += ov
        if ov > cov:
            best, cov = r, ov
    if best is None:
        return dict(rep_name="none", rep_class="none", rep_family="none", rep_div=np.nan, rep_frac=0.0)
    return dict(rep_name=best[2], rep_class=best[10], rep_family=best[11],
                rep_div=float(best[6]) / 10, rep_frac=min(1.0, tot / (e - s)))


def run(sample):
    out = f"data/labels/{sample}.tsv"
    if os.path.exists(out):
        return sample, "var"
    for h in (1, 2):
        if not os.path.exists(f"data/nonref/{sample}.hap{h}.tsv"):
            return sample, "nonref yok"
    tech = fiber_tech(sample)
    d = f"data/bw/{sample}"
    os.makedirs(d, exist_ok=True)
    files = {"fc": f"fiberseq.{tech}.all.fire.coverage.bw", "pa": f"fiberseq.{tech}.all.percent.accessible.bw",
             "rm1": "RepeatMasker.hap1.bb", "rm2": "RepeatMasker.hap2.bb"}
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(3) as ex:      # bireyin kendi dosyalari: en cok 3 akis
        list(ex.map(lambda fn: fetch(EPI + f"{sample}/{fn}", f"{d}/{fn}"), files.values()))
    fc = pybigtools.open(f"{d}/{files['fc']}"); pa = pybigtools.open(f"{d}/{files['pa']}")
    chroms = fc.chroms()
    rng = np.random.default_rng([SEED, int(sample.replace("HG", "").replace("NA", ""))])
    rows = []
    tracks, rmsk = {}, {}
    for h in (1, 2):
        bb = pybigtools.open(f"{d}/{files['rm%d' % h]}")
        ins = pd.read_csv(f"data/nonref/{sample}.hap{h}.tsv", sep="\t")
        blocks = pd.read_csv(f"data/blocks/{sample}.hap{h}.tsv.gz", sep="\t", header=None,
                             names="rc rs re qc qs qe st".split())
        blocks = blocks[~blocks.rc.str.contains("_")]
        blocks = blocks[(blocks.qe - blocks.qs) >= 60_000].reset_index(drop=True)
        w = (blocks.qe - blocks.qs).to_numpy(float); w /= w.sum()
        cand = [("nonref", r.contig, r.start, r.end, r.hg38_chr, r.hg38_pos) for r in ins.itertuples()]
        for r in ins.itertuples():      # uzunluk eslesmeli referans ici kontroller
            for bi in rng.choice(len(blocks), CTRL_PER_INS, p=w):
                bl = blocks.iloc[bi]
                s = int(rng.integers(bl.qs + 2000, bl.qe - 2000 - r.length))
                frac = (s - bl.qs) / (bl.qe - bl.qs)
                hp = int(bl.rs + frac * (bl.re - bl.rs)) if bl.st == "+" else int(bl.re - frac * (bl.re - bl.rs))
                cand.append(("refin", bl.qc, s, s + r.length, bl.rc, hp))
        for kind, contig, s, e, rc, rp in cand:
            if contig not in chroms:
                continue
            st = stats(fc, pa, contig, s, e, chroms[contig])
            if st is None:
                continue
            st.update(te_annot(bb, contig, s, e))
            # ornek lokus sekli icin: acik gorunen uzun eklemelerin iz kesitini sakla (izler silinmeden once)
            if kind == "nonref" and e - s >= 1057 and st["pct_at_max"] >= 25 and st["max_fire"] >= 3 and len(tracks) < 3000:
                a, b = max(0, s - FLANK), min(chroms[contig], e + FLANK)
                key = f"{contig}:{s}-{e}"
                tracks[key + "|fire"] = np.nan_to_num(fc.values(contig, a, b, fillna=None)).astype(np.float32)
                tracks[key + "|pct"] = np.nan_to_num(pa.values(contig, a, b, fillna=None)).astype(np.float32)
                tracks[key + "|a"] = np.array([a])
                rmsk[key] = [(int(x[0]), int(x[1]), str(x[2]), str(x[10])) for x in bb.records(contig, a, b)]
            st.update(sample=sample, hap=h, tech=tech, kind=kind, contig=contig, start=s, end=e,
                      length=e - s, hg38_chr=rc, hg38_pos=rp)
            rows.append(st)
    os.makedirs("data/tracks", exist_ok=True)
    np.savez_compressed(f"data/tracks/{sample}.npz", **tracks)
    import json
    json.dump(rmsk, open(f"data/tracks/{sample}.rmsk.json", "w"))
    pd.DataFrame(rows).to_csv(out + ".tmp", sep="\t", index=False)
    os.replace(out + ".tmp", out)
    for fn in files.values():       # disk icin izleri sil
        for suf in ("", ".ok"):
            try: os.remove(f"{d}/{fn}{suf}")
            except OSError: pass
    return sample, len(rows)


if __name__ == "__main__":
    os.makedirs("data/labels", exist_ok=True)
    todo = sys.argv[2:]
    with Pool(int(sys.argv[1])) as p:
        for r in p.imap(run, todo):
            print(*r, flush=True)
