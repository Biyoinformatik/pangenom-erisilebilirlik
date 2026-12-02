"""Her haplotip icin hap->hg38 hizalama bloklarinin koordinatlarini cikarir.

Girdi: s3://hprc-epigenome/samples/<S>/hap{1,2}_vs_hg38.gz (WashU genomealign).
Dosya akis halinde okunur (diske yazilmaz); dizi sutunlari atilir.
Cikti: data/blocks/<S>.hap<h>.tsv.gz  (hg38chr, s, e, contig, qs, qe, strand)
"""
import gzip, os, re, sys, time, urllib.request
from multiprocessing import Pool

BASE = "https://hprc-epigenome.s3.amazonaws.com/samples/"
HEAD = re.compile(r'chr:"([^"]+)",start:(\d+),stop:(\d+),strand:"(.)"')

def samples():
    pac, ont = set(), set()
    for line in open("data/bucket_listing.tsv", encoding="utf-8"):
        k = line.split("\t")[0]
        if k.endswith("all.fire.coverage.bw"):
            s = k.split("/")[1]
            (pac if ".PacBio." in k else ont).add(s)
    return sorted(pac) + sorted(ont - pac)

def run(job):
    s, h = job
    out = f"data/blocks/{s}.hap{h}.tsv.gz"
    if os.path.exists(out):
        return out, "var"
    local = f"data/align/{s}.hap{h}_vs_hg38.gz"
    err = None
    for attempt in range(3000):  # ag koparsa kaldigi yerden dener
        err = _once(s, h, out, local)
        if not isinstance(err, str):
            return out, err
        time.sleep(30)
    return out, err

def _once(s, h, out, local):
    try:
        if not os.path.exists(local + ".done"):   # kaldigi yerden devam eden indirme
            import subprocess
            r = subprocess.run(["curl", "-s", "-f", "-C", "-", "--retry", "5", "--speed-limit", "2000", "--speed-time", "120", "-o", local,
                                BASE + f"{s}/hap{h}_vs_hg38.gz"])
            if r.returncode != 0:
                return "HATA curl %d" % r.returncode
            open(local + ".done", "w").close()
        src = open(local, "rb")
        n = 0
        with gzip.GzipFile(fileobj=src) as gz, gzip.open(out + ".tmp", "wt") as fo:
            for raw in gz:
                a = raw[:400].split(b"\t", 3)
                m = HEAD.search(a[3].decode("ascii", "replace"))
                fo.write(f"{a[0].decode()}\t{a[1].decode()}\t{a[2].decode()}\t{m.group(1)}\t{m.group(2)}\t{m.group(3)}\t{m.group(4)}\n")
                n += 1
        os.replace(out + ".tmp", out)
        src.close()
        for f in (local, local + ".done"):   # disk icin ham hizalamayi sil
            try: os.remove(f)
            except OSError: pass
        return n
    except Exception as e:  # ag kopmasi vb.; yeniden calistirilinca tamamlanir
        if os.path.exists(local + ".done"):      # indirme "tamam" ama okunamadi: bozuk arsiv, bastan indir
            for f in (local + ".done", local):
                try: os.remove(f)
                except OSError: pass
        return "HATA " + repr(e)[:200]

if __name__ == "__main__":
    os.makedirs("data/blocks", exist_ok=True)
    lim = int(sys.argv[2]) if len(sys.argv) > 2 else None   # pilot: ilk N birey
    only = sys.argv[3] if len(sys.argv) > 3 else None          # yalnizca bu birey
    jobs = [(s, h) for s in samples()[:lim] for h in (1, 2) if only in (None, s)]
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as p:
        for r in p.imap(run, jobs):
            print(*r, flush=True)
