"""Ortak yardimcilar: yeniden denemeli uzaktan bigWig/bigBed ve FASTA erisimi."""
import csv, time, urllib.request, zlib, struct, bisect, functools
import numpy as np
import pybigtools

EPI = "https://hprc-epigenome.s3.amazonaws.com/samples/"

def retry(fn, tries=12, wait=5):
    for i in range(tries):
        try:
            return fn()
        except Exception as e:  # ag hatalari
            last = e
            time.sleep(wait * (1 + i))
    raise last

class Track:
    """Uzaktaki bigWig/bigBed; her hata sonrasi yeniden acar."""
    def __init__(self, url):
        self.url, self.h = url, None
    def _open(self):
        if self.h is None:
            self.h = pybigtools.open(self.url)
        return self.h
    def _call(self, name, *a, **k):
        def f():
            try:
                return getattr(self._open(), name)(*a, **k)
            except Exception:
                self.h = None
                raise
        return retry(f)
    def values(self, c, s, e):
        return self._call("values", c, s, e, fillna=None)
    def chroms(self):
        return self._call("chroms")
    def records(self, c, s, e):
        return retry(lambda: list(self._open().records(c, s, e)))

def fiber_tech(sample, listing="data/bucket_listing.tsv"):
    """PacBio varsa PacBio, yoksa ONT."""
    techs = set()
    for line in open(listing, encoding="utf-8"):
        k = line.split("\t")[0]
        if k.startswith(f"samples/{sample}/fiberseq.") and k.endswith("all.fire.coverage.bw"):
            techs.add(k.split(".")[1])
    return "PacBio" if "PacBio" in techs else ("ONT" if techs else None)

def http_range(url, a, b):
    req = urllib.request.Request(url, headers={"Range": f"bytes={a}-{b}"})
    return retry(lambda: urllib.request.urlopen(req, timeout=60).read())

class RemoteFasta:
    """bgzip'li uzaktaki FASTA'dan .fai + .gzi ile bolge okur."""
    def __init__(self, url):
        self.url = url
        fai = retry(lambda: urllib.request.urlopen(url + ".fai", timeout=60).read()).decode()
        self.fai = {}
        for l in fai.splitlines():
            n, ln, off, lb, lw = l.split("\t")
            self.fai[n] = (int(ln), int(off), int(lb), int(lw))
        gzi = retry(lambda: urllib.request.urlopen(url + ".gzi", timeout=60).read())
        n = struct.unpack("<Q", gzi[:8])[0]
        arr = struct.unpack(f"<{2*n}Q", gzi[8:8 + 16 * n])
        self.c = [0] + list(arr[0::2])   # sikistirilmis ofset
        self.u = [0] + list(arr[1::2])   # acik ofset
    def fetch(self, name, s, e):
        ln, off, lb, lw = self.fai[name]
        s, e = max(0, s), min(ln, e)
        u0 = off + (s // lb) * lw + s % lb
        u1 = off + ((e - 1) // lb) * lw + (e - 1) % lb + 1
        i = bisect.bisect_right(self.u, u0) - 1
        j = bisect.bisect_right(self.u, u1 - 1) - 1
        cend = (self.c[j + 1] if j + 1 < len(self.c) else self.c[j]) + 70000
        raw = http_range(self.url, self.c[i], cend)
        out, pos = bytearray(), 0
        need = u1 - self.u[i]
        while len(out) < need and pos < len(raw):
            d = zlib.decompressobj(31)
            out += d.decompress(raw[pos:])
            if not d.eof:
                break
            pos = len(raw) - len(d.unused_data)
        seq = bytes(out[u0 - self.u[i]: u1 - self.u[i]]).replace(b"\n", b"")
        return seq.decode().upper()

@functools.lru_cache(None)
def assembly_urls():
    d = {}
    for r in csv.DictReader(open("data/asm_index.csv", encoding="utf-8")):
        d[(r["sample_id"], r["haplotype"])] = r["assembly"].replace("s3://human-pangenomics/", "https://human-pangenomics.s3.amazonaws.com/")
    return d
