"""Parcali (cok baglantili) indirme. Hat baglanti basina ~0,3 MB/s ile sinirli oldugu icin
dosyanin kalan kismi N araliga bolunur ve paralel indirilir; kesintide her parca kaldigi bayttan surer.
"""
import os, subprocess, threading, time

_SIZES = {}
_SIZES_LOCK = threading.Lock()


def expected_size(url):
    """Kova listesindeki dosya boyutu."""
    with _SIZES_LOCK:                 # is parcaciklari yarim dolmus sozlugu gormesin
        if not _SIZES:
            for line in open("data/bucket_listing.tsv", encoding="utf-8"):
                k, _, n = line.rstrip("\n").partition("\t")
                if k.startswith("samples/"):
                    _SIZES[k] = int(n)
    return _SIZES.get(url.split(".amazonaws.com/")[1])


def _seg(url, part, start, end):
    need = end - start + 1
    while True:
        have = os.path.getsize(part) if os.path.exists(part) else 0
        if have >= need:
            return
        with open(part, "ab") as f:
            subprocess.run(["curl", "-s", "-f", "--speed-limit", "2000", "--speed-time", "120",
                            "-r", f"{start + have}-{end}", url], stdout=f)
        if (os.path.getsize(part) if os.path.exists(part) else 0) < need:
            time.sleep(15)


def seg_download(url, dest, n=5, lock=None):
    """dest'i want boyutuna tamamlar. Yeniden baslatmada ayni bolmeyi (dest.segs) kullanir."""
    want = expected_size(url)
    if want is None:
        raise RuntimeError("boyut bilinmiyor: " + url)
    size = lambda p: os.path.getsize(p) if os.path.exists(p) else 0
    meta = dest + ".segs"
    if size(dest) > want or (os.path.exists(meta) and size(dest) != eval(open(meta).read())[0]):
        for p in [dest, meta] + [f"{dest}.part{i}" for i in range(64)]:   # tutarsiz durum: bastan
            if os.path.exists(p):
                os.remove(p)
    if size(dest) == want:
        return
    if os.path.exists(meta):
        p0, bounds = eval(open(meta).read())
    else:
        p0 = size(dest)
        n = max(1, min(n, (want - p0) // (20 << 20) or 1))            # 20 MB'den kucuk parca acma
        step = (want - p0) // n
        bounds = [(p0 + i * step, (p0 + (i + 1) * step - 1) if i < n - 1 else want - 1) for i in range(n)]
        open(dest, "ab").close()
        open(meta, "w").write(repr((p0, bounds)))
    stop = []
    if lock:
        def keep():
            while not stop:
                try: os.utime(lock, None)
                except OSError: pass
                time.sleep(60)
        threading.Thread(target=keep, daemon=True).start()
    ts = [threading.Thread(target=_seg, args=(url, f"{dest}.part{i}", a, b)) for i, (a, b) in enumerate(bounds)]
    [t.start() for t in ts]; [t.join() for t in ts]
    with open(dest, "ab") as out:
        for i, (a, b) in enumerate(bounds):
            with open(f"{dest}.part{i}", "rb") as f:
                while True:
                    buf = f.read(64 << 20)
                    if not buf:
                        break
                    out.write(buf)
    stop.append(1)
    if size(dest) != want:
        raise RuntimeError(f"boyut tutmuyor: {dest} {size(dest)} != {want}")
    for i in range(len(bounds)):
        os.remove(f"{dest}.part{i}")
    os.remove(meta)
