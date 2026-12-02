"""Bir dosyanin KALAN kismini N parcaya bolup paralel araliklarla indirir (baglanti basina hiz siniri icin).
Kilit dosyasini taze tutar; bitince parcalari hedefe ekler, boyutu dogrular, .ok yazar, kilidi kaldirir.
Kullanim: seg_fetch.py <birey> <dosya adi> <parca sayisi>
"""
import importlib, os, subprocess, sys, threading, time

sys.path.insert(0, os.path.dirname(__file__))
L = importlib.import_module("03_labels")
from common import EPI


def seg(url, part, start, end):
    """[start, end] araligini part dosyasina indir; kesilirse kaldigi bayttan surdur."""
    need = end - start + 1
    while True:
        have = os.path.getsize(part) if os.path.exists(part) else 0
        if have >= need:
            return
        with open(part, "ab") as f:
            subprocess.run(["curl", "-s", "-f", "--speed-limit", "2000", "--speed-time", "120",
                            "-r", f"{start + have}-{end}", url], stdout=f)
        if (os.path.getsize(part) if os.path.exists(part) else 0) < need:
            time.sleep(10)


if __name__ == "__main__":
    s, fn, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
    url, dest = EPI + f"{s}/{fn}", f"data/bw/{s}/{fn}"
    want = L.expected_size(url)
    lock = dest + ".lock"
    open(lock, "a").close()
    stop = False

    def keepalive():
        while not stop:
            os.utime(lock, None); time.sleep(60)
    threading.Thread(target=keepalive, daemon=True).start()

    meta = dest + ".segs"
    if os.path.exists(meta):                       # yeniden baslatma: ayni bolme
        p0, bounds = eval(open(meta).read())
    else:
        p0 = os.path.getsize(dest) if os.path.exists(dest) else 0
        step = (want - p0) // n
        bounds = [(p0 + i * step, (p0 + (i + 1) * step - 1) if i < n - 1 else want - 1) for i in range(n)]
        open(meta, "w").write(repr((p0, bounds)))
    assert os.path.getsize(dest) == p0, "hedef dosya bolmeden sonra degismis"
    ts = [threading.Thread(target=seg, args=(url, f"{dest}.part{i}", a, b)) for i, (a, b) in enumerate(bounds)]
    [t.start() for t in ts]; [t.join() for t in ts]
    with open(dest, "ab") as out:
        for i, (a, b) in enumerate(bounds):
            with open(f"{dest}.part{i}", "rb") as f:
                data = f.read(b - a + 1)
                assert len(data) == b - a + 1
                out.write(data)
    assert os.path.getsize(dest) == want, (os.path.getsize(dest), want)
    for i in range(n):
        os.remove(f"{dest}.part{i}")
    os.remove(meta)
    open(dest + ".ok", "w").close()
    stop = True
    os.remove(lock)
    print("tamam", fn, want)
