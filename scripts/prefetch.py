"""Bos kalan bant genisligini kullanmak icin siradaki bireyin iz dosyalarini onceden indirir.
Kilitli fetch kullanir; surucu ayni dosyaya gelirse bekler, cift yazim olmaz.
Kullanim: prefetch.py <birey> [akis sayisi]
"""
import importlib, os, sys
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(__file__))
L = importlib.import_module("03_labels")
from common import EPI, fiber_tech

if __name__ == "__main__":
    s = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    tech = fiber_tech(s)
    d = f"data/bw/{s}"
    os.makedirs(d, exist_ok=True)
    files = [f"fiberseq.{tech}.all.percent.accessible.bw", f"fiberseq.{tech}.all.fire.coverage.bw",
             "RepeatMasker.hap1.bb", "RepeatMasker.hap2.bb"]
    with ThreadPoolExecutor(n) as ex:
        list(ex.map(lambda fn: L.fetch(EPI + f"{s}/{fn}", f"{d}/{fn}"), files))
    print("on-indirme tamam:", s)
