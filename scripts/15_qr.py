"""Depo adresi icin QR kodu uretir (poster/qr.svg, poster/qr.png). Kullanim: 15_qr.py <url>"""
import sys
import segno

url = sys.argv[1]
q = segno.make(url, error="m")
q.save("poster/qr.svg", scale=10, border=2, dark="#0e3d7e")
q.save("poster/qr.png", scale=20, border=2, dark="#0e3d7e")
open("poster/qr.txt", "w").write(url + "\n")
print("QR:", url, q.designator)
