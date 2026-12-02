"""HPRC epigenom kovasinin tam dosya listesini cikarir (yalnizca meta veri)."""
import sys, urllib.request, urllib.parse, xml.etree.ElementTree as ET

BASE = "https://hprc-epigenome.s3.amazonaws.com/"
NS = "{http://s3.amazonaws.com/doc/2006-03-01/}"

def main(out, prefix=""):
    token, n = None, 0
    with open(out, "w", encoding="utf-8") as fh:
        while True:
            q = {"list-type": "2", "prefix": prefix}
            if token:
                q["continuation-token"] = token
            with urllib.request.urlopen(BASE + "?" + urllib.parse.urlencode(q)) as r:
                root = ET.fromstring(r.read())
            for c in root.iter(NS + "Contents"):
                fh.write(f"{c.find(NS+'Key').text}\t{c.find(NS+'Size').text}\n")
                n += 1
            token = root.findtext(NS + "NextContinuationToken")
            if not token:
                break
    print(n, "nesne")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "")
