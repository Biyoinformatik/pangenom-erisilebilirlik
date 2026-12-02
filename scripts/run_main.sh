#!/usr/bin/env bash
# Ana analiz surucusu: 10 bireyin etiketleri tamamlanana kadar bekler/indirir, sonra tum analizi ve afisi uretir.
cd "$(dirname "$0")/.."
PY=.venv/Scripts/python
N=10
count() { ls data/labels/*.tsv 2>/dev/null | wc -l; }
# onceki etiket isleri (ilk 4 birey) bitene kadar bekle
until [ "$(count)" -ge 4 ]; do sleep 30; done
rm -f data/STOP
while [ "$(count)" -lt $N ]; do
  $PY scripts/02_nonref.py >> logs/02.log 2>&1
  todo=""
  for f in data/nonref/*.hap2.tsv; do
    s=$(basename "$f" .hap2.tsv)
    [ "$s" = "HG002" ] && continue
    [ -f "data/nonref/$s.hap1.tsv" ] && [ ! -f "data/labels/$s.tsv" ] && todo="$todo $s"
  done
  if [ -n "$todo" ]; then $PY scripts/03_labels.py 2 $todo >> logs/03_main.log 2>&1; else sleep 60; fi
  [ -f data/STOP ] && exit 1
done
bash scripts/run_all.sh ana-10birey && $PY scripts/10_poster.py "PİLOT — 10 birey" && echo ANA_ANALIZ_TAMAM
