#!/usr/bin/env bash
# Afis kosusu - hedef: her sey 19:30'da bitmis olsun.
#  1) Hazirlik (HG01258 etiketi gelince): veri seti + pencere + megablast ONBELLEGI isitilir. Skor/analiz yok.
#  2) Kesim: HG01361 etiketi hazir oldugunda ya da en gec 18:40'ta (hangisi once) -> tam hat + motif + afis.
cd "$(dirname "$0")/.."
PY=.venv/Scripts/python
now() { date +%H%M; }
until [ -f data/labels/HG01258.tsv ] || [ "$(now)" -ge 1815 ]; do sleep 30; done
if [ "$(now)" -lt 1815 ]; then
  echo "$(date +%H:%M) hazirlik basladi"
  $PY scripts/04_dataset.py > logs/04_prep.log 2>&1
  $PY scripts/05_windows.py 8 > logs/05_prep.log 2>&1
  $PY scripts/06_paralog.py blast 5 2 > logs/06_prep.log 2>&1
  echo "$(date +%H:%M) hazirlik bitti"
fi
until [ -f data/labels/HG01361.tsv ] || [ "$(now)" -ge 1840 ]; do sleep 30; done
N=$(ls data/labels/*.tsv | wc -l)
echo "KESIM $(date '+%d %H:%M') birey=$N: $(ls data/labels | tr '\n' ' ')" | tee logs/kesim.log
bash scripts/run_all.sh "afis-${N}birey" > logs/run_all_afis.log 2>&1 || { echo "HAT HATASI"; tail -n 5 logs/0*.log; exit 1; }
$PY scripts/11_motifs.py > logs/11.log 2>&1
cp results/kesif_motif.json "results/afis-${N}birey/" 2>/dev/null
$PY scripts/10_poster.py "PİLOT — ${N} birey"
echo "$(date +%H:%M) AFIS_TAMAM"
