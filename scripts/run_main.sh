#!/usr/bin/env bash
# Ana analiz surucusu - bireyler SIRAYLA; her bireyin kendi dosyalari 2-3 akisla iner.
# Her birey icin: hap1 blok -> hap2 blok -> 4 iz dosyasi -> etiket; sonra siradaki birey.
# 10 birey bitince tum analiz ve afis bir kez uretilir. Durdurmak icin: touch data/STOP
cd "$(dirname "$0")/.."
PY=.venv/Scripts/python
mkdir -p logs data/align data/labels
# 01_blocks ornek sirasi: HG002(1) HG01123(2) HG01258(3) HG01358(4) HG01361(5) HG01891(6) HG02071(7) HG02074(8) HG02132(9) HG02135(10) HG02257(11)
i=1
for s in HG01123 HG01358 HG01258 HG01361 HG01891 HG02071 HG02074 HG02132 HG02135 HG02257; do
  i=$((i + 1))
  [ -f data/STOP ] && exit 1
  [ -f "data/labels/$s.tsv" ] && continue
  lim=$i; [ "$s" = "HG01358" ] && lim=4; [ "$s" = "HG01258" ] && lim=4
  echo "$(date '+%d %H:%M') $s: bloklar"
  until [ -f "data/blocks/$s.hap1.tsv.gz" ] && [ -f "data/blocks/$s.hap2.tsv.gz" ]; do
    $PY scripts/01_blocks.py 2 $lim $s >> logs/01_blocks.log 2>&1; sleep 5
  done
  $PY scripts/02_nonref.py >> logs/02.log 2>&1
  echo "$(date '+%d %H:%M') $s: izler ve etiket"
  until [ -f "data/labels/$s.tsv" ]; do
    $PY scripts/03_labels.py 1 $s >> logs/03_main.log 2>&1; sleep 5
    [ -f data/STOP ] && exit 1
  done
  echo "$(date '+%d %H:%M') $s: tamam"
done
bash scripts/run_all.sh ana-10birey && $PY scripts/10_poster.py "PİLOT — 10 birey" && echo ANA_ANALIZ_TAMAM
