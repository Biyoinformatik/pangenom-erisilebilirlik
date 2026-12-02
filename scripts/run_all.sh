#!/usr/bin/env bash
# Etiketlerden afis sekillerine: data/labels/*.tsv hazir olan bireylerle tum analizi yeniden uretir.
# Kullanim: bash scripts/run_all.sh [cikti-eki]   (ornek: ara-4birey)
set -e
cd "$(dirname "$0")/.."
PY=.venv/Scripts/python
$PY scripts/04_dataset.py   > logs/04.log
$PY scripts/05_windows.py 8 > logs/05.log
$PY scripts/06_paralog.py blast 5 2 > logs/06_blast.log
$PY scripts/06_paralog.py parse > logs/06_parse.log
$PY scripts/08_score.py     > logs/08.log 2>&1
$PY scripts/09_analysis.py  > logs/09.log 2>&1
$PY scripts/13_posthoc.py   > logs/13.log 2>&1
$PY scripts/12_robustness.py > logs/12.log 2>&1 || true
if [ -n "$1" ]; then
  mkdir -p "results/$1"
  cp -r results/*.json results/*.png results/tables "results/$1/"
fi
echo TAMAM
