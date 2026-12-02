#!/usr/bin/env bash
# Bloklari hazir olan bireyler icin 02 + 03 adimlarini surekli calistirir.
cd "$(dirname "$0")/.."
for i in $(seq 1 400); do
  .venv/Scripts/python scripts/02_nonref.py
  todo=""
  for f in data/nonref/*.hap2.tsv; do
    s=$(basename "$f" .hap2.tsv)
    [ "$s" = "HG002" ] && continue
    [ -f "data/nonref/$s.hap1.tsv" ] && [ ! -f "data/labels/$s.tsv" ] && todo="$todo $s"
  done
  if [ -n "$todo" ]; then .venv/Scripts/python scripts/03_labels.py 3 $todo; else sleep 60; fi
  [ -f data/STOP ] && break
done
