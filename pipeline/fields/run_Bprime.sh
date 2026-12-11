#!/usr/bin/env bash
set -u
P=/home/irlab/Desktop/changgon/phosim/pipeline; cd $P
PY=/home/irlab/.pyenv/versions/phosim/bin/python
echo "== B' $(date +%T)"
$PY field_pass.py --pix 0.193671875 --npix 1024 --recentre 5 --shifts fields/shifts_A600_final.json --out fields/Bp600.json --name Bp \
    --command $P/commands/CK_messier_3mirror_6thorder_Bprime_rescaled --radii 260.2231 92.3970 188.8015 100
echo "== done $(date +%T)"
