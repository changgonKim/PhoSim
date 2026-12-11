#!/usr/bin/env bash
set -u
P=/home/irlab/Desktop/changgon/phosim/pipeline; cd $P
PY=/home/irlab/.pyenv/versions/phosim/bin/python
FP="$PY field_pass.py --pix 0.193671875 --npix 1024 --command command/CK_messier_3mirror_6thorder --recentre 5"
$PY -c "import json; d=json.load(open('fields/A600.json')); json.dump({k:[v['a'],v['b']] for k,v in d.items()}, open('fields/shifts_A600_final.json','w'), indent=1)"
mv fields/Cp600.json fields/Cp600_Bfailed.json 2>/dev/null; mv fields/Cm600.json fields/Cm600_Bfailed.json 2>/dev/null
echo "== C+ (A setup) $(date +%T)"; $FP --shifts fields/shifts_A600_final.json --out fields/CpA600.json --name CpA --c 0.00956
echo "== C- (A setup) $(date +%T)"; $FP --shifts fields/shifts_A600_final.json --out fields/CmA600.json --name CmA --c -0.00956
echo "== done $(date +%T)"
