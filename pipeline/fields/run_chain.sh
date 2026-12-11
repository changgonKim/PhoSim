#!/usr/bin/env bash
# 600 nm per-field chain: A -> B0 -> B -> C+ -> C-  (sequential; each raytrace uses all cores)
set -u
P=/home/irlab/Desktop/changgon/phosim/pipeline; cd $P
PY=/home/irlab/.pyenv/versions/phosim/bin/python
CMD=command/CK_messier_3mirror_6thorder
FP="$PY field_pass.py --pix 0.193671875 --npix 1024 --command $CMD --recentre 5"
mk_shifts() { $PY -c "import json,sys; d=json.load(open(sys.argv[1])); json.dump({k:[v['a'],v['b']] for k,v in d.items() if not v['empty']}, open(sys.argv[2],'w'), indent=1)" "$1" "$2"; }
echo "== A  $(date +%T)";  $FP --shifts fields/shifts_600.json --out fields/A600.json --name A
mk_shifts fields/A600.json fields/shifts_A600_final.json
echo "== B0 $(date +%T)";  $FP --shifts fields/shifts_A600_final.json --out fields/B0600.json --name B0 --det 100
echo "== B  $(date +%T)";  $FP --shifts fields/shifts_A600_final.json --out fields/B600.json --name B --radii 260.2231 92.3970 188.8015 100
mk_shifts fields/B600.json fields/shifts_B600_final.json
echo "== C+ $(date +%T)";  $FP --shifts fields/shifts_B600_final.json --out fields/Cp600.json --name Cp --radii 260.2231 92.3970 188.8015 100 --c 0.00956
echo "== C- $(date +%T)";  $FP --shifts fields/shifts_B600_final.json --out fields/Cm600.json --name Cm --radii 260.2231 92.3970 188.8015 100 --c -0.00956
echo "== done $(date +%T)"
