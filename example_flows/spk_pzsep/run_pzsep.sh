#!/bin/bash
# Soma PZ de um no com o SPK_PZSEP: ./run_pzsep.sh L1521N2647
set -e
OBN=${1:?uso: ./run_pzsep.sh NO}
HID_IN=DATA/CRGBIN1_$OBN.cseis
VERT_IN=DATA/CRGBIN2_$OBN.cseis
for f in "$HID_IN" "$VERT_IN"; do [ -f "$f" ] || { echo "falta $f"; exit 1; }; done
seaseis -D IN=$HID_IN -D IN1=$VERT_IN -D MODE=down -D F=FILTER_$OBN -D OUT=data/CRGBIN_${OBN}_DOWN.cseis -f PZSEP.flow
seaseis -D IN=$HID_IN -D IN1=$VERT_IN -D MODE=up   -D F=FILTER_$OBN -D OUT=data/CRGBIN_${OBN}_UP.cseis   -f PZSEP.flow
seaseis -D IN=$HID_IN -D IN1=$VERT_IN -D MODE=qc   -D F=FILTER_$OBN -D OUT=QC_$OBN.cseis                 -f PZSEP.flow
echo "no $OBN: data/CRGBIN_${OBN}_DOWN.cseis data/CRGBIN_${OBN}_UP.cseis QC_$OBN.cseis"
