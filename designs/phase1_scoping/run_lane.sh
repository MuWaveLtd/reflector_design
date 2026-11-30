#!/bin/bash
cd /d/rd-phase1
export NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_THREADING_LAYER=workqueue
OUT=/d/rd-phase1-out
run() { # type rp dish
  tag="$1_rp$2_D$3"; [ -e $OUT/$tag.done ] && return
  extra=""; [ "$2" != "0" ] && extra="--repoint-max $2"
  /c/Users/gblac/AppData/Local/Programs/Python/Python312/python.exe -m beamdesign --power 150 --freq 5.79GHz --antenna $1 --rectenna-side 1 --distance 10 15 20 25 30 \
    --dish $3 --settings-search global --horn-optimiser cma --workers 1 $extra --out "D:/rd-phase1-out/$tag" > $OUT/$tag.log 2>&1 \
    && date > $OUT/$tag.done || echo fail > $OUT/$tag.fail
}
d=$1
run offset_gregorian 0 $d
run offset_cassegrain 0 $d
run offset_gregorian 0.3 $d
run offset_cassegrain 0.3 $d
date > $OUT/lane_$d.done