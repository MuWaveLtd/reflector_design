cd /d/rd-phase1; export NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_THREADING_LAYER=workqueue
O=/d/rd-phase1-out; tag=dmopt_og_D$1
/c/Users/gblac/AppData/Local/Programs/Python/Python312/python.exe -u -m beamdesign --power 150 --freq 5.79GHz --antenna offset_gregorian --rectenna-side 1 --distance 10 15 20 25 30 --dish $1 --settings-search global --horn-type dual_mode --horn-optimiser cma --workers 1 --out D:/rd-phase1-out/$tag > $O/$tag.log 2>&1 && date > $O/$tag.done || date > $O/$tag.fail
