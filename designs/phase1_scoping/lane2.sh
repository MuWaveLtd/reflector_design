cd /d/rd-phase1; export NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_THREADING_LAYER=workqueue
O=/d/rd-phase1-out; tag=$7
/c/Users/gblac/AppData/Local/Programs/Python/Python312/python.exe -u $O/dm_run2.py "$@" > $O/$tag.log 2>&1 && date > $O/$tag.done || date > $O/$tag.fail
