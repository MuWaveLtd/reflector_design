cd /d/rd-phase1
export NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_THREADING_LAYER=workqueue
O=/d/rd-phase1-out
/c/Users/gblac/AppData/Local/Programs/Python/Python312/python.exe -u $O/dm_run.py $1 > $O/dm_og_D$1.log 2>&1 && date > $O/dm_og_D$1.done || date > $O/dm_og_D$1.fail
