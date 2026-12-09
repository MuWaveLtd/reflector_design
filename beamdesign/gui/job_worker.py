"""Child-process entry points for GUI background jobs."""

import multiprocessing as mp
import os
import shutil
import threading
import time
import traceback

from beamdesign import margins, pypo_link

from .storage import write_json_atomic

IN_PLACE = dict(pypo="PyPO check", margins="margins analysis")
AUTO_PYPO_S = 600


def _cancel_watch(ev):
    """Child-side cancel (Windows has no process groups): stop the worker pool, then exit."""
    ev.wait()
    for child in mp.active_children():
        try:
            child.terminate()
        except Exception:
            pass
    os._exit(3)


def run_job(kind, payload, out_dir, label, q, cancel_ev=None):
    """Run one GUI job in a child process and report progress through its queue."""
    if hasattr(os, "setsid"):
        try:
            os.setsid()
        except OSError:
            pass
    if cancel_ev is not None:
        threading.Thread(target=_cancel_watch, args=(cancel_ev,), daemon=True).start()
    tmp = out_dir + ".tmp"
    try:
        log = lambda message: q.put(("log", message))
        if kind == "pypo":
            pypo_link.run(out_dir, log=log)
            q.put(("done", out_dir))
            return
        if kind == "margins":
            args = payload["args"]
            result = margins.analyse(out_dir, args["delta_db"], args["mdeg"], args["sub_mm"], args["n_dir"],
                                     args["settings"], log=log)
            margins.write(result, out_dir)
            log("margins written (%.0f s)" % result["elapsed_s"])
            q.put(("done", out_dir))
            return
        from beamdesign import Spec, design, evaluate_existing, write
        if kind == "run":
            result = design(Spec(**payload["spec"]), verbose=False, log=log)
        else:
            result = evaluate_existing(payload["design"], payload.get("overrides"), log=log)
        write(result, tmp)
        write_json_atomic(os.path.join(tmp, "gui_meta.json"), dict(
            label=label, created=time.time(), kind=kind, source=payload.get("source_id"), note=payload.get("note", "")))
        os.replace(tmp, out_dir)
        q.put(("done", out_dir))
    except Exception as exc:
        shutil.rmtree(tmp, ignore_errors=True)
        q.put(("log", traceback.format_exc(limit=3)))
        q.put(("error", "%s: %s" % (type(exc).__name__, exc)))
