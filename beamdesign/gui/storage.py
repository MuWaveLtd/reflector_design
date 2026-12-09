"""Filesystem helpers shared by GUI services."""

import json
import os


def write_json_atomic(path, obj):
    """Write JSON through <path>.tmp and rename, so readers never see a truncated file."""
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1)
    os.replace(tmp, path)
