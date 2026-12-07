"""Runs one computation for the desktop window: reads {"target": "module:function", "kwargs": {...}} as JSON on
stdin and prints the result as JSON on the last line, after the marker GEOCUSP_RESULT."""
from __future__ import annotations

import importlib
import json
import sys
import traceback

MARKER = "GEOCUSP_RESULT "


def main() -> int:
    try:
        job = json.loads(sys.stdin.read())
        module, name = job["target"].split(":")
        from .tasks import plain

        result = plain(getattr(importlib.import_module(module), name)(**job.get("kwargs", {})))
        payload = {"status": "ok", "result": result}
    except BaseException:
        payload = {"status": "error", "result": traceback.format_exc()}
    sys.stdout.write("\n" + MARKER + json.dumps(payload, default=str) + "\n")
    sys.stdout.flush()
    return 0 if payload["status"] == "ok" else 1


if __name__ == "__main__":
    sys.exit(main())
