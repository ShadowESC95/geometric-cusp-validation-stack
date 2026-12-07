"""Running work off the window's thread.

Mode "process": a computation, given as "module:function", run by `python -m geocusp.studio.worker` in its own process
group, so that Cancel really stops it (whatever started the window). Arguments and results travel as JSON. Mode
"thread": a callable that takes a `cancel` event; used for renders, whose external programs are stopped through it.
"""
from __future__ import annotations

import itertools
import json
import os
import queue
import signal
import subprocess
import sys
import threading
import time
import traceback
from pathlib import Path

from .worker import MARKER


def _worker_env() -> dict:
    env = dict(os.environ)
    src = str(Path(__file__).resolve().parents[2])
    env["PYTHONPATH"] = src + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    return env


class Job:
    def __init__(self, jid, label, mode, owner, on_done, on_error):
        self.id, self.label, self.mode, self.owner = jid, label, mode, owner
        self.on_done, self.on_error = on_done, on_error
        self.started = time.time()
        self.process = self.thread = None
        self.output = []
        self.cancel_event = threading.Event()
        self.queue = queue.Queue()
        self.state = "running"


class JobRunner:
    def __init__(self, root, on_change=None, poll_ms: int = 120):
        self.root, self.on_change, self.poll_ms = root, on_change, poll_ms
        self.jobs = {}
        self._ids = itertools.count(1)
        self._polling = False

    def submit(self, label: str, target, kwargs: dict | None = None, on_done=None, on_error=None,
               mode: str = "process", owner=None) -> int:
        job = Job(next(self._ids), label, mode, owner, on_done, on_error)
        kwargs = dict(kwargs or {})
        if mode == "process":
            job.process = subprocess.Popen([sys.executable, "-m", "geocusp.studio.worker"], stdin=subprocess.PIPE,
                                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                           errors="replace", start_new_session=True, env=_worker_env())
            job.process.stdin.write(json.dumps({"target": target, "kwargs": kwargs}))
            job.process.stdin.close()
            job.thread = threading.Thread(target=lambda: job.output.extend(job.process.stdout), daemon=True)
            job.thread.start()
        else:
            def work():
                try:
                    job.queue.put(("ok", target(cancel=job.cancel_event, **kwargs)))
                except BaseException:
                    job.queue.put(("error", traceback.format_exc()))
            job.thread = threading.Thread(target=work, daemon=True)
            job.thread.start()
        self.jobs[job.id] = job
        self._changed()
        if not self._polling:
            self._polling = True
            self.root.after(self.poll_ms, self._poll)
        return job.id

    def running(self, owner=None) -> list:
        return [j for j in self.jobs.values() if owner is None or j.owner is owner]

    def cancel(self, jid: int) -> None:
        job = self.jobs.pop(jid, None)
        if job is None:
            return
        job.state = "cancelled"
        job.cancel_event.set()
        if job.process is not None and job.process.poll() is None:
            for sig in (signal.SIGTERM, signal.SIGKILL):
                try:
                    os.killpg(job.process.pid, sig)
                    job.process.wait(timeout=3)
                    break
                except (ProcessLookupError, PermissionError):
                    break
                except subprocess.TimeoutExpired:
                    continue
        if job.on_error:
            job.on_error(job.label, "cancelled")
        self._changed()

    def cancel_owner(self, owner) -> int:
        ids = [j.id for j in self.jobs.values() if j.owner is owner]
        for jid in ids:
            self.cancel(jid)
        return len(ids)

    def cancel_all(self) -> int:
        ids = list(self.jobs)
        for jid in ids:
            self.cancel(jid)
        return len(ids)

    def _finish(self, job, status, payload):
        self.jobs.pop(job.id, None)
        self._changed()
        callback = job.on_done if status == "ok" else job.on_error
        if callback:
            try:
                callback(payload) if status == "ok" else callback(job.label, payload)
            except Exception:
                traceback.print_exc()

    def _poll(self):
        for job in list(self.jobs.values()):
            if job.mode == "process":
                if job.process.poll() is None:
                    continue
                job.thread.join(timeout=5)
                text = "".join(job.output)
                line = next((l for l in reversed(text.splitlines()) if l.startswith(MARKER)), None)
                if line is None:
                    self._finish(job, "error", f"the worker ended (exit code {job.process.returncode}) without a "
                                               f"result:\n{text[-3000:]}")
                else:
                    payload = json.loads(line[len(MARKER):])
                    self._finish(job, payload["status"], payload["result"])
            else:
                try:
                    status, payload = job.queue.get_nowait()
                except queue.Empty:
                    continue
                self._finish(job, status, payload)
        if self.jobs:
            self.root.after(self.poll_ms, self._poll)
        else:
            self._polling = False

    def _changed(self):
        if self.on_change:
            self.on_change(list(self.jobs.values()))

    def shutdown(self):
        self.cancel_all()
