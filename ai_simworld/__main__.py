"""ai_simworld: ai-simworld: a simulated world that obeys physics and chemistry: a growing library of law-checked, calibrated worlds (own models + open-source science engines) that research tools call as a command to get accurate test results. MIT.

    python3 -m ai_simworld run
Shared code comes from ~/sharedlib (`proj lib`). This project never reads another project's files.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from sharedlib.logs import Logger
from sharedlib.locks import RunLock
from sharedlib import files

ROOT = Path(__file__).resolve().parents[1]
log = Logger(ROOT / "logs" / "ai_simworld.log")


def run() -> int:
    lock = RunLock(ROOT / "state" / "run.lock")
    if not lock.acquire(wait_s=60):
        log("another run is in progress")
        return 1
    state = files.read_json(ROOT / "state" / "state.json", {})
    log("run: nothing to do yet")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="ai_simworld")
    ap.add_argument("cmd", choices=["run"])
    a = ap.parse_args(argv)
    return {"run": run}[a.cmd]()


if __name__ == "__main__":
    sys.exit(main())
