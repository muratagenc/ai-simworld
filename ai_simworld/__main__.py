"""ai-simworld command line (standalone: numpy, scipy, pvlib only).

    ai-simworld list                      worlds, versions, calibration status
    ai-simworld eval solar.cell CFG.json  evaluate one config (prints the law-checked result as JSON)
    ai-simworld check RESULT.json         run the universal law checker on any result
Exit code: 0 = ok, 1 = laws broken, 2 = config refused / usage error.
"""
from __future__ import annotations

import argparse
import json
import sys

from . import laws


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="ai-simworld")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("list")
    e = sub.add_parser("eval"); e.add_argument("world"); e.add_argument("config")
    c = sub.add_parser("check"); c.add_argument("result")
    a = ap.parse_args(argv)
    if a.cmd == "check":
        p = laws.check(json.load(open(a.result)))
        print(json.dumps({"laws": p, "ok": not p}, indent=1))
        return 0 if not p else 1
    from . import worlds
    if a.cmd == "list":
        for name, w in worlds.WORLDS.items():
            print(f"{name} v{w['version']} (code {worlds.code_hash()}): {w['summary']}")
            for k, v in worlds.CALIBRATION.items():
                print(f"  calibration: {k}: {v}")
        return 0
    if a.world not in worlds.WORLDS:
        print(json.dumps({"ok": False, "config_problems": [f"unknown world {a.world!r}"]})); return 2
    cfg = json.load(sys.stdin) if a.config == "-" else json.load(open(a.config))
    r = worlds.WORLDS[a.world]["evaluate"](cfg)
    print(json.dumps(r, indent=1))
    return 0 if r["ok"] else (2 if "config_problems" in r else 1)


if __name__ == "__main__":
    sys.exit(main())
