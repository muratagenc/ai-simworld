# ai-simworld

Simulated worlds that obey physics and chemistry, for AI research teams that need accurate test results. Unlike
robot or media simulators, every world here is checked by code against universal laws and calibrated against real
measurements before a research tool may use it. MIT license.

## What is in it
- `ai_simworld/laws.py`: universal law checker run on every result: finite values, SI units, T >= 0 K, fractions in
  [0, 1], amounts >= 0, total energy balance of a closed system, atom and charge balance, efficiency bounds only when
  their assumptions are declared.
- `ai_simworld/pv.py`: solar-cell physics: detailed balance (AM1.5G via pvlib), cell temperature, non-radiative loss
  (external radiative efficiency), series/shunt resistance, a closing energy ledger, and the cell heat balance
  (convection + radiation) solved together with the electrical output.
- `ai_simworld/materials.py`: material data with sources (band gap vs temperature).
- `calibration/`: pre-registered checks against measured modules (NREL CEC library); `STATUS.md` lists every
  PASS and FAIL. Failures are kept, never tuned away.

## Calibration so far (2026-12-29)
| check | result |
|---|---|
| c-Si open-circuit voltage temperature coefficient, 498 hold-out modules | PASS (median error +0.13 mV/K) |
| module operating temperature (NOCT), 500 modules | PASS (45.3 C vs measured median 46.2 C) |
| field power vs lab power (PTC/STC), 298 modules | FAIL (+1.8 points too optimistic) |

## Use
    python3 -m venv .venv && .venv/bin/pip install numpy scipy pvlib
    .venv/bin/python -m unittest discover -s tests -t .
