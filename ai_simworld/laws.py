"""Universal laws, enforced by code on every world result (never written by a world's author).

Only true invariants (boss-trio synthesis 2026-12-29): finite numbers; every metric has a known SI unit; absolute
temperature >= 0; amounts/concentrations/densities >= 0; energy fractions in [0, 1]; TOTAL energy balance for a
closed system whose energy ports are all listed; atom and charge balance when species are listed. No per-wavelength
energy rule (down/up-conversion move energy between bands); no efficiency bound unless the ledger declares it with
its assumptions. A domain may make ledger blocks mandatory, so an empty ledger fails instead of passing.

Result format (what world.evaluate returns):
    {"metrics": {name: {"value": float, "unit": str}},
     "ledger": {"energy": {"system": "closed", "in": {port: W/m2}, "out": {port: W/m2}, "stored": W/m2},
                "temperatures": {name: K}, "fractions": {name: 0..1}, "amounts": {name: >=0},
                "species": {name: {"in": n, "out": n, "atoms": {El: count}, "charge": z}},
                "bounds": [{"metric": name, "max": value, "why": "declared assumption"}]}}
"""
from __future__ import annotations

import math

UNITS = {
    "%", "1", "W/m2", "W", "J", "eV", "V", "mV", "A/m2", "mA/cm2", "K", "nm", "m", "cm2", "m2", "mol", "mol/m3", "kg",
    "kg/m3", "Pa", "s", "W/(m2 K)", "1/K", "%/K",
}


def _finite(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def check(result: dict, *, required_blocks: tuple = (), rel_tol: float = 1e-3) -> list[str]:
    """Problems with one result (empty list = every universal law holds)."""
    probs: list[str] = []
    metrics = result.get("metrics")
    ledger = result.get("ledger")
    if not isinstance(metrics, dict) or not metrics:
        return ["no metrics"]
    if not isinstance(ledger, dict):
        return ["no ledger"]
    for name, m in metrics.items():
        if not isinstance(m, dict) or not _finite(m.get("value")):
            probs.append(f"metric {name}: value is not a finite number")
        elif m.get("unit") not in UNITS:
            probs.append(f"metric {name}: unit {m.get('unit')!r} is not a known SI unit")
    for block in required_blocks:
        if not ledger.get(block):
            probs.append(f"ledger block {block!r} is required in this domain and is empty")
    for name, t in (ledger.get("temperatures") or {}).items():
        if not _finite(t) or t < 0:
            probs.append(f"temperature {name} = {t!r} K (must be a finite value >= 0 K)")
    for name, f in (ledger.get("fractions") or {}).items():
        if not _finite(f) or not (-1e-9 <= f <= 1 + 1e-9):
            probs.append(f"energy fraction {name} = {f!r} (must be in [0, 1])")
    for name, a in (ledger.get("amounts") or {}).items():
        if not _finite(a) or a < 0:
            probs.append(f"amount {name} = {a!r} (must be >= 0)")
    e = ledger.get("energy")
    if e:
        ins, outs = e.get("in") or {}, e.get("out") or {}
        vals = list(ins.values()) + list(outs.values()) + [e.get("stored", 0.0)]
        if not all(_finite(v) for v in vals):
            probs.append("energy ledger has a non-finite entry")
        elif any(v < 0 for v in list(ins.values()) + list(outs.values())):
            probs.append("energy ledger has a negative port")
        else:
            tin, tout = sum(ins.values()), sum(outs.values()) + e.get("stored", 0.0)
            if e.get("system") == "closed":
                if abs(tin - tout) > rel_tol * max(abs(tin), 1e-12):
                    probs.append(f"energy not conserved: in {tin:.6g} W/m2, out+stored {tout:.6g} W/m2")
            elif tout > tin * (1 + rel_tol):
                probs.append(f"energy out {tout:.6g} exceeds energy in {tin:.6g}")
    sp = ledger.get("species") or {}
    if sp:
        atoms_in: dict = {}
        atoms_out: dict = {}
        q_in = q_out = 0.0
        for name, s in sp.items():
            for el, k in (s.get("atoms") or {}).items():
                atoms_in[el] = atoms_in.get(el, 0) + k * s.get("in", 0)
                atoms_out[el] = atoms_out.get(el, 0) + k * s.get("out", 0)
            q_in += s.get("charge", 0) * s.get("in", 0)
            q_out += s.get("charge", 0) * s.get("out", 0)
        for el in set(atoms_in) | set(atoms_out):
            a, b = atoms_in.get(el, 0), atoms_out.get(el, 0)
            if abs(a - b) > rel_tol * max(abs(a), abs(b), 1e-12):
                probs.append(f"atoms of {el} not balanced: in {a:.6g}, out {b:.6g}")
        if abs(q_in - q_out) > rel_tol * max(abs(q_in), abs(q_out), 1e-12):
            probs.append(f"charge not balanced: in {q_in:.6g}, out {q_out:.6g}")
    for b in ledger.get("bounds") or []:
        m = metrics.get(b.get("metric"), {})
        if not b.get("why"):
            probs.append(f"bound on {b.get('metric')} has no declared assumption (refused)")
        elif _finite(m.get("value")) and _finite(b.get("max")) and m["value"] > b["max"] * (1 + rel_tol):
            probs.append(f"{b['metric']} = {m['value']:.6g} exceeds its bound {b['max']:.6g} ({b['why']})")
    return probs
