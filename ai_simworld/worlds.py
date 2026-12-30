"""World registry and the solar worlds. A world takes a schema-locked config and returns a law-checked result:

    {"world": {name, version, hash, status, calibration, left_out}, "metrics": {...}, "ledger": {...},
     "laws": [problems], "ok": bool}

Rules (boss-trio design 2026-12-29): physics is code-owned; a config may only set the listed parameters inside their
ranges (unknown keys are refused, so a caller cannot slip in a "gain" knob); every candidate cost (series resistance,
parasitic absorption, reflection) is an explicit parameter; the result says which calibration checks the world passed
and failed, and what it leaves out.
"""
from __future__ import annotations

import hashlib
import math
from pathlib import Path

from . import laws, materials, pv

PKG = Path(__file__).resolve().parent
CALIBRATION = {
    "Shockley-Queisser limit, AM1.5G": "PASS (33.77 % at 1.34 eV; literature 33.7 %)",
    "c-Si dVoc/dT, 498 hold-out modules (v1)": "PASS on the rule (median +0.13 mV/K); no per-module skill (r = -0.29)",
    "c-Si dVoc/dT, 396 fresh modules (v1.1, Si diffusion dark current)": "PASS (median -0.04 mV/K, rel. MAE 7.9 %); "
        "skill vs constant predictor: barely (MAE 0.161 vs 0.169, r = 0.17)",
    "NOCT heat balance, 500 modules": "PASS (45.3 C vs measured median 46.2 C, MAE 1.6 C)",
    "PTC/STC field power, 298 modules (v1)": "FAIL (+1.8 points)",
    "PTC/STC field power, 296 fresh modules (v1.1)": "FAIL (+2.85 points; found the bug: sub-gap light did not heat the module)",
    "PTC/STC field power, 297 fresh modules (v1.2)": "PASS (median +0.45 points, MAE 1.30); per-module skill: none in "
        "practice (MAE 1.298 vs constant 1.306, r = 0.15)",
}
LEFT_OUT = ["drift-diffusion and transport barriers (lumped series resistance only)",
            "photon recycling and luminescent coupling between subcells",
            "Urbach tails / non-step absorptance (unless an absorptance curve is given)",
            "Auger/SRH-specific lifetime physics (dark current: radiative + diffusion-type T^3 exp(-Eg/kT) for Si, "
            "without the temperature dependence of lifetimes and diffusion lengths)",
            "degradation, ion migration, hysteresis",
            "angle of incidence, spectral mismatch of real days (AM1.5G only)"]


def code_hash() -> str:
    h = hashlib.sha256()
    for f in sorted(PKG.glob("*.py")):
        h.update(f.name.encode() + f.read_bytes())
    return h.hexdigest()[:16]


def _spectrum():
    try:
        from pvlib import spectrum
    except ImportError as e:                                       # pragma: no cover
        raise RuntimeError("pvlib is needed for the AM1.5G spectrum: pip install pvlib") from e
    s = spectrum.get_reference_spectra()
    return s.index.values.astype(float), s["global"].values


JUNCTION = {"eg_ev": (0.5, 3.5), "ere": (1e-12, 1.0), "absorbed_fraction": (0.0, 1.0), "material": None,
            "deg_dt_ev_per_k": (-2e-3, 0.0), "j0_model": None}
J0_MODELS = ("radiative_ere", "diffusion")
CONDITIONS = {"mode": None, "t_cell_c": (-40.0, 120.0), "t_amb_c": (-40.0, 60.0), "wind_m_s": (0.0, 30.0),
              "emissivity": (0.0, 1.0)}
CELL = {"junctions": None, "reflectance": (0.0, 1.0), "parasitic_absorption": (0.0, 1.0), "back_absorptance": (0.0, 1.0),
        "r_s_ohm_cm2": (0.0, 100.0), "r_sh_ohm_cm2": (1.0, 1e12), "conditions": None}


def _check_keys(d: dict, allowed: dict, where: str) -> list:
    probs = []
    for k, v in d.items():
        if k not in allowed:
            probs.append(f"{where}: unknown parameter {k!r} (allowed: {sorted(allowed)})")
        elif allowed[k] is not None:
            lo, hi = allowed[k]
            if not isinstance(v, (int, float)) or isinstance(v, bool) or not math.isfinite(v) or not lo <= v <= hi:
                probs.append(f"{where}: {k}={v!r} outside [{lo}, {hi}]")
    return probs


def validate(cfg: dict) -> list:
    probs = _check_keys(cfg, CELL, "cell")
    js = cfg.get("junctions")
    if not isinstance(js, list) or not 1 <= len(js) <= 2:
        return probs + ["cell: junctions must be a list of 1 (single) or 2 (two-terminal tandem, top first)"]
    for i, j in enumerate(js):
        if not isinstance(j, dict):
            probs.append(f"junction {i}: must be an object"); continue
        probs += _check_keys(j, JUNCTION, f"junction {i}")
        if j.get("j0_model", "radiative_ere") not in J0_MODELS:
            probs.append(f"junction {i}: j0_model must be one of {J0_MODELS}")
        if "eg_ev" not in j and j.get("material") not in materials.VARSHNI:
            probs.append(f"junction {i}: give eg_ev, or material in {sorted(materials.VARSHNI)}")
    if len(js) == 2 and all("eg_ev" in j for j in js) and js[0]["eg_ev"] <= js[1]["eg_ev"]:
        probs.append("tandem: the top junction (first) must have the wider band gap")
    c = cfg.get("conditions", {"mode": "STC"})
    probs += _check_keys(c, CONDITIONS, "conditions")
    if c.get("mode", "STC") not in ("STC", "NOCT", "outdoor"):
        probs.append("conditions.mode must be STC, NOCT or outdoor")
    return probs


def _eg(j: dict, t: float) -> float:
    if j.get("material") in materials.VARSHNI and "eg_ev" not in j:
        return materials.band_gap(j["material"], t)
    return j["eg_ev"] + j.get("deg_dt_ev_per_k", 0.0) * (t - 298.15)


T_REF = 298.15


def _j0(j: dict, eg: float, t: float) -> float:
    """Dark saturation current density (A/m2). ERE is defined at 25 C.
    radiative_ere: J0 = J0_rad(Eg, T) / ERE (the non-radiative part scales like the radiative one).
    diffusion (default for material "Si"): J0 = J0_rad(Eg, T) + J0_nr, with the non-radiative part set by ERE at
    25 C and scaled like ni^2 = Nc Nv exp(-Eg(T)/kT), i.e. T^3 exp(-Eg(T)/kT) (textbook diffusion-limited dark
    current; the weak temperature dependence of diffusion length and lifetime is left out)."""
    ere = j.get("ere", 1.0)
    model = j.get("j0_model", "diffusion" if j.get("material") == "Si" and "eg_ev" not in j else "radiative_ere")
    if model == "radiative_ere" or ere >= 1.0:
        return pv.j0_radiative(eg, t) / ere
    eg_ref = _eg(j, T_REF)
    nr_ref = pv.j0_radiative(eg_ref, T_REF) * (1.0 / ere - 1.0)
    kt, kt_ref = pv.KB * t / pv.Q, pv.KB * T_REF / pv.Q
    return pv.j0_radiative(eg, t) + nr_ref * (t / T_REF) ** 3 * math.exp(-(eg / kt - eg_ref / kt_ref))


def _electrical(cfg: dict, wl, irr, t: float) -> dict:
    """Series-connected junctions (1 or 2) at cell temperature t. Top absorbs first; light it does not absorb above
    its gap passes on. Returns powers per m2 and the J-V point of maximum power."""
    js = cfg["junctions"]
    refl, para = cfg.get("reflectance", 0.0), cfg.get("parasitic_absorption", 0.0)
    rs = cfg.get("r_s_ohm_cm2", 0.0) * 1e-4                       # ohm m2
    rsh = cfg.get("r_sh_ohm_cm2", 1e12) * 1e-4
    p_in = float(pv.integrate.trapezoid(irr, wl))
    remaining = (1 - refl) * (1 - para) * pv.np.ones_like(wl)        # fraction of light still travelling down
    vt = pv.KB * t / pv.Q
    subs, p_abs = [], 0.0
    for j in js:
        eg = _eg(j, t)
        above = wl <= pv.HC_NM_EV / eg
        a = above * j.get("absorbed_fraction", 1.0) * remaining
        jsc = pv.Q * float(pv.integrate.trapezoid(a * pv.photon_flux(wl, irr), wl))
        p_abs += float(pv.integrate.trapezoid(a * irr, wl))
        remaining = remaining - a
        subs.append({"eg": eg, "jsc": jsc, "j0": _j0(j, eg, t)})
    p_through = float(pv.integrate.trapezoid(remaining * irr, wl))   # light that got through every junction
    back = cfg.get("back_absorptance", 1.0)                         # module back (encapsulant, backsheet) turns it into heat
    p_trans, p_back = (1 - back) * p_through, back * p_through
    p_refl = refl * p_in
    p_para = (1 - refl) * para * p_in
    jmax = min(s["jsc"] for s in subs)

    def volts(cur):
        v = 0.0
        for s in subs:
            v += vt * math.log((s["jsc"] - cur) / s["j0"] + 1.0)
        return v - cur * rs - 0.0

    def power(cur):
        v = volts(cur)
        return cur * v - (v * v / rsh if rsh < 1e7 else 0.0)

    res = pv.optimize.minimize_scalar(lambda c: -power(c), bounds=(0.0, jmax * (1 - 1e-9)), method="bounded",
                                      options={"xatol": 1e-9})
    p_el = max(0.0, power(res.x))
    voc = volts(0.0)
    ff = p_el / (voc * jmax) if voc * jmax > 0 else 0.0
    return {"p_in": p_in, "p_refl": p_refl, "p_para": p_para, "p_trans": p_trans, "p_abs": p_abs, "p_el": p_el,
            "heat": p_abs - p_el + p_back, "voc": voc, "jsc": jmax, "ff": ff, "subcells": subs}


def evaluate(cfg: dict) -> dict:
    probs = validate(cfg)
    world = {"name": "solar.cell", "version": "1.2", "hash": code_hash(),
             "status": "calibrated on averages (5 PASS, 2 FAIL kept on record); little per-module skill", "calibration": CALIBRATION,
             "left_out": LEFT_OUT}
    if probs:
        return {"world": world, "ok": False, "config_problems": probs}
    wl, irr = _spectrum()
    c = cfg.get("conditions", {"mode": "STC"})
    mode = c.get("mode", "STC")
    if mode == "STC":
        t = 273.15 + c.get("t_cell_c", 25.0); e = _electrical(cfg, wl, irr, t)
    else:
        g = 800.0 if mode == "NOCT" else 1000.0
        irr_m = irr * g / float(pv.integrate.trapezoid(irr, wl))
        t_amb = 273.15 + (20.0 if mode == "NOCT" else c.get("t_amb_c", 25.0))
        wind = 1.0 if mode == "NOCT" else c.get("wind_m_s", 1.0)
        h = 5.7 + 3.8 * wind                                        # McAdams wind correlation (as in the NOCT check)
        t = t_amb + 20.0
        for _ in range(80):
            e = _electrical(cfg, wl, irr_m, t)
            t_new = pv.cell_temperature(e["heat"] + e["p_para"], t_amb=t_amb, h_conv=h,
                                        emissivity=c.get("emissivity", 0.85))
            if abs(t_new - t) < 1e-5:
                t = t_new; break
            t = 0.5 * (t + t_new)
        e = _electrical(cfg, wl, irr_m, t)
    eff = e["p_el"] / e["p_in"]
    result = {
        "world": world,
        "metrics": {"efficiency": {"value": 100 * eff, "unit": "%"}, "voc": {"value": e["voc"], "unit": "V"},
                    "jsc": {"value": e["jsc"] / 10, "unit": "mA/cm2"}, "ff": {"value": e["ff"], "unit": "1"},
                    "t_cell": {"value": t, "unit": "K"}, "p_in": {"value": e["p_in"], "unit": "W/m2"}},
        "subcells": [{"eg_ev": s["eg"], "jsc_mA_cm2": s["jsc"] / 10} for s in e["subcells"]],
        "ledger": {"energy": {"system": "closed", "in": {"sun": e["p_in"]},
                              "out": {"reflected": e["p_refl"], "parasitic": e["p_para"], "transmitted": e["p_trans"],
                                      "electrical": e["p_el"], "heat": e["heat"]}},
                   "temperatures": {"cell": t}, "fractions": {"efficiency": eff},
                   "bounds": [{"metric": "efficiency", "max": 100 * _db_limit(len(cfg["junctions"])),
                               "why": "detailed-balance limit for this number of junctions under 1 sun AM1.5G"}]},
    }
    result["laws"] = laws.check(result)
    result["ok"] = not result["laws"]
    return result


def _db_limit(n: int) -> float:
    return {1: 0.338, 2: 0.46}[n]       # 1J computed here (33.77 %); 2J series ~45-46 % (detailed balance, 1 sun)


WORLDS = {"solar.cell": {"version": "1.2", "evaluate": evaluate,
                         "summary": "single-junction or two-terminal tandem solar cell under AM1.5G; lab (STC), NOCT or "
                                    "outdoor with heat balance; law-checked energy ledger"}}
