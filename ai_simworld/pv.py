"""Photovoltaic physics, code-owned: detailed balance with cell temperature and non-radiative loss, plus the cell's
heat balance (convection + radiation) solved together with it.

Model (single junction, flat absorption above the gap unless an absorptance curve is given):
  Jsc  = q * integral over the spectrum of absorptance(l) * photon flux(l)            (A/m2)
  J0   = q * (2 pi / (h^3 c^2)) * integral_Eg^inf E^2 / (exp(E/kT) - 1) dE / ERE     (A/m2)
         (radiative dark current from a flat, one-sided cell; ERE = external radiative efficiency <= 1 adds the
          non-radiative recombination loss: Voc drops by (kT/q) ln(1/ERE))
  J(V) = Jsc - J0 (exp(qV/kT) - 1) - V / R_sh,   V_cell = V - J R_s  (optional series/shunt resistance)
The energy ledger closes: incident = reflected + transmitted (below the gap or not absorbed) + electrical + heat
(thermalisation + recombination + resistive loss), so the universal energy law checks the physics on every run.

Heat balance (steady state, per m2 of cell): absorbed heat = h_conv (T - T_amb) * sides + eps sigma (T^4 - T_sky^4)
* sides; T is solved with the electrical output at that T (a hotter cell has a larger J0, so a lower Voc).
"""
from __future__ import annotations

import math

import numpy as np
from scipy import integrate, optimize

Q = 1.602176634e-19        # C
H = 6.62607015e-34         # J s
C = 299792458.0            # m/s
KB = 1.380649e-23          # J/K
SIGMA = 5.670374419e-8     # W/(m2 K4)
HC_NM_EV = H * C / Q * 1e9  # ~1239.84 eV nm


def photon_flux(wl_nm: np.ndarray, irr: np.ndarray) -> np.ndarray:
    """Spectral photon flux (photons / s / m2 / nm) from spectral irradiance (W / m2 / nm)."""
    return irr * (wl_nm * 1e-9) / (H * C)


def blackbody_spectrum(t_sun: float = 5778.0, total: float = 1000.0, wl=None):
    """A code-owned reference spectrum for tests: a blackbody of temperature t_sun scaled to `total` W/m2."""
    wl = np.linspace(280.0, 4000.0, 3721) if wl is None else np.asarray(wl, float)
    lam = wl * 1e-9
    b = 2 * H * C ** 2 / lam ** 5 / np.expm1(H * C / (lam * KB * t_sun))
    b = b * 1e-9
    return wl, b * total / integrate.trapezoid(b, wl)


def j0_radiative(eg_ev: float, t_cell: float) -> float:
    """Radiative dark saturation current density (A/m2) of a one-sided cell with a step absorptance at Eg."""
    kt = KB * t_cell / Q                                            # eV
    f = lambda e: e * e / math.expm1(e / kt)
    upper = eg_ev + 60 * kt
    val, _ = integrate.quad(f, eg_ev, upper, limit=200)             # eV^3
    return Q * 2 * math.pi / (H ** 3 * C ** 2) * val * Q ** 3       # photons/(s m2) -> A/m2


def electrical(wl, irr, eg_ev: float, t_cell: float, *, ere: float = 1.0, reflectance: float = 0.0,
               absorptance=None, r_s: float = 0.0, r_sh: float = math.inf) -> dict:
    """Maximum-power point and the energy ledger of one cell at temperature t_cell (K)."""
    wl, irr = np.asarray(wl, float), np.asarray(irr, float)
    if not (0 < ere <= 1):
        raise ValueError("ERE must be in (0, 1]")
    p_in = float(integrate.trapezoid(irr, wl))
    above = wl <= HC_NM_EV / eg_ev
    a = np.where(above, 1.0, 0.0) if absorptance is None else np.clip(np.asarray(absorptance, float), 0, 1) * above
    a = a * (1 - reflectance)
    flux = photon_flux(wl, irr)
    jsc = Q * float(integrate.trapezoid(a * flux, wl))
    p_abs = float(integrate.trapezoid(a * irr, wl))                 # absorbed by the junction (above the gap)
    p_refl = reflectance * p_in
    p_trans = p_in - p_refl - p_abs                                 # below the gap or not absorbed
    j0 = j0_radiative(eg_ev, t_cell) / ere
    vt = KB * t_cell / Q

    def current(v_j):                                               # junction voltage -> terminal current
        return jsc - j0 * math.expm1(v_j / vt) - (v_j / r_sh if math.isfinite(r_sh) else 0.0)

    voc = optimize.brentq(current, 0.0, eg_ev, xtol=1e-12) if jsc > 0 else 0.0

    def neg_power(v_j):
        j = current(v_j)
        return -(j * (v_j - j * r_s))
    if jsc > 0:
        res = optimize.minimize_scalar(neg_power, bounds=(0.0, voc), method="bounded", options={"xatol": 1e-10})
        p_el = max(0.0, -res.fun)
        jmp = current(res.x)
        vmp = res.x - jmp * r_s
    else:
        p_el, jmp, vmp = 0.0, 0.0, 0.0
    heat = p_abs - p_el                                             # thermalisation + recombination + resistive
    ff = p_el / (voc * jsc) if voc * jsc > 0 else 0.0
    return {"p_in": p_in, "p_refl": p_refl, "p_trans": p_trans, "p_abs": p_abs, "p_el": p_el, "heat": heat,
            "jsc": jsc, "voc": voc, "ff": ff, "vmp": vmp, "jmp": jmp, "eff": p_el / p_in, "j0": j0}


def cell_temperature(heat_w_m2: float, *, t_amb: float, h_conv: float, emissivity: float, t_sky: float | None = None,
                     sides: int = 2) -> float:
    """Steady-state cell temperature (K) that sheds `heat_w_m2` by convection and radiation."""
    t_sky = t_amb if t_sky is None else t_sky
    f = lambda t: sides * (h_conv * (t - t_amb) + emissivity * SIGMA * (t ** 4 - t_sky ** 4)) - heat_w_m2
    lo = min(t_amb, t_sky) - 1.0
    return optimize.brentq(f, lo, 1000.0, xtol=1e-9)


def operate(wl, irr, eg_ev: float, *, t_amb: float, h_conv: float, emissivity: float = 0.9, t_sky=None,
            fixed_t_cell: float | None = None, iters: int = 60, **cell) -> dict:
    """Cell at its working temperature: fixed (lab test) or from the heat balance (outdoor). Returns electrical
    results plus t_cell and the heat-balance split."""
    if fixed_t_cell is not None:
        e = electrical(wl, irr, eg_ev, fixed_t_cell, **cell)
        e.update(t_cell=fixed_t_cell, iterations=0)
        return e
    t = t_amb + 20.0
    i = 0
    for i in range(iters):
        e = electrical(wl, irr, eg_ev, t, **cell)
        # all non-electrical absorbed power (junction heat + below-gap light absorbed by the module) heats the cell;
        # here below-gap light is transmitted (not absorbed), the conservative choice for a bare cell
        t_new = cell_temperature(e["heat"], t_amb=t_amb, h_conv=h_conv, emissivity=emissivity, t_sky=t_sky)
        if abs(t_new - t) < 1e-6:
            t = t_new
            break
        t = 0.5 * (t + t_new)
    e = electrical(wl, irr, eg_ev, t, **cell)
    e.update(t_cell=t, iterations=i + 1)
    return e
