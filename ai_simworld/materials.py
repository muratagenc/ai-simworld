"""Material properties used by the code-owned physics. Every value carries its source; a value whose source has not
been fetched and stored yet is marked "source": "TO FETCH" and the calibration report lists it as unverified."""
from __future__ import annotations

# Varshni band gap: Eg(T) = Eg0 - alpha T^2 / (T + beta)   (eV, K)
VARSHNI = {
    "Si": {"eg0": 1.170, "alpha": 4.73e-4, "beta": 636.0, "source": "TO FETCH (commonly tabulated Varshni parameters for Si)"},
}


def band_gap(material: str, t_k: float) -> float:
    v = VARSHNI[material]
    return v["eg0"] - v["alpha"] * t_k * t_k / (t_k + v["beta"])
