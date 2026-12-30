"""Runs pre-registered check C (calibration/v3-ptc.prereg.json). Usage: PYTHONPATH=. .venv/bin/python calibration/run_v3_ptc.py"""
import json, statistics as st
from pathlib import Path
import pvlib
from scipy import optimize
from ai_simworld import worlds

D = Path(__file__).resolve().parent
pre = json.load(open(D / "v3-ptc.prereg.json"))
cec = pvlib.pvsystem.retrieve_sam("CECMod").T
f = lambda c: cec[c].astype(float)
pool = cec[(cec.Technology == "Mono-c-Si") & (f("Bifacial") == 0) & (f("N_s") > 0) & (f("A_c") > 0) & (f("STC") > 0) & (f("PTC") > 0)]
a = pool.sample(300, random_state=4); rest = pool.drop(a.index); b = rest.sample(300, random_state=5)
smp = rest.drop(b.index).sample(300, random_state=7)
meas, pred = [], []
for _, r in smp.iterrows():
    ns, ac = float(r.N_s), float(r.A_c)
    rs = min(max(0.0, float(r.R_s)) / ns * (ac / ns) * 1e4, 100.0)
    common = {"reflectance": 0.05, "back_absorptance": 1.0, "r_s_ohm_cm2": rs}
    try:
        lg = optimize.brentq(lambda lg: worlds.evaluate({"junctions": [{"material": "Si", "ere": 10 ** lg}], **common})["metrics"]["voc"]["value"] - float(r.V_oc_ref) / ns, -12, -0.0001)
    except ValueError:
        continue
    base = {"junctions": [{"material": "Si", "ere": 10 ** lg}], **common}
    p_stc = worlds.evaluate(base)["metrics"]["efficiency"]["value"]
    p_ptc = worlds.evaluate({**base, "conditions": {"mode": "outdoor", "t_amb_c": 20.0, "wind_m_s": 1.0}})["metrics"]["efficiency"]["value"]
    pred.append(100 * p_ptc / p_stc); meas.append(100 * float(r.PTC) / float(r.STC))
err = [p - m for p, m in zip(pred, meas)]
C = {"world_hash": worlds.code_hash(), "n": len(meas), "measured_median": st.median(meas), "world_median": st.median(pred),
     "median_error": st.median(err), "MAE": st.mean(abs(e) for e in err), "constant_MAE": st.mean(abs(m - 90.01) for m in meas),
     "pearson_r": st.correlation(meas, pred)}
C["pass"] = bool(abs(C["median_error"]) <= pre["pass_if"]["abs_median_error_points"] and C["MAE"] <= pre["pass_if"]["MAE_points"])
C["skill"] = bool(C["MAE"] < C["constant_MAE"])
(D / "v3-ptc.result.json").write_text(json.dumps(C, indent=1))
(D / "v3-ptc-pairs.csv").write_text("measured_pct,world_pct\n" + "\n".join(f"{m:.4f},{p:.4f}" for m, p in zip(meas, pred)) + "\n")
print(json.dumps(C, indent=1))
