"""Runs the pre-registered fresh-sample checks (calibration/v2-checks.prereg.json). Writes v2-checks.result.json and
the per-module pairs. Usage: .venv/bin/python calibration/run_v2_checks.py"""
import json, statistics as st
from pathlib import Path
import pvlib
from scipy import optimize
from ai_simworld import worlds

D = Path(__file__).resolve().parent
pre = json.load(open(D / "v2-checks.prereg.json"))
cec = pvlib.pvsystem.retrieve_sam("CECMod").T
f = lambda c: cec[c].astype(float)


def solve_ere(voc_cell, extra=None):
    def g(lg):
        cfg = {"junctions": [{"material": "Si", "ere": 10 ** lg}], **(extra or {})}
        return worlds.evaluate(cfg)["metrics"]["voc"]["value"] - voc_cell
    return 10 ** optimize.brentq(g, -12, -0.0001)


def summary(meas, pred, const):
    err = [p - m for p, m in zip(pred, meas)]
    return {"n": len(meas), "measured_median": st.median(meas), "world_median": st.median(pred),
            "median_error": st.median(err), "MAE": st.mean(abs(e) for e in err),
            "relative_MAE_percent": 100 * st.mean(abs(e / m) for e, m in zip(err, meas)),
            "constant_MAE": st.mean(abs(m - const) for m in meas), "pearson_r": st.correlation(meas, pred)}


# A: tempco
pool = cec[(cec.Technology == "Mono-c-Si") & (f("N_s") > 0) & (f("beta_oc") < 0)]
dev = pool.sample(200, random_state=1); hold = pool.drop(dev.index).sample(500, random_state=2)
smp = pool.drop(dev.index).drop(hold.index).sample(400, random_state=6)
meas, pred = [], []
for _, r in smp.iterrows():
    try:
        ere = solve_ere(float(r.V_oc_ref) / float(r.N_s))
    except ValueError:
        continue
    v = lambda tc: worlds.evaluate({"junctions": [{"material": "Si", "ere": ere}], "conditions": {"mode": "STC", "t_cell_c": tc}})["metrics"]["voc"]["value"]
    pred.append((v(30) - v(20)) / 10 * 1000); meas.append(float(r.beta_oc) / float(r.N_s) * 1000)
A = summary(meas, pred, -2.1024)
pa = pre["check_A_tempco"]["pass_if"]
A["pass"] = bool(abs(A["median_error"]) <= pa["abs_median_error_mV_per_K"] and A["relative_MAE_percent"] <= pa["relative_MAE_percent"])
A["skill"] = bool(A["MAE"] < A["constant_MAE"])
(D / "v2-tempco-pairs.csv").write_text("measured_mV_per_K,world_mV_per_K\n" + "\n".join(f"{m:.5f},{p:.5f}" for m, p in zip(meas, pred)) + "\n")

# B: PTC
pool = cec[(cec.Technology == "Mono-c-Si") & (f("Bifacial") == 0) & (f("N_s") > 0) & (f("A_c") > 0) & (f("STC") > 0) & (f("PTC") > 0)]
smp = pool.drop(pool.sample(300, random_state=4).index).sample(300, random_state=5)
meas, pred = [], []
for _, r in smp.iterrows():
    ns, ac = float(r.N_s), float(r.A_c)
    rs = max(0.0, float(r.R_s)) / ns * (ac / ns) * 1e4
    try:
        ere = solve_ere(float(r.V_oc_ref) / ns)
    except ValueError:
        continue
    base = {"junctions": [{"material": "Si", "ere": ere}], "r_s_ohm_cm2": min(rs, 100.0)}
    p_stc = worlds.evaluate(base)["metrics"]["efficiency"]["value"]
    p_ptc = worlds.evaluate({**base, "conditions": {"mode": "outdoor", "t_amb_c": 20.0, "wind_m_s": 1.0}})["metrics"]["efficiency"]["value"]
    pred.append(100 * p_ptc / p_stc); meas.append(100 * float(r.PTC) / float(r.STC))
B = summary(meas, pred, 90.01)
pb = pre["check_B_ptc"]["pass_if"]
B["pass"] = bool(abs(B["median_error"]) <= pb["abs_median_error_points"] and B["MAE"] <= pb["MAE_points"])
B["skill"] = bool(B["MAE"] < B["constant_MAE"])
(D / "v2-ptc-pairs.csv").write_text("measured_pct,world_pct\n" + "\n".join(f"{m:.4f},{p:.4f}" for m, p in zip(meas, pred)) + "\n")
res = {"world_hash": worlds.code_hash(), "A_tempco": A, "B_ptc": B}
(D / "v2-checks.result.json").write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
