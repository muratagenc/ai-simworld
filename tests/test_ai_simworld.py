"""ai-simworld core tests: universal laws and code-owned PV physics (no network, no downloads)."""
import math
import unittest

from ai_simworld import laws

try:
    import numpy as np
    from ai_simworld import pv
except ImportError:          # the project venv (.venv) has numpy/scipy; plain python3 may not
    pv = None


def ok_result(**over):
    r = {"metrics": {"eff": {"value": 0.3, "unit": "1"}},
         "ledger": {"energy": {"system": "closed", "in": {"sun": 1000.0}, "out": {"el": 300.0, "heat": 700.0}},
                    "temperatures": {"cell": 300.0}, "fractions": {"eff": 0.3}}}
    r["ledger"].update(over)
    return r


class Laws(unittest.TestCase):
    def test_clean_result_passes(self):
        self.assertEqual(laws.check(ok_result()), [])

    def test_each_law(self):
        bad = {
            "energy": {"system": "closed", "in": {"sun": 1000.0}, "out": {"el": 300.0, "heat": 800.0}},
            "temperatures": {"cell": -1.0},
            "fractions": {"eff": 1.2},
            "amounts": {"x": -0.1},
            "species": {"H2": {"in": 1, "out": 0, "atoms": {"H": 2}}, "H2O": {"in": 0, "out": 1, "atoms": {"H": 2, "O": 1}}},
            "bounds": [{"metric": "eff", "max": 0.2}],
        }
        p = laws.check(ok_result(**bad))
        for word in ("energy not conserved", "temperature", "fraction", "amount", "atoms of O", "no declared assumption"):
            self.assertTrue(any(word in x for x in p), (word, p))

    def test_open_system_out_cannot_exceed_in(self):
        r = ok_result(energy={"system": "open", "in": {"sun": 100.0}, "out": {"el": 150.0}})
        self.assertTrue(any("exceeds energy in" in x for x in laws.check(r)))

    def test_units_finiteness_and_required_blocks(self):
        r = ok_result()
        r["metrics"]["v"] = {"value": float("nan"), "unit": "V"}
        r["metrics"]["w"] = {"value": 1.0, "unit": "furlongs"}
        p = laws.check(r, required_blocks=("energy", "species"))
        self.assertTrue(any("finite" in x for x in p) and any("unit" in x for x in p) and any("species" in x for x in p))

    def test_declared_bound(self):
        r = ok_result(bounds=[{"metric": "eff", "max": 0.25, "why": "single junction, 1 sun, radiative limit"}])
        self.assertTrue(any("exceeds its bound" in x for x in laws.check(r)))


@unittest.skipIf(pv is None, "numpy/scipy not available (run with .venv/bin/python)")
class Photovoltaics(unittest.TestCase):
    def setUp(self):
        self.wl, self.irr = pv.blackbody_spectrum(5778.0, 1000.0)

    def test_energy_ledger_closes(self):
        e = pv.electrical(self.wl, self.irr, 1.34, 300.0, ere=0.01, reflectance=0.03)
        total = e["p_refl"] + e["p_trans"] + e["p_el"] + e["heat"]
        self.assertAlmostEqual(total, e["p_in"], delta=1e-6 * e["p_in"])
        self.assertLess(e["voc"], 1.34)
        self.assertTrue(0 < e["ff"] < 1)

    def test_physics_directions(self):
        base = pv.electrical(self.wl, self.irr, 1.34, 300.0)
        hot = pv.electrical(self.wl, self.irr, 1.34, 340.0)
        lossy = pv.electrical(self.wl, self.irr, 1.34, 300.0, ere=1e-3)
        self.assertLess(hot["voc"], base["voc"])                     # hotter cell: lower voltage
        self.assertLess(hot["eff"], base["eff"])
        drop = base["voc"] - lossy["voc"]                            # Voc loss = (kT/q) ln(1/ERE)
        self.assertAlmostEqual(drop, pv.KB * 300 / pv.Q * math.log(1e3), delta=0.002)
        self.assertAlmostEqual(base["jsc"], hot["jsc"], delta=1e-9 * base["jsc"])   # same light, same current

    def test_detailed_balance_peak_is_physical(self):
        effs = {eg: pv.electrical(self.wl, self.irr, eg, 300.0)["eff"] for eg in (0.7, 1.1, 1.35, 1.6, 2.2)}
        best = max(effs, key=effs.get)
        self.assertIn(best, (1.1, 1.35))                             # the SQ optimum lies near 1.1-1.4 eV
        self.assertTrue(0.28 < effs[best] < 0.35, effs)              # blackbody-sun SQ maximum is about 31-33 %

    def test_band_gap_shrinks_with_temperature(self):
        from ai_simworld import materials
        self.assertAlmostEqual(materials.band_gap("Si", 298.15), 1.125, delta=0.002)
        self.assertLess(materials.band_gap("Si", 340.0), materials.band_gap("Si", 300.0))

    def test_heat_balance_and_outdoor_temperature(self):
        t = pv.cell_temperature(700.0, t_amb=298.15, h_conv=10.0, emissivity=0.9)
        sides = 2
        shed = sides * (10.0 * (t - 298.15) + 0.9 * pv.SIGMA * (t ** 4 - 298.15 ** 4))
        self.assertAlmostEqual(shed, 700.0, delta=1e-6)
        lab = pv.operate(self.wl, self.irr, 1.34, t_amb=298.15, h_conv=10.0, fixed_t_cell=298.15, ere=0.01)
        out = pv.operate(self.wl, self.irr, 1.34, t_amb=308.15, h_conv=5.0, ere=0.01)
        self.assertGreater(out["t_cell"], 308.15)
        self.assertLess(out["eff"], lab["eff"])                      # a hot, still day costs efficiency


@unittest.skipIf(pv is None, "numpy/scipy not available (run with .venv/bin/python)")
class Worlds(unittest.TestCase):
    def test_tandem_radiative_limit_and_ledger(self):
        from ai_simworld import worlds
        r = worlds.evaluate({"junctions": [{"eg_ev": 1.68}, {"eg_ev": 1.12}]})
        self.assertTrue(r["ok"], r.get("laws"))
        self.assertAlmostEqual(r["metrics"]["voc"]["value"], 2.259, delta=0.01)    # radiative 2T Voc, 1.68/1.12 eV
        self.assertTrue(40 < r["metrics"]["efficiency"]["value"] < 46)

    def test_costs_lower_efficiency_and_unknown_knobs_are_refused(self):
        from ai_simworld import worlds
        base = {"junctions": [{"eg_ev": 1.68, "ere": 1e-2}, {"eg_ev": 1.12, "ere": 1e-4}]}
        a = worlds.evaluate(base)["metrics"]["efficiency"]["value"]
        b = worlds.evaluate(dict(base, r_s_ohm_cm2=2.0, parasitic_absorption=0.05))["metrics"]["efficiency"]["value"]
        self.assertLess(b, a)
        bad = worlds.evaluate({"junctions": [{"eg_ev": 1.3, "gain": 5}]})
        self.assertFalse(bad["ok"]); self.assertIn("unknown parameter", bad["config_problems"][0])
        self.assertFalse(worlds.evaluate({"junctions": [{"eg_ev": 1.1}, {"eg_ev": 1.7}]})["ok"])   # top must be wider

    def test_outdoor_runs_hotter_and_cli(self):
        import io, json, contextlib, tempfile
        from ai_simworld import worlds, __main__ as cli
        r = worlds.evaluate({"junctions": [{"material": "Si", "ere": 1e-3}], "conditions": {"mode": "outdoor", "t_amb_c": 35}})
        self.assertTrue(r["ok"]); self.assertGreater(r["metrics"]["t_cell"]["value"], 308.15)
        f = tempfile.NamedTemporaryFile("w", suffix=".json", delete=False); json.dump({"junctions": [{"eg_ev": 1.34}]}, f); f.close()
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = cli.main(["eval", "solar.cell", f.name])
        self.assertEqual(code, 0); self.assertAlmostEqual(json.loads(out.getvalue())["metrics"]["efficiency"]["value"], 33.77, delta=0.1)


if __name__ == "__main__":
    unittest.main()
