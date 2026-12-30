# Calibration status (each check pre-registered in git before it was run; failures are kept, never tuned away)

| check | data | result | verdict |
|---|---|---|---|
| c-Si dVoc/dT | 498 hold-out NREL CEC modules | median err +0.13 mV/K, rel MAE 10.7 % | PASS |
| NOCT heat balance | 500 CEC c-Si modules | 45.3 C vs median 46.2 C, MAE 1.6 C | PASS |
| PTC/STC field power | 298 CEC mono-Si modules | world 91.7 % vs measured 90.0 %, median err +1.8 pts, MAE 2.2 pts (limits 1.5 / 2.0) | **FAIL** |

## Open gap (from the FAIL)
The world loses too little power when the cell warms (about 1.8 points too optimistic at field temperature). Consistent
with the ~6 % too-small voltage drop seen in check 1. Likely missing physics: Si dark current dominated by Auger/SRH
(stronger temperature dependence than the radiative J0 x 1/ERE form), and fill-factor loss from series resistance.
Next world version must add that physics and pass a NEW pre-registered check on a NEW sample (random_state not used before).

## Post-hoc finding (2026-12-30, after the checks; not part of any pre-registered rule)
The c-Si dVoc/dT check passed on its pre-registered rule (median error and relative MAE), but per module the world
does not follow the measurements: Pearson r = -0.29 between measured and world values (498 hold-out modules), world
spread 0.134 vs measured 0.245 mV/K, and the world's MAE (0.220 mV/K) is WORSE than predicting the measured median for
every module (0.183 mV/K). Conclusion: the world reproduces the typical c-Si module, not module-to-module differences
(its only per-module input is Voc; real differences come from wafer quality, passivation, Auger/SRH balance, which the
world does not model). Future calibration rules must also beat the constant-median baseline.

## World v1.1 / v1.2 (2026-12-30, each check pre-registered on a fresh sample)
| check | data | result | verdict |
|---|---|---|---|
| A: c-Si dVoc/dT (v1.1: Si diffusion-type dark current T^3 exp(-Eg/kT)) | 396 fresh modules | median -0.04 mV/K, rel. MAE 7.9 %, MAE 0.161 vs constant 0.169, r = 0.17 | PASS; skill barely |
| B: PTC/STC (v1.1 + per-module Rs) | 296 fresh modules | world 92.8 % vs 89.9 %, median +2.85 points | **FAIL** (bug: light through the cell left the module instead of heating it) |
| C: PTC/STC (v1.2: module back absorbs it, reflectance 0.05) | 297 fresh modules | world 90.4 % vs 89.9 %, median +0.45, MAE 1.30 vs constant 1.31, r = 0.15 | PASS; no practical per-module skill |
