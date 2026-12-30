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
