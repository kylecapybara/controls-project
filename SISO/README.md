# SISO controller design

Single-loop PI control of the patient model with the preliminary pairing
(SNP → MAP, DPM → CO), IMC-tuned at three λ values per loop (Figs. 4–5 and Appendix B of the report).

| File | What it is |
|---|---|
| `MAPloop_lambda{2,4,8}.csv` | Simulink output, SNP → MAP loop, MAP setpoint 105 → 95 mmHg at t = 40 min |
| `COloop_lambda{4,8,16}.csv` | Simulink output, DPM → CO loop, CO setpoint 215 → 230 ml/min/kg at t = 40 min |
| `plot_siso.py` | Makes `siso_MAPloop.pdf` and `siso_COloop.pdf`: patient model (points) vs. linearized FOPDT model under the same PI controller (lines) |
| `siso_simulink_MAP.png`, `siso_simulink_CO.png` | Simulink flow sheets for the two loops |

CSV columns (no header): `t, MAP, CO, drug` (drug = the manipulated infusion rate, µg/kg/min).

Run: `python plot_siso.py` (needs numpy, pandas, matplotlib).
