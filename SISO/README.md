# SISO controller design

Single-loop PI control of the patient model with the preliminary pairing
(SNP → MAP, DPM → CO), IMC-tuned at three λ values per loop (Figs. 4–5 and Appendix B of the report).

## Folder layout

| Folder / file | What it is |
|---|---|
| `data/MAPloop_lambda{2,4,8}.csv` | Simulink output, SNP → MAP loop, MAP setpoint 105 → 95 mmHg at t = 40 min |
| `data/COloop_lambda{4,8,16}.csv` | Simulink output, DPM → CO loop, CO setpoint 215 → 230 ml/min/kg at t = 40 min |
| `figures/siso_MAPloop.{pdf,png}`, `figures/siso_COloop.{pdf,png}` | Output of `plot_siso.py`: patient model (points) vs. linearized FOPDT model under the same PI controller (lines) |
| `simulink/siso_simulink_MAP.png`, `simulink/siso_simulink_CO.png` | Simulink flow sheets for the two loops |
| `plot_siso.py` | Reads `data/`, writes `figures/` |

CSV columns (no header): `t, MAP, CO, drug` (drug = the manipulated infusion rate, µg/kg/min).

Run from this folder: `python plot_siso.py` (needs numpy, pandas, matplotlib).
