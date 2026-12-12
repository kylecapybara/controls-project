# controls-project

Final project for CHEG 401, *Chemical Process Dynamics and Control*.

The project models a two-drug infusion system that controls two patient variables, mean arterial pressure (MAP) and cardiac output (CO). The drugs are dopamine (DPM) and sodium nitroprusside (SNP), and the model is developed from Simulink simulations. The final report is in `report/`.

## Repository layout

| Folder | Contents |
|---|---|
| `characterization/` | FOPTD fits to the Simulink step responses (`main.ipynb`), with LaTeX parameter tables in `tables/`. |
| `linearity/` | MATLAB scripts that test whether the drug-to-patient model is linear and measure its steady-state gains, plus a plotting notebook. |
| `MIMO/` | Simulink model and MATLAB scripts for the closed-loop two-input, two-output (MIMO) simulation. |
| `model predictive control/` | Discrete state-space model and a model predictive controller (MPC) built with do-mpc (`main.ipynb`). |
| `pathsim-fopdt/` | Rebuilds the FOPTD models in pathsim and checks them against the Simulink double-step test. |
| `report/` | LaTeX source for the final report. |
| `RESOURCES/` | Original Simulink and Word files from the course materials, including the patient model (`Patient.slxp`) and drug model (`drug.slx`). |
| `RGA/` | Relative gain array (RGA) calculation for choosing input-output pairings. |
| `SISO/` | Single-loop PI controllers (SNP → MAP, DPM → CO) with IMC tuning. See `SISO/README.md`. |

## Characterization (`characterization/`)

The notebook `main.ipynb` fits each input-output pair with the FOPTD model from eq. 13.4 of the textbook:

$$
y(t)=\begin{cases}0, & t<\alpha\\ A\,K\,(1-e^{-(t-\alpha)/\tau}), & t\ge\alpha\end{cases}
$$

## SISO control (`SISO/`)

Single-loop PI control with the preliminary pairing (SNP → MAP, DPM → CO). Each loop is IMC-tuned (Kc = τ/(Kλ), τI = τ) at three values of λ: 2, 4, and 8 min for MAP, and 4, 8, and 16 min for CO. The RGA later reverses this pairing.

- `data/` holds the six closed-loop Simulink runs, with columns `t, MAP, CO, drug` and no header row.
- `plot_siso.py` overlays the patient-model runs (points) with the linearized FOPDT model under the same PI controller (lines). It writes `figures/siso_MAPloop` and `figures/siso_COloop` as PDF and PNG.
- `simulink/` has the flow sheets for the two loops.

To regenerate the figures, run `python plot_siso.py` (needs numpy, pandas, matplotlib).

## MIMO simulation (`MIMO/`)

- `drug_mimo.slx` is the Simulink model of the two-input, two-output system.
- `run_drug_MIMO.m` runs two setpoint cases (MAP 105 → 95 mmHg with CO held, and CO 215 → 230 ml/min/kg with MAP held). Each case is simulated with two MAP-loop tunings (λ = 4 and 8 min), and the script prints the final infusion rates. It exports `fig_loop1_setpoint.pdf` and `fig_loop2_setpoint.pdf`.
- `sweep_MAP_lambda` sweeps the MAP-loop tuning (λ) and writes `lambda_sweep_results.csv` and `fig_lambda_sweep.pdf`.

To run the setpoint cases, open MATLAB in the `MIMO/` folder with Simulink available and run `run_drug_MIMO`.

## Relative gain array (`RGA/`)

`rga_analysis.ipynb` computes the RGA for the steady-state gain matrix $K = \begin{bmatrix} 3 & -6 \\ 5 & 12 \end{bmatrix}$ and its determinant.

## Report (`report/`)

`main.tex` is the final report. It loads `preamble.tex` (packages and cross-reference setup), prints the title from `title.tex`, and includes `appendices.tex`. Citations are in `references.bib` (biblatex, chem-acs style).

To build the PDF, run this from `report/`:

```bash
latexmk -pdf main.tex
```


## Requirements

- **MATLAB with Simulink** for `MIMO/` and `linearity/`, and to open `RESOURCES/` and the `.slx` files.
- **Python 3** with `numpy`, `pandas`, `matplotlib`, `scipy`, `lmfit`, `openpyxl`, and `jinja2` (needed for `DataFrame.to_latex`).
- **Python packages** `control`, `casadi`, `do-mpc` for `model predictive control/`, and `pathsim` for `pathsim-fopdt/`.
- **LaTeX** with `latexmk`, biblatex, and chemfig for `report/`.

## Getting started

```bash
git clone https://github.com/kylecapybara/controls-project.git
cd controls-project
pip install numpy pandas matplotlib scipy lmfit openpyxl jinja2 control casadi do-mpc pathsim
jupyter lab
```

Run the notebooks and scripts from their own folders so that relative paths to the data files resolve.
