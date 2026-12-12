"""
Plot SISO closed-loop setpoint responses: one figure per loop, three lambda values overlaid.
Patient model (Simulink, with noise) = scatter points; linearized FOPDT model = lines.

Usage:  python plot_siso.py
Reads these 6 files from data/ (saved from MATLAB with writematrix, columns t, MAP, CO, drug):
    MAPloop_lambda2.csv  MAPloop_lambda4.csv  MAPloop_lambda8.csv
    COloop_lambda4.csv   COloop_lambda8.csv   COloop_lambda16.csv
Writes:  figures/siso_MAPloop.pdf/.png  and  figures/siso_COloop.pdf/.png
"""
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# ---------- settings ----------
# the 6 closed-loop CSVs (exported from Simulink) sit in data/, plots go to figures/
HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
FIG_DIR = os.path.join(HERE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)
STEP = 40.0      # time of the setpoint change (min)
T_START = 30.0   # start plotting here (cuts off the start-up transient)

# deviation variables: subtract the nominal operating point (both drugs at 5)
NOMINAL = {"MAP": 105.0, "CO": 215.0, "drug": 5.0}
COLS = ["t", "MAP", "CO", "drug"]          # column order in the saved files

# one color per lambda (red / blue / green); line style only used for the model lines
COLORS = ["#e34948", "#184f95", "#008300"]
LINESTYLES = ["-", "--", "-."]
SCATTER = dict(s=3, alpha=0.5, linewidths=0, rasterized=True)   # rasterized keeps the PDF light

# ---------- linearized model: FOPDT parameters from Tab. 1, (K, tau, alpha) ----------
PARAMS = {
    ("MAP", "DPM"): (3.0, 2.12, 2.16),
    ("MAP", "SNP"): (-6.0, 0.693, 1.08),
    ("CO", "DPM"): (5.0, 5.08, 2.18),
    ("CO", "SNP"): (12.0, 0.697, 1.07),
}

LOOPS = {
    "MAPloop": dict(
        drug="SNP", controlled="MAP", other="CO",
        files=[("MAPloop_lambda2.csv", 2.0, "-0.0578"), ("MAPloop_lambda4.csv", 4.0, "-0.0289"),
               ("MAPloop_lambda8.csv", 8.0, "-0.0144")],
        # (signal, panel title, y-axis label, setpoint change or None)
        panels=[("MAP", "MAP (controlled)", "$y'(t)$, mmHg", -10.0),
                ("drug", "SNP dose", "$\\Delta u$, $\\mu$g/kg/min", None),
                ("CO", "CO (uncontrolled)", "$y'(t)$, ml/min/kg", None)],
        # where the lambda legend goes; nudged down so the y = 0 line doesn't cut through it
        legend=dict(loc="upper right", bbox_to_anchor=(1.0, 0.86)),
        key_panel=1),
    "COloop": dict(
        drug="DPM", controlled="CO", other="MAP",
        files=[("COloop_lambda4.csv", 4.0, "0.254"), ("COloop_lambda8.csv", 8.0, "0.127"),
               ("COloop_lambda16.csv", 16.0, "0.0635")],
        panels=[("CO", "CO (controlled)", "$y'(t)$, ml/min/kg", 15.0),
                ("drug", "DPM dose", "$\\Delta u$, $\\mu$g/kg/min", None),
                ("MAP", "MAP (uncontrolled)", "$y'(t)$, mmHg", None)],
        legend=dict(loc="best"),
        key_panel=1),
}


def imc_pi(K, tau, lam):
    """IMC PI settings used in the controller design: Kc = tau/(K*lambda), tau_I = tau."""
    return tau / (K * lam), tau


def simulate_linear(loop, lam, sp, t_end, dt=0.005):
    """
    Closed-loop response of the linearized model to a setpoint step at t = 0 (deviation variables).
    PI controller on the controlled output; the other drug is held at nominal, so the uncontrolled
    output just sees the cross-term FOPDT driven by the same manipulated input.
    Returns t, y_controlled, u, y_other.
    """
    K, tau, alpha = PARAMS[(loop["controlled"], loop["drug"])]
    K2, tau2, alpha2 = PARAMS[(loop["other"], loop["drug"])]
    Kc, tauI = imc_pi(K, tau, lam)

    n = int(round(t_end / dt)) + 1
    t = np.arange(n) * dt
    u = np.zeros(n); y = np.zeros(n); y2 = np.zeros(n)
    d1, d2 = int(round(alpha / dt)), int(round(alpha2 / dt))   # dead time in steps
    a1, a2 = np.exp(-dt / tau), np.exp(-dt / tau2)               # exact ZOH discretization
    integral = 0.0
    for k in range(n - 1):
        e = sp - y[k]
        integral += e * dt
        u[k] = Kc * (e + integral / tauI)
        u1 = u[k - d1] if k >= d1 else 0.0
        u2 = u[k - d2] if k >= d2 else 0.0
        y[k + 1] = a1 * y[k] + K * (1 - a1) * u1
        y2[k + 1] = a2 * y2[k] + K2 * (1 - a2) * u2
    u[-1] = Kc * ((sp - y[-1]) + (integral + (sp - y[-1]) * dt) / tauI)
    return t, {loop["controlled"]: y, "drug": u, loop["other"]: y2}


# ---------- plot ----------
print("reading CSVs from", DATA_DIR)
for name, loop in LOOPS.items():
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.2))
    sp = loop["panels"][0][3]
    t_end = 40.0
    handles = []

    for (fname, lam, kc_label), color, ls in zip(loop["files"], COLORS, LINESTYLES):
        # no header row; sep=None lets pandas detect commas or tabs
        df = pd.read_csv(os.path.join(DATA_DIR, fname), header=None, names=COLS, sep=None, engine="python")
        df = df[df["t"] >= T_START]
        t_shift = df["t"] - STEP                  # step happens at 0
        t_end = max(t_end, t_shift.max())

        t_lin, y_lin = simulate_linear(loop, lam, sp, t_shift.max())
        t_lin = np.concatenate([[T_START - STEP, 0.0], t_lin])   # flat at 0 before the step

        for ax, (sig, _, _, _) in zip(axes, loop["panels"]):
            ax.scatter(t_shift, df[sig] - NOMINAL[sig], color=color, **SCATTER)
            ax.plot(t_lin, np.concatenate([[0.0, 0.0], y_lin[sig]]), color=color, ls=ls, lw=1.5)

        handles.append(Line2D([], [], color=color, ls=ls, lw=1.5,
                              label=f"$\\lambda$ = {lam:g} min, $K_c$ = {kc_label}"))

    for ax, (sig, ptitle, ylabel, spc) in zip(axes, loop["panels"]):
        if spc is not None:                       # dotted setpoint line
            ax.plot([T_START - STEP, 0, 0, t_end], [0, 0, spc, spc], color="gray", lw=1.0, ls=":")
        ax.axhline(0, color="0.85", lw=0.6, zorder=0)
        ax.set_title(ptitle, fontsize=10)
        ax.set_xlabel("time since setpoint change (min)")
        ax.set_ylabel(ylabel)
        ax.set_xlim(T_START - STEP, t_end)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    handles.append(Line2D([], [], color="gray", lw=1.0, ls=":", label="setpoint"))
    axes[0].legend(handles=handles, frameon=False, fontsize=8, **loop["legend"])

    # small key for markers vs lines, in an empty corner of the dose panel
    key = [Line2D([], [], color="0.35", marker="o", ms=3, ls="none", alpha=0.6, label="patient model"),
           Line2D([], [], color="0.35", lw=1.5, label="linearized model")]
    axes[loop["key_panel"]].legend(handles=key, frameon=False, fontsize=8, loc="lower right",
                                       bbox_to_anchor=(1.0, 0.08))

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, f"siso_{name}.pdf"), dpi=300)
    fig.savefig(os.path.join(FIG_DIR, f"siso_{name}.png"), dpi=170)
    print("saved", name)
