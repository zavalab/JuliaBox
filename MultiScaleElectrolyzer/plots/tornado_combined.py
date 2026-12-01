import json
import math
import os
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rcParams
from matplotlib.patches import Patch

# Side-by-side tornado plots for the Case Study 2 sensitivity runs: NPV on the
# left, LCOH on the right, parameter names and perturbation ranges in between.
# The
# $350/kW stack cost bars are hatched and the label daggered because the
# optimal plan skips the stack replacement there (explained in the caption).

NPV_UB, NPV_LB = "skyblue", "salmon"
LCOH_UB, LCOH_LB = "#5E3C99", "#E66101"  # purple / orange

# Use LaTeX for all text rendering (brings in Computer Modern automatically)
rcParams["text.usetex"] = True
rcParams["font.family"] = "serif"
rcParams["font.serif"] = ["Computer Modern"]
rcParams["hatch.color"] = "white"
rcParams["hatch.linewidth"] = 1.5

# === Increase font sizes ===
rcParams["font.size"] = 16         # base font size
rcParams["axes.titlesize"] = 20    # panel titles
rcParams["axes.labelsize"] = 18    # x labels
rcParams["xtick.labelsize"] = 14   # x tick labels
rcParams["legend.fontsize"] = 13   # legend text

# Reads the JSON results written by src/run_sensitivity.jl
plots_dir = os.path.dirname(os.path.abspath(__file__))
here = os.path.join(plots_dir, "..", "data", "tornado")

# Set True only for result files written before the OPEX fix in
# electrolyzer_struct.jl (fixed OPEX = 2% of total plant CAPEX per year).
# Results produced with the current code already include the correct OPEX.
LEGACY_OPEX = False

def load(fname):
    with open(os.path.join(here, fname)) as f:
        return json.load(f)

def objective(d):
    # The saved objectives used fixed OPEX = 2% of the annualized CAPEX
    # (0.02·CRF·λ_CAPEX_Plant·ϕ); electrolyzer_struct.jl now uses 2% of total
    # CAPEX per year (0.02·λ_CAPEX_Plant·ϕ). OPEX is a constant in the
    # objective, so the dispatch is unchanged and only the discounted
    # difference is added back (legacy result files only).
    if not LEGACY_OPEX:
        return d["objective_value"]
    el = d["el"]
    i, life = el["i"], el["ℓ"]
    crf = i * (1 + i)**life / ((1 + i)**life - 1)
    capex = el["λ_CAPEX_Plant"] * el["ϕ"]
    n_years = math.ceil(len(d["final_value_results"]["h"]) / 8760)
    disc = sum((1 + i)**-y for y in range(n_years))
    return d["objective_value"] + (0.02 * capex - 0.02 * crf * capex) * disc

def npv(d):
    capex = d["el"]["λ_CAPEX_Plant"] * d["el"]["ϕ"]
    return (-objective(d) - capex) / 1e6

def discounted_h2(d):
    # Σ_y (1+i)^-(y-1) Σ_{t in y} h[t], with the same 8760-hour year blocks
    # (last one partial) as formulation.jl
    h = d["final_value_results"]["h"]
    i = d["el"]["i"]
    n_years = math.ceil(len(h) / 8760)
    return sum(sum(h[y*8760:(y+1)*8760]) / (1 + i)**y for y in range(n_years))

def lcoh(d):
    # LCOH = (λ_CAPEX_Plant·ϕ + discounted costs) / discounted H2, where the
    # discounted costs equal λ_H·(discounted H2) + objective_value. Rebuilt from
    # the solution because JSONs saved before the formulation.jl fix stored an
    # LCOH that counted λ_CAPEX_Plant instead of λ_CAPEX_Plant·ϕ.
    el = d["el"]
    den = discounted_h2(d)
    return (el["λ_CAPEX_Plant"] * el["ϕ"] + el["λ_H"] * den + objective(d)) / den

# Parameter -> file suffix, and input values [LB, base, UB, units]
params = {
    'Startup Degradation':   ("dst", [0, 40.8, 122.4, r" $\mu$V/start"]),
    'Electrical Efficiency': ("eff", [60, 65, 70, r" \% LHV"]),
    'Operating Degradation': ("don", [1.0, 3.2, 5.4, r" $\mu$V/hr"]),
    'Stack Cost':            ("stk", [150, 250, 350, r" \$/kW"]),
    'Standby Load':          ("sb",  [1.0, 5.0, 10.0, r" \%"]),
}
variables = list(params)

baseline = load("baseline.JSON")
cases = {v: (load(f"low_{s}.JSON"), load(f"high_{s}.JSON")) for v, (s, _) in params.items()}

def deltas(metric):
    base = metric(baseline)
    low = np.array([metric(cases[v][0]) - base for v in variables])
    high = np.array([metric(cases[v][1]) - base for v in variables])
    return base, low, high

npv_base, npv_low, npv_high = deltas(npv)
lcoh_base, lcoh_low, lcoh_high = deltas(lcoh)

# Shared row order: largest NPV swing on top (LCOH gives the same order)
sort_idx = np.argsort(np.abs(npv_low) + np.abs(npv_high))
variables = [variables[i] for i in sort_idx]
npv_low, npv_high = npv_low[sort_idx], npv_high[sort_idx]
lcoh_low, lcoh_high = lcoh_low[sort_idx], lcoh_high[sort_idx]
stack_row = variables.index('Stack Cost')
y_pos = np.arange(len(variables))

fig, (ax_npv, ax_mid, ax_lcoh) = plt.subplots(
    1, 3, figsize=(16, 7.5), sharey=True,
    gridspec_kw={"width_ratios": [1, 0.8, 1], "wspace": 0.03})

def tornado(ax, base, low, high, ub_color, lb_color, xlabel, title):
    # Both bounds can land on the same side of the baseline (stack cost), so
    # draw the longer bar first to keep the shorter visible.
    for k in range(len(variables)):
        bars = [(high[k], ub_color, 'UB'), (low[k], lb_color, 'LB')]
        for width, color, bound in sorted(bars, key=lambda b: -abs(b[0])):
            hatch = "//" if (k == stack_row and bound == 'UB') else None
            ax.barh(y_pos[k], width, left=base, height=0.8, color=color, hatch=hatch,
                    edgecolor="white" if hatch else None, linewidth=0, zorder=2)
    ax.axvline(base, color='black', linestyle='-', linewidth=1, zorder=3)
    ax.grid(True, axis='x', linestyle='--', alpha=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(axis='y', left=False, right=False, labelleft=False)
    ax.set_xlabel(xlabel)
    ax.set_title(title)
    ax.legend(handles=[Patch(color=ub_color, label='Upper Bound'),
                       Patch(color=lb_color, label='Lower Bound')], loc='lower right')

tornado(ax_npv, npv_base, npv_low, npv_high, NPV_UB, NPV_LB,
        r'11-Year NPV ($\$$MM)', r'\textbf{Net Present Value}')
tornado(ax_lcoh, lcoh_base, lcoh_low, lcoh_high, LCOH_UB, LCOH_LB,
        r'11-Year LCOH ($\$/$kg H$_2$)', r'\textbf{Levelized Cost of Hydrogen}')

# Parameter names and [LB, base, UB] ranges in the middle column
ax_mid.axis('off')
for k, var in enumerate(variables):
    low, mid, high, units = params[var][1]
    mark = r"$^{\dagger}$" if var == 'Stack Cost' else ""
    ax_mid.text(0.5, y_pos[k] + 0.13, rf"\boldmath \textbf{{{var}}}{mark}",
                ha='center', va='bottom', fontsize=20)
    ax_mid.text(0.5, y_pos[k] - 0.05, rf"\textbf{{[{low}, {mid}, {high}]}}{units}",
                ha='center', va='top', fontsize=17)
ax_mid.set_ylim(-0.6, len(variables) - 0.4)

fig.subplots_adjust(left=0.02, right=0.98, bottom=0.11, top=0.93)
plt.savefig(os.path.join(plots_dir, "figures", "tornado_combined.pdf"))
print("Saved tornado_combined.pdf")
plt.show()
