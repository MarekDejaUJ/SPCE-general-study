import csv
import glob
import os
import statistics as st

import sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RES = os.path.join(ROOT, "results")
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(ROOT, "paper")
DATA = os.path.join(OUT, "data")
FIG = os.path.join(OUT, "figures")
os.makedirs(DATA, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

RULES = ["matched", "differenced", "early", "combined", "combined_early", "calibrated", "calibrated_early", "did"]
LIMIT = 0.075
SELECTION = ["level", "shock_in", "shock_out", "trend", "unobserved", "level_shock"]
DESIGNS = ["complete", "block", "cluster"]


def load(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def parse(cell):
    p = cell.split("_")
    fam = p[2]
    n1 = int(p[3][1:])
    tpre = int(p[5][1:])
    rest = "_".join(p[6:])
    for eff in ["constant", "heterogeneous", "dynamic"]:
        if "_" + eff + "_" in "_" + rest + "_":
            mech = rest.split("_" + eff)[0]
            delta = float(rest.split("_d")[-1])
            return fam, n1, tpre, mech, eff, delta
    raise ValueError(cell)


def upper(r, rule):
    return float(r["rej_" + rule]) + 1.96 * float(r["mcse_" + rule])


def write(name, header, rows):
    with open(os.path.join(DATA, name), "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


theory = load(os.path.join(RES, "simulation", "summary_theory.csv"))
theory11 = {r["cell"]: r for r in load(os.path.join(RES, "simulation_v1.1", "summary_theory.csv"))}
null1 = load(os.path.join(RES, "simulation", "summary_null1.csv"))
effect1 = load(os.path.join(RES, "simulation", "summary_effect1.csv"))

rows = []
for r in theory:
    fam, n1, tpre, mech, eff, delta = parse(r["cell"])
    u = theory11[r["cell"]]
    row = [n1, tpre, mech]
    for rule in RULES:
        row += ["%.3f" % float(r["rej_" + rule]), "%.4f" % float(r["mcse_" + rule]), int(upper(r, rule) <= LIMIT)]
    row += ["%.3f" % float(u["rej_differenced"]), "%.4f" % float(u["mcse_differenced"]), int(upper(u, "differenced") <= LIMIT)]
    row += ["%.3f" % float(r["bias_differenced"]), "%.3f" % float(r["bias_early"]), "%.3f" % float(r["bias_matched"])]
    rows.append(row)
order = {m: i for i, m in enumerate(["complete", "level", "shock_in", "shock_out", "level_shock", "trend"])}
rows.sort(key=lambda x: (x[0], x[1], order[x[2]]))
header = ["n1", "T_pre", "assignment"]
for rule in RULES + ["differenced_uncentred"]:
    header += [rule, "mcse_" + rule, "valid_" + rule]
header += ["bias_differenced", "bias_early", "bias_matched"]
write("theory_block.csv", header, rows)

summary = []
for rule in RULES:
    sel = [r for r in null1 if parse(r["cell"])[3] in SELECTION]
    des = [r for r in null1 if parse(r["cell"])[3] in DESIGNS]
    tie = [r for r in effect1 if parse(r["cell"])[3] == "complete" and parse(r["cell"])[4] == "constant" and parse(r["cell"])[5] in (0.25, 0.5)]
    summary.append([rule, sum(upper(r, rule) <= LIMIT for r in sel), len(sel), sum(upper(r, rule) <= LIMIT for r in des), len(des),
                    "%.3f" % st.mean(float(r["rej_" + rule]) for r in tie), len(tie)])
write("robustness_rules.csv", ["rule", "valid_selection", "selection_cells", "valid_design", "design_cells", "power_tiebreak", "tiebreak_cells"], summary)

bymech = []
for mech in DESIGNS + SELECTION:
    cells = [r for r in null1 if parse(r["cell"])[3] == mech]
    bymech.append([mech, len(cells)] + [sum(upper(r, rule) <= LIMIT for r in cells) for rule in RULES])
write("robustness_by_assignment.csv", ["assignment", "cells"] + ["valid_" + r for r in RULES], bymech)

window = []
for tpre in (6, 12):
    for part, mechs in (("selection", SELECTION), ("design", DESIGNS)):
        cells = [r for r in null1 if parse(r["cell"])[1] == 10 and parse(r["cell"])[2] == tpre and parse(r["cell"])[3] in mechs]
        window.append([10, tpre, part, len(cells)] + [sum(upper(r, rule) <= LIMIT for r in cells) for rule in RULES])
write("window_length.csv", ["n1", "T_pre", "assignments", "cells"] + ["valid_" + r for r in RULES], window)

groups = [("complete", "constant", 0.25), ("complete", "constant", 0.5), ("level", "constant", 0.5),
          ("level_shock", "constant", 0.5), ("block", "constant", 0.5), ("cluster", "constant", 0.5)]
power = []
for mech, eff, d in groups:
    cells = [r for r in effect1 if parse(r["cell"])[3] == mech and parse(r["cell"])[4] == eff and parse(r["cell"])[5] == d
             and parse(r["cell"])[0] in ("gaussian", "counts") and parse(r["cell"])[1] in (10, 30)]
    power.append([mech, "%.2f" % d, len(cells)] + ["%.3f" % st.mean(float(r["rej_" + rule]) for r in cells) for rule in RULES])
write("power_groups.csv", ["assignment", "delta", "cells"] + RULES, power)

est = [r for r in effect1 if parse(r["cell"])[3] == "complete" and parse(r["cell"])[4] == "constant" and parse(r["cell"])[0] == "gaussian"]
estim = []
for r in est:
    fam, n1, tpre, mech, eff, delta = parse(r["cell"])
    estim.append([fam, n1, "%.2f" % delta] + ["%.3f" % float(r[k]) for k in
                  ["bias_matched", "bias_differenced", "bias_early", "rmse_matched", "rmse_differenced", "rmse_early",
                   "cover_matched", "cover_differenced", "cover_early", "cover_union", "cover_union_early"]])
estim.sort(key=lambda x: (x[1], x[2]))
write("estimation_gaussian_complete.csv", ["family", "n1", "delta", "bias_matched", "bias_differenced", "bias_early",
      "rmse_matched", "rmse_differenced", "rmse_early", "cover_matched", "cover_differenced", "cover_early",
      "cover_union", "cover_union_early"], estim)

agg = [r for r in effect1 if parse(r["cell"])[3] == "complete" and parse(r["cell"])[4] == "constant"]
arow = [[k, "%.3f" % st.mean(float(r[k]) for r in agg), len(agg)] for k in
        ["bias_matched", "bias_differenced", "bias_early", "bias_did", "rmse_matched", "rmse_differenced", "rmse_early",
         "rmse_did", "cover_matched", "cover_differenced", "cover_early", "cover_union", "cover_union_early"]]
arow.append(["max_abs_bias", "%.4f" % max(abs(float(r[k])) for r in agg for k in
             ["bias_matched", "bias_differenced", "bias_early", "bias_did"]), len(agg)])
write("estimation_complete.csv", ["measure", "mean_over_cells", "cells"], arow)

plan = {}
for f in glob.glob(os.path.join(RES, "simulation", "planning", "*", "*.csv")):
    for r in load(f):
        fam = "counts" if "_counts_" in r["cell"] else "gaussian"
        n1 = int(r["cell"].split("_n")[1].split("_")[0])
        plan.setdefault((fam, n1, r["rule"], float(r["delta"])), []).append(float(r["rate"]))
real = {}
truth = {}
mean_truth = {r["cell"]: float(r["mean_truth"]) for r in load(os.path.join(RES, "simulation", "effect1_truth.csv"))}
for r in effect1:
    fam, n1, tpre, mech, eff, delta = parse(r["cell"])
    if mech == "complete" and eff == "constant":
        real[(fam, n1, delta)] = r
        truth[(fam, n1, delta)] = mean_truth[r["cell"]]
prow = []
for fam in ["gaussian", "counts"]:
    for n1 in [10, 30]:
        for d in [0.1, 0.25, 0.5]:
            for rule in ["matched", "combined", "combined_early"]:
                v = plan[(fam, n1, rule, d)]
                e = real[(fam, n1, d)]
                prow.append([fam, n1, "%.2f" % d, rule, "%.3f" % st.mean(v), "%.3f" % st.pstdev(v), len(v),
                             "%.3f" % float(e["rej_" + rule]), "%.4f" % float(e["mcse_" + rule]), "%.3f" % truth[(fam, n1, d)]])
write("planning_validation.csv", ["family", "n1", "delta", "rule", "planned_mean", "planned_sd", "panels",
      "realized", "mcse_realized", "mean_effect_analysis_scale"], prow)

TAB = os.path.join(OUT, "tables")
os.makedirs(TAB, exist_ok=True)
NAMES = {"matched": "Matched", "differenced": "Differenced", "early": "Early-baseline", "combined": "Combined",
         "combined_early": "Combined early", "calibrated": "Calibrated", "calibrated_early": "Calibrated early",
         "did": "DiD-RI"}
ANAMES = {"complete": "Random", "block": "Block design", "cluster": "Cluster design", "level": "Level",
          "shock_in": "Last-year shock", "shock_out": "First-year shock", "trend": "Trend",
          "unobserved": "Emerging factor", "level_shock": "Level and shock"}
RT = ["matched", "differenced", "early", "combined", "combined_early", "calibrated", "calibrated_early", "did"]
HEAD = " & ".join(["Assignment"] + [NAMES[r] for r in RT]) + r" \\"


def tex(name, lines):
    with open(os.path.join(TAB, name), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")


lines = [r"\resizebox{\textwidth}{!}{%", r"\begin{tabular}{@{}l" + "r" * len(RT) + "@{}}", r"\toprule", HEAD, r"\midrule"]
for b in bymech:
    lines.append(" & ".join([ANAMES[b[0]]] + [str(v) for v in b[2:]]) + r" \\")
    if b[0] == "cluster":
        lines.append(r"\midrule")
tot = {r[0]: r for r in summary}
lines += [r"\midrule", " & ".join(["Selection, of 72"] + [str(tot[r][1]) for r in RT]) + r" \\",
          " & ".join(["Power, random"] + [tot[r][5] for r in RT]) + r" \\", r"\bottomrule", r"\end{tabular}}"]
tex("tab-robustness.tex", lines)

lines = [r"\resizebox{\textwidth}{!}{%", r"\begin{tabular}{@{}lr" + "r" * len(RT) + "@{}}", r"\toprule",
         " & ".join(["Assignment", "Effect"] + [NAMES[r] for r in RT]) + r" \\", r"\midrule"]
for p in power:
    lines.append(" & ".join([ANAMES[p[0]], p[1]] + p[3:]) + r" \\")
lines += [r"\bottomrule", r"\end{tabular}}"]
tex("tab-power.tex", lines)

idx = {h: i for i, h in enumerate(header)}
TR = RULES + ["differenced_uncentred"]
TN = dict(NAMES, differenced_uncentred="Uncentred")
lines = [r"\resizebox{\textwidth}{!}{%", r"\begin{tabular}{@{}rrl" + "r" * len(TR) + "@{}}", r"\toprule",
         " & ".join(["$n_1$", "$T_0$", "Assignment"] + [TN[r] for r in TR]) + r" \\", r"\midrule"]
prev = None
for r in rows:
    if prev is not None and (r[0], r[1]) != prev:
        lines.append(r"\addlinespace")
    prev = (r[0], r[1])
    vals = []
    for rule in TR:
        v = r[idx[rule]]
        vals.append(v if r[idx["valid_" + rule]] == 1 else r"\textbf{" + v + "}")
    lines.append(" & ".join([str(r[0]), str(r[1]), ANAMES[r[2]]] + vals) + r" \\")
lines += [r"\bottomrule", r"\end{tabular}}"]
tex("tab-theory-full.tex", lines)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "serif", "font.size": 8, "axes.linewidth": 0.6, "pdf.fonttype": 42})
SHOW = [("matched", "Matched", "o", "#4C72B0"), ("differenced_uncentred", "Differenced, uncentred fit", "v", "#999999"),
        ("differenced", "Differenced", "s", "#55A868"), ("early", "Early-baseline", "D", "#8172B2"),
        ("combined", "Combined", "^", "#C44E52"), ("combined_early", "Combined early", "P", "#DD8452")]
MECH = ["complete", "level", "shock_in", "shock_out", "level_shock"]
LABEL = {"complete": "Random", "level": "Level", "shock_in": "Last-year shock", "shock_out": "First-year shock",
         "level_shock": "Level and shock"}
idx = {h: i for i, h in enumerate(header)}
fig, axes = plt.subplots(1, 3, figsize=(6.3, 3.0), sharey=True)
for ax, n1 in zip(axes, [10, 30, 100]):
    sub = {r[2]: r for r in rows if r[0] == n1 and r[1] == 6}
    ax.axhspan(0, LIMIT, color="#eeeeee", zorder=0)
    ax.axhline(0.05, color="#777777", lw=0.5, ls=":")
    for k, (rule, lab, mk, col) in enumerate(SHOW):
        xs = [i + (k - 2.5) * 0.12 for i in range(len(MECH))]
        ys = [float(sub[m][idx[rule]]) for m in MECH]
        ax.scatter(xs, ys, marker=mk, s=14, color=col, label=lab, zorder=3, linewidths=0.3, edgecolors="white")
    ax.set_xticks(range(len(MECH)))
    ax.set_xticklabels([LABEL[m] for m in MECH], fontsize=6, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_title("%d treated units" % n1, fontsize=8)
    ax.set_ylim(0, 0.78)
    ax.set_yticks([0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
axes[0].set_ylabel("Rejection rate without an effect")
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=6, fontsize=6.5, frameon=False, handletextpad=0.2, columnspacing=0.8)
fig.tight_layout(rect=(0, 0.08, 1, 1))
fig.savefig(os.path.join(FIG, "fig-theory.pdf"))
APP = os.path.join(RES, "application")
amain = load(os.path.join(APP, "main.csv"))
write("application_main.csv", list(amain[0].keys()), [list(r.values()) for r in amain])
ayear = load(os.path.join(APP, "yearly.csv"))
write("application_yearly.csv", list(ayear[0].keys()), [list(r.values()) for r in ayear])
panel = load(os.path.join(ROOT, "code", "application", "results", "panel.csv")) if os.path.exists(os.path.join(ROOT, "code", "application", "results", "panel.csv")) else load(os.path.join(APP, "panel.csv"))
ycols = [k for k in panel[0] if k.startswith("y")]
means = []
for y in ycols:
    t = [float(r[y]) for r in panel if r["treated"] == "1"]
    c = [float(r[y]) for r in panel if r["treated"] == "0"]
    means.append([int(y[1:]), "%.2f" % st.mean(t), "%.2f" % st.mean(c), "%.2f" % (st.mean(t) - st.mean(c)), len(t), len(c)])
write("application_means.csv", ["year", "mean_expanding", "mean_nonexpanding", "difference", "n_expanding", "n_nonexpanding"], means)

fig, axes = plt.subplots(1, 2, figsize=(6.3, 2.6))
ax = axes[0]
yrs = [m[0] for m in means]
ax.plot(yrs, [float(m[1]) for m in means], marker="o", ms=3, lw=1, color="#C44E52", label="Expanding in 2014 (22)")
ax.plot(yrs, [float(m[2]) for m in means], marker="s", ms=3, lw=1, color="#4C72B0", label="Not expanding (16)")
ax.axvline(2013.5, color="#777777", lw=0.5, ls=":")
ax.set_xlabel("Year")
ax.set_ylabel("Insured, percent (state mean)")
ax.legend(fontsize=6.5, frameon=False, loc="upper left")
ax = axes[1]
CMP = [("matched", "Matched", "o", "#4C72B0", -0.2), ("differenced", "Differenced", "s", "#55A868", 0.0),
       ("early", "Early-baseline", "D", "#8172B2", 0.2)]
for comp, lab, mk, col, off in CMP:
    sub = [r for r in ayear if r["comparison"] == comp]
    xs = [int(r["year"]) + off for r in sub]
    es = [float(r["estimate"]) for r in sub]
    lo = [float(r["estimate"]) - float(r["ci_lo"]) for r in sub]
    hi = [float(r["ci_hi"]) - float(r["estimate"]) for r in sub]
    ax.errorbar(xs, es, yerr=[lo, hi], fmt=mk, ms=3, lw=0.8, color=col, label=lab, capsize=1.5)
ax.axhline(0, color="#777777", lw=0.5)
ax.set_xlabel("Year")
ax.set_ylabel("Estimated effect, percentage points")
ax.set_ylim(-3.5, 15)
ax.legend(fontsize=6.5, frameon=False, loc="lower center", ncol=3, handletextpad=0.2, columnspacing=0.8)
for a in axes:
    a.spines["top"].set_visible(False)
    a.spines["right"].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig-application.pdf"))

print("written", sorted(os.listdir(DATA)), "and fig-theory.pdf")
