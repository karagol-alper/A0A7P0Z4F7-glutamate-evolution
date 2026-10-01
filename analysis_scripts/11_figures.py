"""
Analysis 11 -- Figures for the revised manuscript.

Figure S2  branch support and topology reproducibility
Figure S3  AlphaFold3 model confidence (pLDDT / ipTM)
Figure S1  Chou-Fasman propensity in context, and motif chance expectation
"""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8,
    "axes.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8, "figure.dpi": 300,
})

OK, WARN, BAD, GREY = "#2b7a4b", "#d99a00", "#b3331f", "#888888"

# =====================================================================
# Figure R1 -- branch support
# =====================================================================
sup = pd.read_csv("out/TableS11_node_support.csv")
rec = pd.read_csv("out/TableS6_split_recovery.csv")

fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3))

ax = axes[0]
s = sup.sort_values("bootstrap_pct")
cols = [BAD if v < 50 else (WARN if v < 70 else OK) for v in s.bootstrap_pct]
ax.barh(np.arange(len(s)), s.bootstrap_pct, color=cols, height=0.72)
ax.set_yticks(np.arange(len(s)))
labels = []
for _, r in s.iterrows():
    tag = r.iqtree_node + (" *" if r.contains_A0A7P0Z4F7 else "")
    labels.append(tag)
ax.set_yticklabels(labels, fontsize=7)
ax.axvline(70, ls="--", lw=0.8, color="k")
ax.axvline(50, ls=":", lw=0.8, color=GREY)
ax.set_xlabel("Bootstrap support (%), 1000 replicates")
ax.set_xlim(0, 105)
ax.set_title("a  Branch support, ML tree (LG+G4)", loc="left", fontsize=8.5, weight="bold")
ax.text(72, 0.2, "70%", fontsize=6.5)
ax.legend(handles=[Patch(color=OK, label="$\\geq$70%"),
                   Patch(color=WARN, label="50-69%"),
                   Patch(color=BAD, label="<50%")],
          fontsize=6.5, loc="lower right", frameon=False)

ax = axes[1]
piv = rec.pivot_table(index="clade", columns="model", values="recovery_frequency",
                      fill_value=0)
bins = [(1.0, 1.0, "10/10"), (0.7, 0.99, "7-9/10"), (0.4, 0.69, "4-6/10"),
        (0.01, 0.39, "1-3/10")]
models = list(piv.columns)
counts = {m: [int(((piv[m] >= lo) & (piv[m] <= hi)).sum()) for lo, hi, _ in bins]
          for m in models}
x = np.arange(len(bins))
w = 0.38
ax.bar(x - w / 2, counts[models[0]], w, label=models[0], color="#3b6ea8")
ax.bar(x + w / 2, counts[models[1]], w, label=models[1], color="#a8683b")
ax.set_xticks(x)
ax.set_xticklabels([b[2] for b in bins], fontsize=7)
ax.set_xlabel("Searches in which the bipartition was recovered")
ax.set_ylabel("Number of bipartitions")
ax.set_title("b  Topology reproducibility", loc="left", fontsize=8.5, weight="bold")
ax.legend(fontsize=6.5, frameon=False)
ax.text(0.56, 0.72,
        "clade uniting A0A7P0Z4F7 with the\nmammalian EAA1 sequences:\n0/10 under both models",
        transform=ax.transAxes, fontsize=6.5, color=BAD, ha="center",
        bbox=dict(boxstyle="round,pad=0.35", fc="white", ec=BAD, lw=0.7))

fig.tight_layout()
fig.savefig("fig/FigureS2_branch_support.png", bbox_inches="tight")
fig.savefig("fig/FigureS2_branch_support.pdf", bbox_inches="tight")
plt.close(fig)
print("wrote fig/FigureS2_branch_support.png")

# =====================================================================
# Figure R2 -- AlphaFold3 confidence
# =====================================================================
af = pd.read_csv("out/TableS7_alphafold_confidence.csv")
af["label"] = af.assembly + "\n(" + af.state + ")"
af = af.sort_values("mean_pLDDT")

fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6))

ax = axes[0]
cols = [BAD if v < 50 else (WARN if v < 70 else OK) for v in af.mean_pLDDT]
ax.barh(np.arange(len(af)), af.mean_pLDDT, color=cols, height=0.72)
ax.set_yticks(np.arange(len(af)))
ax.set_yticklabels(af.label, fontsize=6.2)
ax.axvline(70, ls="--", lw=0.9, color="k")
ax.axvline(50, ls=":", lw=0.9, color=GREY)
ax.set_xlabel("Mean pLDDT (top-ranked model)")
ax.set_xlim(0, 105)
ax.set_title("a  AlphaFold3 per-atom confidence", loc="left", fontsize=8.5, weight="bold")
ax.legend(handles=[Patch(color=OK, label="$\\geq$70 confident"),
                   Patch(color=WARN, label="50-69 low"),
                   Patch(color=BAD, label="<50 very low")],
          fontsize=6.3, loc="lower right", frameon=True, framealpha=0.95,
          edgecolor="none")

ax = axes[1]
multi = af.dropna(subset=["iptm"])
cols = [BAD if v < 0.5 else (WARN if v < 0.8 else OK) for v in multi.iptm]
ax.barh(np.arange(len(multi)), multi.iptm, color=cols, height=0.72)
ax.set_yticks(np.arange(len(multi)))
ax.set_yticklabels(multi.label, fontsize=6.2)
ax.axvline(0.8, ls="--", lw=0.9, color="k")
ax.axvline(0.6, ls=":", lw=0.9, color=GREY)
ax.set_xlabel("ipTM (interface confidence)")
ax.set_xlim(0, 1.0)
ax.set_title("b  Interface confidence, oligomers", loc="left", fontsize=8.5, weight="bold")

fig.tight_layout()
fig.savefig("fig/FigureS3_alphafold_confidence.png", bbox_inches="tight")
fig.savefig("fig/FigureS3_alphafold_confidence.pdf", bbox_inches="tight")
plt.close(fig)
print("wrote fig/FigureS3_alphafold_confidence.png")

# =====================================================================
# Figure R3 -- Chou-Fasman in context + motif statistics
# =====================================================================
win = pd.read_csv("out/TableS13_EAA1_window_propensities.csv")
cf = json.load(open("out/cf_context_summary.json"))
cfs = pd.read_csv("out/TableS12_chou_fasman.csv")

fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.9))

ax = axes[0]
ax.hist(win.P_beta, bins=40, color="#9fb8d4", edgecolor="white", linewidth=0.3)
ax.axvline(cf["isoform_P_beta"], color=BAD, lw=1.6)
ax.set_xlabel("Mean $P_\\beta$, 22-aa window")
ax.set_ylabel("Windows in canonical EAA1")
ax.set_title("a  Isoform in context", loc="left", fontsize=8.5, weight="bold")
ax.annotate(f"isoform\n{cf['isoform_P_beta']:.3f}\n({cf['isoform_P_beta_percentile']:.0f}th pct)",
            xy=(cf["isoform_P_beta"], ax.get_ylim()[1] * 0.72),
            xytext=(cf["isoform_P_beta"] + 0.13, ax.get_ylim()[1] * 0.74),
            fontsize=6.3, color=BAD,
            arrowprops=dict(arrowstyle="-", color=BAD, lw=0.8))

ax = axes[1]
sel = cfs[cfs.sequence_label.str.contains("motif|A0A7P0Z4F7|aegyptiacus|melas")]
y = np.arange(len(sel))
ax.barh(y - 0.2, sel.mean_P_alpha, 0.38, label="$P_\\alpha$", color="#c0564a")
ax.barh(y + 0.2, sel.mean_P_beta, 0.38, label="$P_\\beta$", color="#3b6ea8")
ax.axvline(1.0, ls=":", lw=0.9, color="k")
ax.set_yticks(y)
ax.set_yticklabels(["WLDSLLAIDA", "A0A7P0Z4F7\n(22 aa)", "R. aegyptiacus", "G. melas"],
                   fontsize=6.3)
ax.set_xlim(0.8, 1.25)
ax.set_xlabel("Mean propensity")
ax.set_title("b  Both states favoured", loc="left", fontsize=8.5, weight="bold")
ax.legend(fontsize=6.3, frameon=True, framealpha=0.95, edgecolor="none",
          loc="upper left")

ax = axes[2]
cats = ["WLDSLLAIDA\n(10 aa)", "full isoform\n(22 aa)"]
expected = [0.254, 2.45e-16]
ax.bar([0, 1], [max(e, 1e-18) for e in expected], color=["#9fb8d4", "#2b7a4b"], width=0.55)
ax.set_yscale("log")
ax.set_xticks([0, 1])
ax.set_xticklabels(cats, fontsize=6.3)
ax.set_ylabel("Expected exact copies in nr")
ax.axhline(1, ls="--", lw=0.9, color="k")
ax.set_title("c  Chance expectation", loc="left", fontsize=8.5, weight="bold")
ax.text(0, 0.9, "0.25", ha="center", fontsize=6.3)
ax.text(1, 6e-16, "$2\\times10^{-16}$", ha="center", fontsize=6.3)
ax.set_ylim(1e-18, 1e2)

fig.tight_layout()
fig.savefig("fig/FigureS1_propensity_and_motif.png", bbox_inches="tight")
fig.savefig("fig/FigureS1_propensity_and_motif.pdf", bbox_inches="tight")
plt.close(fig)
print("wrote fig/FigureS1_propensity_and_motif.png")
