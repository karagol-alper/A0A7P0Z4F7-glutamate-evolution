"""
Redraw the three main manuscript figures.

Figure 1  (a) BLAST clustering of the significant and borderline hits, annotated
              with E-values;  (b) Chou-Fasman beta propensity across aligned
              residues, with thresholds shown.
Figure 2  (a) ML tree with SH-aLRT / bootstrap at every branch;
          (b-d) ancestral monomer models coloured by pLDDT.
Figure 3  (a) WLDSLLAIDA monomer; (b) octamer by chain; (c) octamer by pLDDT.

Reviewer 3's Figure 1 requests are implemented: panels share a left margin, the
legend uses solid colour patches, "(smooth)" is removed from the plot, and the
isoform series carries its accession.
"""
import re

import dendropy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.cm import ScalarMappable
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import structviz as sv

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8,
    "axes.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 300,
})

CF = {
    "E": (1.51, 0.37), "M": (1.45, 1.05), "A": (1.42, 0.83), "L": (1.21, 1.30),
    "K": (1.16, 0.74), "F": (1.13, 1.38), "Q": (1.11, 1.10), "W": (1.08, 1.37),
    "I": (1.08, 1.60), "V": (1.06, 1.70), "D": (1.01, 0.54), "H": (1.00, 0.87),
    "R": (0.98, 0.93), "T": (0.83, 1.19), "S": (0.77, 0.75), "C": (0.70, 1.19),
    "Y": (0.69, 1.47), "N": (0.67, 0.89), "P": (0.57, 0.55), "G": (0.57, 0.75),
}

af = pd.read_csv("out/TableS7_alphafold_confidence.csv")
anc = pd.read_csv("out/TableS8_ancestral_reliability.csv")


def af_val(assembly, state, col):
    r = af[(af.assembly == assembly) & (af.state == state)]
    return float(r.iloc[0][col])


def read_fasta(p):
    d, n = {}, None
    for ln in open(p):
        ln = ln.strip()
        if ln.startswith(">"):
            n = ln[1:].split()[0]
            d[n] = ""
        elif ln:
            d[n] += ln
    return d


# =====================================================================
# Figure 1
# =====================================================================
TIPS = {
    "solute carrier family 1 member 3 [Rousettus aegyptiacus]":
        ("KAF6442292.1", "Rousettus aegyptiacus", "2.4 × 10$^{-12}$", True),
    "solute carrier family 1 member 3 [Phyllostomus discolor]":
        ("KAF6127198.1", "Phyllostomus discolor", "3.8 × 10$^{-11}$", True),
    "excitatory amino acid transporter 1 [Globicephala melas]":
        ("XP_030699506.1", "Globicephala melas", "2.9 × 10$^{-10}$", True),
    "excitatory amino acid transporter 1 [Myotis lucifugus]":
        ("XP_014312525.2", "Myotis lucifugus", "0.70", False),
    "TPA: alpha/beta hydrolase [Chthoniobacterales bacterium]":
        ("HZE12409.1", "Chthoniobacterales bacterium", "0.71", False),
    "A0A7P0Z4F7": ("A0A7P0Z4F7", "Homo sapiens (query)", "—", None),
}

tree = dendropy.Tree.get(path="/home/claude/repo/BLAST/evaluebelow1.nwk",
                         schema="newick", preserve_underscores=True)


def layout(t):
    """Cladogram coordinates: y by leaf order, x by node depth."""
    ypos, xpos = {}, {}
    leaves = list(t.leaf_node_iter())
    for i, nd in enumerate(leaves):
        ypos[nd] = len(leaves) - 1 - i
    for nd in t.postorder_node_iter():
        if not nd.is_leaf():
            ypos[nd] = np.mean([ypos[c] for c in nd.child_nodes()])
    maxdepth = max(nd.level() for nd in t.leaf_node_iter())
    for nd in t.preorder_node_iter():
        xpos[nd] = nd.level()
    for nd in t.leaf_node_iter():
        xpos[nd] = maxdepth
    return xpos, ypos, maxdepth


fig = plt.figure(figsize=(7.2, 5.4))
gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.05], hspace=0.42,
                      left=0.015, right=0.985, top=0.95, bottom=0.08)

# ---- panel a: clustering with E-values
axa = fig.add_subplot(gs[0])
xp, yp, maxd = layout(tree)
for nd in tree.preorder_node_iter():
    if nd.parent_node is None:
        continue
    p = nd.parent_node
    axa.plot([xp[p], xp[p]], [yp[p], yp[nd]], color="#333333", lw=1.0,
             solid_capstyle="round")
    axa.plot([xp[p], xp[nd]], [yp[nd], yp[nd]], color="#333333", lw=1.0,
             solid_capstyle="round")

for nd in tree.leaf_node_iter():
    acc, org, ev, sig = TIPS[nd.taxon.label]
    y = yp[nd]
    is_query = acc == "A0A7P0Z4F7"
    col = "#1a7f37" if is_query else "#222222"
    weight = "bold" if is_query else "normal"
    axa.plot([maxd], [y], "o" if not is_query else "D", ms=6.0 if is_query else 5.2,
             mfc="#1a7f37" if is_query else ("#2b7a4b" if sig else "#b3331f"),
             mec="white", mew=0.7, zorder=3)
    axa.text(maxd + 0.22, y, f"{acc}", fontsize=7.4, va="center",
             color=col, weight=weight)
    axa.text(maxd + 2.05, y, org, fontsize=7.0, va="center", style="italic",
             color="#444444")
    axa.text(maxd + 5.15, y, ev, fontsize=7.0, va="center", color=col,
             ha="right")

axa.text(maxd + 0.22, len(TIPS) - 0.45, "Accession", fontsize=7.2, weight="bold")
axa.text(maxd + 2.05, len(TIPS) - 0.45, "Organism", fontsize=7.2, weight="bold")
axa.text(maxd + 5.15, len(TIPS) - 0.45, "E-value", fontsize=7.2, weight="bold",
         ha="right")
axa.set_xlim(-0.15, maxd + 5.35)
axa.set_ylim(-0.6, len(TIPS) - 0.15)
axa.axis("off")
axa.set_title("a", loc="left", fontsize=10, weight="bold", x=-0.005, y=1.0)
axa.legend(handles=[
    Patch(facecolor="#2b7a4b", edgecolor="none", label="significant (E < 10$^{-5}$)"),
    Patch(facecolor="#b3331f", edgecolor="none", label="not significant (E ≥ 0.7)"),
    Line2D([], [], marker="D", ls="none", mfc="#1a7f37", mec="white",
           ms=5, label="query isoform")],
    fontsize=6.6, frameon=False, loc="lower right", ncol=3,
    bbox_to_anchor=(1.0, -0.14), handlelength=1.0, columnspacing=1.1)

# ---- panel b: Chou-Fasman beta propensity across aligned residues
axb = fig.add_subplot(gs[1])
aln = read_fasta("data/aln.fa")
SERIES = [
    ("SLC1A3-252", "A0A7P0Z4F7", "#C44E52", 2.0, 3.4),
    ("KAF6442292.1", "KAF6442292.1  (R. aegyptiacus)", "#4C72B0", 1.2, 1.9),
    ("KAF6127198.1", "KAF6127198.1  (P. discolor)", "#55A868", 1.2, 1.9),
    ("XP_030699506.1", "XP_030699506.1  (G. melas)", "#8172B3", 1.2, 1.9),
]
WIN = 7
for key, label, colr, lw, ms in SERIES:
    a = aln[key]
    cols = [i for i, c in enumerate(a) if c != "-"]
    seq = a.replace("-", "")
    raw = np.array([CF[c][1] for c in seq])
    sm = np.convolve(raw, np.ones(WIN) / WIN, mode="same")
    # edge correction for the running mean
    for i in range(len(sm)):
        lo, hi = max(0, i - WIN // 2), min(len(raw), i + WIN // 2 + 1)
        sm[i] = raw[lo:hi].mean()
    xs = np.array(cols, dtype=float) + 1
    ys = sm.astype(float)
    # insert breaks where the alignment has a gap, so lines are not drawn across gaps
    xb, yb = [], []
    for j in range(len(xs)):
        if j and xs[j] - xs[j - 1] > 1:
            xb.append(np.nan); yb.append(np.nan)
        xb.append(xs[j]); yb.append(ys[j])
    axb.plot(xb, yb, color=colr, lw=lw, marker="o", ms=ms, mec="none",
             alpha=0.95, zorder=3 if key == "SLC1A3-252" else 2)

axb.axhspan(0, 1.00, color="#f2f2f2", zorder=0)
axb.axhline(1.00, color="#888888", lw=0.8, ls=":")
axb.axhline(1.05, color="#333333", lw=0.9, ls="--")
axb.text(47.9, 1.05, "1.05  sheet-former", fontsize=6.0, va="bottom",
         ha="left", color="#333333", clip_on=False)
axb.text(47.9, 1.00, "1.00  indifference", fontsize=6.0, va="top", ha="left",
         color="#888888", clip_on=False)
axb.axvspan(17, 26, color="#ffe9b0", alpha=0.75, zorder=0)
axb.text(21.5, 1.56, "WLDSLLAIDA", fontsize=7, ha="center", color="#8a6d1f",
         weight="bold")

axb.set_xlabel("Position in the 47-column alignment")
axb.set_ylabel("β-sheet propensity, P$_\\beta$")
axb.set_xlim(0.5, 47.5)
axb.set_ylim(0.52, 1.70)
handles = [Patch(facecolor=c, edgecolor="none", label=l)
           for _, l, c, _, _ in SERIES]
axb.legend(handles=handles, fontsize=6.6, frameon=False, loc="lower left",
           ncol=2, handlelength=1.1, columnspacing=1.2,
           bbox_to_anchor=(0.005, 0.005))
axb.set_title("b", loc="left", fontsize=10, weight="bold", x=-0.005)

fig.savefig("fig/Figure1_redrawn.png", bbox_inches="tight")
fig.savefig("fig/Figure1_redrawn.pdf", bbox_inches="tight")
plt.close(fig)
print("wrote fig/Figure1_redrawn.png")

# =====================================================================
# Figure 2
# =====================================================================
TAXA = dendropy.TaxonNamespace()
ml = dendropy.Tree.get(path="data/aln.fa.treefile", schema="newick",
                       taxon_namespace=TAXA, preserve_underscores=True)

SHORT = {
    "MDP6384877.1": "DUF1800 bacterium", "MDP6738567.1": "DUF1800 bacterium",
    "HJM58404.1": "DUF1800 bacterium", "MBJ76451.1": "DUF1800 bacterium",
    "HEY3684526.1": "acyl-CoA dehydrogenase-like", "MBK8207561.1": "bacterial hypothetical",
    "HRG14368.1": "bacterial hypothetical", "MEQ1896612.1": "methyltransferase-like",
    "HET9369145.1": "PheRS-like", "MCC6555347.1": "α-proteobacterial hypothetical",
    "WP_209430687.1": "trehalase glycosidase", "EYF00298.1": "actinobacterial hypothetical",
    "WP_231512010.1": "actinobacterial hypothetical", "HZE12409.1": "α/β hydrolase",
    "XP_014312525.2": "EAA1, M. lucifugus", "KAF6127198.1": "EAA1, P. discolor",
    "SLC1A3-252": "A0A7P0Z4F7  (query)", "KAF6442292.1": "EAA1, R. aegyptiacus",
    "XP_030699506.1": "EAA1, G. melas",
}

fig = plt.figure(figsize=(7.2, 7.0))
gs = fig.add_gridspec(2, 3, height_ratios=[1.55, 1.0], hspace=0.30, wspace=0.06,
                      left=0.02, right=0.92, top=0.96, bottom=0.10)

axt = fig.add_subplot(gs[0, :])
xp, yp, maxd = layout(ml)
for nd in ml.preorder_node_iter():
    if nd.parent_node is None:
        continue
    p = nd.parent_node
    bs = 100.0
    if nd.label:
        m = re.match(r"Node\d+/([\d.]+)/([\d.]+)", nd.label)
        if m:
            bs = float(m.group(2))
    style = "-" if bs >= 50 else "--"
    col = "#2b7a4b" if bs >= 70 else ("#d99a00" if bs >= 50 else "#b3331f")
    if nd.is_leaf():
        col, style = "#555555", "-"
    axt.plot([xp[p], xp[p]], [yp[p], yp[nd]], color=col, lw=1.1, ls=style)
    axt.plot([xp[p], xp[nd]], [yp[nd], yp[nd]], color=col, lw=1.1, ls=style)

for nd in ml.preorder_node_iter():
    if nd.is_leaf() or not nd.label:
        continue
    m = re.match(r"(Node\d+)/([\d.]+)/([\d.]+)", nd.label)
    if not m:
        continue
    node, alrt, bs = m.group(1), float(m.group(2)), float(m.group(3))
    col = "#2b7a4b" if bs >= 70 else ("#d99a00" if bs >= 50 else "#b3331f")
    axt.text(xp[nd] - 0.06, yp[nd] + 0.30, f"{alrt:.0f}/{bs:.0f}", fontsize=5.9,
             ha="right", va="center", color=col)

for nd in ml.leaf_node_iter():
    lab = nd.taxon.label
    q = lab == "SLC1A3-252"
    axt.plot([maxd], [yp[nd]], "o", ms=4.2,
             mfc="#1a7f37" if q else "#555555", mec="white", mew=0.5, zorder=3)
    axt.text(maxd + 0.12, yp[nd], f"{lab}   {SHORT[lab]}", fontsize=6.4,
             va="center", color="#1a7f37" if q else "#222222",
             weight="bold" if q else "normal")

axt.set_xlim(-0.2, maxd + 5.6)
axt.set_ylim(-1.3, 19.2)
axt.axis("off")
axt.set_title("a", loc="left", fontsize=10, weight="bold", x=-0.005)
axt.text(0.0, -0.062,
         "Branch labels: SH-aLRT % / bootstrap %. Unrooted cladogram; branch lengths not to scale.",
         transform=axt.transAxes, fontsize=6.3, color="#444444", va="top")
axt.legend(handles=[Line2D([], [], color="#2b7a4b", lw=1.3, label="bootstrap ≥ 70%"),
                    Line2D([], [], color="#d99a00", lw=1.3, label="50–69%"),
                    Line2D([], [], color="#b3331f", lw=1.3, ls="--", label="< 50%")],
           fontsize=6.4, frameon=False, loc="lower right", ncol=3,
           bbox_to_anchor=(1.0, -0.015), handlelength=1.6)

struct_axes = []
PANELS = [("Node1_monomer", "Node 1 ancestor", "Node1", "b"),
          ("Node4_monomer", "Node 4 ancestor", "Node4", "c"),
          ("Node5_monomer", "Node 5 ancestor", "Node5", "d")]
for i, (cifname, title, nodekey, letter) in enumerate(PANELS):
    ax = fig.add_subplot(gs[1, i])
    struct_axes.append(ax)
    sv.draw_structure(ax, f"cif/{cifname}.cif", color_by="plddt", lw=3.0)
    pl = af_val(title, "monomer", "mean_pLDDT")
    pp = float(anc[anc.node == nodekey].mean_max_posterior.iloc[0])
    oct_state = "octamer"
    oct_pl = af_val(title, oct_state, "mean_pLDDT")
    oct_ip = af_val(title, oct_state, "iptm")
    ax.set_title(f"{letter}  {title}", loc="left", fontsize=9, weight="bold")
    ax.text(0.5, -0.02,
            f"monomer mean pLDDT {pl:.0f}\nASR mean posterior {pp:.2f}\n"
            f"octamer pLDDT {oct_pl:.0f}, ipTM {oct_ip:.2f}",
            transform=ax.transAxes, fontsize=6.3, ha="center", va="top",
            color="#333333")

sv.equalise_scale(struct_axes)

cax = fig.add_axes([0.945, 0.135, 0.013, 0.17])
sm = ScalarMappable(cmap=sv.AF_CMAP, norm=plt.Normalize(0, 100))
cb = fig.colorbar(sm, cax=cax, orientation="vertical")
cb.set_label("per-residue pLDDT", fontsize=6.4, labelpad=3)
cb.ax.tick_params(labelsize=6)

fig.savefig("fig/Figure2_redrawn.png", bbox_inches="tight")
fig.savefig("fig/Figure2_redrawn.pdf", bbox_inches="tight")
plt.close(fig)
print("wrote fig/Figure2_redrawn.png")

# =====================================================================
# Figure 3
# =====================================================================
fig = plt.figure(figsize=(7.2, 2.9))
gs = fig.add_gridspec(1, 3, wspace=0.05, left=0.02, right=0.98, top=0.90,
                      bottom=0.16)

ax = fig.add_subplot(gs[0])
sv.draw_structure(ax, "cif/Motif_monomer.cif", color_by="plddt", lw=4.0)
ax3a = ax
ax.set_title("a  Monomer", loc="left", fontsize=9, weight="bold")
ax.text(0.5, -0.01, f"AlphaFold3 predicted\nmean pLDDT {af_val('WLDSLLAIDA motif','monomer','mean_pLDDT'):.0f}; "
                    f"pTM {af_val('WLDSLLAIDA motif','monomer','ptm'):.2f} "
                    f"(uninformative at 10 aa)",
        transform=ax.transAxes, fontsize=6.4, ha="center", va="top")

ax = fig.add_subplot(gs[1])
sv.draw_structure(ax, "cif/Motif_octamer.cif", color_by="chain", lw=2.6)
ax3b = ax
ax.set_title("b  Octamer, by chain", loc="left", fontsize=9, weight="bold")
ax.text(0.5, -0.01, "AlphaFold3 predicted;\nchains in distinct colours",
        transform=ax.transAxes, fontsize=6.4, ha="center", va="top")

ax = fig.add_subplot(gs[2])
sv.draw_structure(ax, "cif/Motif_octamer.cif", color_by="plddt", lw=2.6)
ax3c = ax
ax.set_title("c  Octamer, by pLDDT", loc="left", fontsize=9, weight="bold")
ax.text(0.5, -0.01,
        f"mean pLDDT {af_val('WLDSLLAIDA motif','octamer','mean_pLDDT'):.0f}, "
        f"ipTM {af_val('WLDSLLAIDA motif','octamer','iptm'):.2f}\n"
        f"{af_val('WLDSLLAIDA motif','octamer','pct_atoms_pLDDT_ge70'):.0f}% of atoms above pLDDT 70",
        transform=ax.transAxes, fontsize=6.4, ha="center", va="top", color="#b3331f")

sv.equalise_scale([ax3a, ax3b, ax3c])

cax = fig.add_axes([0.70, 0.035, 0.22, 0.028])
sm = ScalarMappable(cmap=sv.AF_CMAP, norm=plt.Normalize(0, 100))
cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
cb.set_label("pLDDT", fontsize=6.4, labelpad=1)
cb.ax.tick_params(labelsize=6)

fig.savefig("fig/Figure3_redrawn.png", bbox_inches="tight")
fig.savefig("fig/Figure3_redrawn.pdf", bbox_inches="tight")
plt.close(fig)
print("wrote fig/Figure3_redrawn.png")
