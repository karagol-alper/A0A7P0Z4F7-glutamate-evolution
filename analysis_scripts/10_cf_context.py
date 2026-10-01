"""
Analysis 10 -- Is the isoform's beta-sheet propensity unusual for this protein?

Figure 1b of the manuscript shows the splice isoform having higher beta
propensity than its full-length homologues, and reads this as "a collapse of
alpha-propensity accompanied by the emergence of strong beta sheet potential".

That comparison is uncontrolled: the isoform is a 22-residue fragment while the
homologues are plotted over their whole aligned length. Here the isoform's
propensity is placed in the distribution of ALL 22-residue windows of the
canonical transporter, which is an experimentally established alpha-helical
membrane protein.

Addresses Reviewer 3 (are the propensity values high enough to be meaningful?)
and Reviewer 2 (claims outrunning the evidence).
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import percentileofscore

CF = {
    "E": (1.51, 0.37, 0.74), "M": (1.45, 1.05, 0.60), "A": (1.42, 0.83, 0.66),
    "L": (1.21, 1.30, 0.59), "K": (1.16, 0.74, 1.01), "F": (1.13, 1.38, 0.60),
    "Q": (1.11, 1.10, 0.98), "W": (1.08, 1.37, 0.96), "I": (1.08, 1.60, 0.47),
    "V": (1.06, 1.70, 0.50), "D": (1.01, 0.54, 1.46), "H": (1.00, 0.87, 0.95),
    "R": (0.98, 0.93, 0.95), "T": (0.83, 1.19, 0.96), "S": (0.77, 0.75, 1.43),
    "C": (0.70, 1.19, 1.19), "Y": (0.69, 1.47, 1.14), "N": (0.67, 0.89, 1.56),
    "P": (0.57, 0.55, 1.52), "G": (0.57, 0.75, 1.56),
}

# canonical human EAA1 / SLC1A3 (UniProt P43003), from the project repository
P43003 = "".join("""
MTKSNGEEPKMGGRMERFQQGVRKRTLLAKKKVQNITKEDVKSYLFRNAFVLLTVTAVIV
GTILGFTLRPYRMSYREVKYFSFPGELLMRMLQMLVLPLIISSLVTGMAALDSKASGKMG
MRAVVYYMTTTIIAVVIGIIIVIIIHPGKGTKENMHREGKIVRVTAADAFLDLIRNMFPP
NLVEACFKQFKTNYEKRSFKVPIQANETLVGAVINNVSEAMETLTRITEELVPVPGSVNG
VNALGLVVFSMCFGFVIGNMKEQGQALREFFDSLNEAIMRLVAVIMWYAPVGILFLIAGK
IVEMEDMGVIGGQLAMYTVTVIVGLLIHAVIVLPLLYFLVTRKNPWVFIGGLLQALITAL
GTSSSSATLPITFKCLEENNGVDKRVTRFVLPVGATINMDGTALYEALAAIFIAQVNNFE
LNFGQIITISITATAASIGAAGIPQAGLVTMVIVLTSVGLPTDDITLIIAVDWFLDRLRT
TTNVLGDSLGAGIVEHLSRHELKNRDVEMGNSVIEENEMKKPYQLIAQDNETEKPIDSET
KM""".split())

ISOFORM = "NIWLDSLLAIDARMLVLRTTRT"
MOTIF = "WLDSLLAIDA"
W = len(ISOFORM)


def means(seq):
    a = np.mean([CF[c][0] for c in seq if c in CF])
    b = np.mean([CF[c][1] for c in seq if c in CF])
    return a, b


print(f"Canonical EAA1 (P43003): {len(P43003)} residues")
# the isoform region should be embedded in the canonical sequence
print(f"Isoform 22-mer present verbatim in P43003? "
      f"{ISOFORM in P43003}")
print(f"Motif present verbatim in P43003?          {MOTIF in P43003}")

wins = [P43003[i:i + W] for i in range(len(P43003) - W + 1)]
pa = np.array([means(w)[0] for w in wins])
pb = np.array([means(w)[1] for w in wins])
iso_a, iso_b = means(ISOFORM)

pct_b = percentileofscore(pb, iso_b)
pct_a = percentileofscore(pa, iso_a)
frac_beta_called = float((pb > pa).mean() * 100)

print(f"\n=== {len(wins)} overlapping {W}-residue windows of the canonical transporter ===")
print(f"  mean P_beta  across windows : {pb.mean():.3f}  (sd {pb.std():.3f}, "
      f"range {pb.min():.3f}-{pb.max():.3f})")
print(f"  mean P_alpha across windows : {pa.mean():.3f}  (sd {pa.std():.3f}, "
      f"range {pa.min():.3f}-{pa.max():.3f})")
print(f"\n  isoform NIWLDSLLAIDARMLVLRTTRT: P_alpha {iso_a:.3f}, P_beta {iso_b:.3f}")
print(f"  -> its P_beta sits at the {pct_b:.0f}th percentile of the parent protein")
print(f"  -> its P_alpha sits at the {pct_a:.0f}th percentile of the parent protein")
print(f"\n  {frac_beta_called:.0f}% of windows in this experimentally alpha-helical")
print(f"  transporter are assigned to beta-sheet by the Chou-Fasman decision rule.")

# how many windows have HIGHER beta propensity than the isoform?
higher = int((pb > iso_b).sum())
print(f"\n  {higher} of {len(wins)} windows ({100*higher/len(wins):.0f}%) have a HIGHER "
      f"beta propensity than the isoform.")

top = sorted(range(len(wins)), key=lambda i: -pb[i])[:5]
print("\n  The five most beta-prone windows of the canonical transporter:")
for i in top:
    print(f"     pos {i+1:>3}-{i+W:>3}  P_beta {pb[i]:.3f}  {wins[i]}")

df = pd.DataFrame(dict(window_start=np.arange(1, len(wins) + 1),
                       sequence=wins, P_alpha=pa, P_beta=pb,
                       call=np.where(pb > pa, "beta-sheet", "alpha-helix")))
df.to_csv("out/TableS13_EAA1_window_propensities.csv", index=False)

with open("out/cf_context_summary.json", "w") as fh:
    json.dump(dict(n_windows=len(wins), window_size=W,
                   isoform_P_alpha=float(iso_a), isoform_P_beta=float(iso_b),
                   isoform_P_beta_percentile=float(pct_b),
                   windows_with_higher_P_beta=higher,
                   pct_windows_called_beta=frac_beta_called), fh, indent=2)
print("\nWrote out/TableS13_EAA1_window_propensities.csv")
