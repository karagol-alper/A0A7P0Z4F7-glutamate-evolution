"""
Analysis 7 -- Are the motif-bearing hits independent occurrences?

The manuscript treats the recurrence of WLDSLLAIDA across "otherwise unrelated
proteins" as evidence of exceptional constraint. That inference requires the
hits to be independent. If they are instead the same region of one widely
sampled protein family, the recurrence carries far less information.

This script tests independence directly from the authors' own BLAST output, by
asking where in each subject protein the match falls. Matches clustered at the
same residue position across many subjects indicate one family, not many
independent inventions.

Addresses Reviewer 1 (convergent vs divergent origin never explored),
Reviewer 2 pt 5, and Reviewer 3 (significance of the LDSLLAID matches).
"""
import json

import numpy as np
import pandas as pd

sup = pd.read_csv("/mnt/user-data/uploads/Supplementary_Table_S1.csv")

GROUPS = {
    "WLDSLLAIDA, 100% identity over 10 aa (manuscript: 'unrelated proteins')": [
        "HEY3035445.1", "HEY3034229.1", "HEX7269988.1", "HEV8279095.1", "HKA97086.1"],
    "LDSLLAID-containing, 11/12 identity (manuscript: 'several other proteins')": [
        "WP_280292205.1", "WP_371039922.1", "WP_012272903.1", "WP_338747024.1",
        "MCE7761539.1", "WP_406666753.1", "WP_182369622.1", "WP_229609235.1",
        "WP_060514690.1", "CAI3805646.1", "WP_064302260.1", "WP_060494541.1",
        "WP_075933238.1"],
}

report = {}
for label, accs in GROUPS.items():
    sub = sup[sup.Subject_ID.isin(accs)].copy()
    print("=" * 78)
    print(label)
    print("=" * 78)
    cols = ["Subject_ID", "Percent_Identity", "Alignment_Length",
            "Query_Start", "Query_End", "Subject_Start", "Subject_End",
            "E_value", "Bit_Score"]
    print(sub[cols].to_string(index=False))

    starts = sub.Subject_Start.to_numpy()
    qstarts = sub.Query_Start.to_numpy()
    # cluster subject start positions within +/-10 residues
    order = np.sort(starts)
    clusters, cur = [], [order[0]]
    for v in order[1:]:
        if v - cur[-1] <= 10:
            cur.append(v)
        else:
            clusters.append(cur)
            cur = [v]
    clusters.append(cur)

    n_hits, n_clusters = len(sub), len(clusters)
    print(f"\n  hits                         : {n_hits}")
    print(f"  distinct query positions     : {sorted(set(zip(sub.Query_Start, sub.Query_End)))}")
    print(f"  subject start positions      : {sorted(starts)}")
    print(f"  position clusters (+/-10 aa) : {n_clusters} -> {[list(c) for c in clusters]}")
    biggest = max(len(c) for c in clusters)
    print(f"  largest cluster holds {biggest}/{n_hits} hits "
          f"({100*biggest/n_hits:.0f}%) at the same residue position")
    print(f"  all E-values                 : {sorted(sub.E_value.unique())}")
    print(f"  all bit scores               : {sorted(sub.Bit_Score.unique())}")
    print(f"  identical alignment geometry : "
          f"{'YES' if sub[['Percent_Identity','Alignment_Length','Bit_Score']].drop_duplicates().shape[0] == 1 else 'no'}")
    print()
    report[label] = dict(n_hits=int(n_hits), n_position_clusters=int(n_clusters),
                         largest_cluster=int(biggest),
                         subject_starts=[int(x) for x in sorted(starts)],
                         e_values=sorted(sub.E_value.unique().tolist()))

# ------------------------------------------------------------------
# effective number of independent observations and its consequence
# ------------------------------------------------------------------
from scipy.stats import poisson

EXPECTED_IID = 0.254      # from analysis 6, nr ~3.3e11 aa, i.i.d. background
print("=" * 78)
print("Consequence for the chance-expectation test")
print("=" * 78)
print(f"Expected exact WLDSLLAIDA copies in nr under an i.i.d. background: "
      f"{EXPECTED_IID:.2f}\n")
for k in [5, 3, 2, 1]:
    p = poisson.sf(k - 1, EXPECTED_IID)
    print(f"  if the 5 hits represent {k} independent occurrence(s): "
          f"P(>= {k} | chance) = {p:.3g}"
          f"{'   <- not significant' if p > 0.05 else ''}")

print("\nThe five 100%-identity hits share an identical alignment geometry "
      "(10 aa, 100% identity,\nbit score 35.4, E = 11) and four of the five "
      "align to the same region of their subject\nproteins. They are therefore "
      "not five independent inventions of the motif, and the\ni.i.d. "
      "calculation above cannot be read as evidence of exceptional constraint.")

with open("out/motif_independence.json", "w") as fh:
    json.dump(report, fh, indent=2)
print("\nWrote out/motif_independence.json")
