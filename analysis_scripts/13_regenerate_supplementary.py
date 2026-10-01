"""
Regenerate the supplementary tables that depend on stochastic steps, so that the
deposited values are reproducible from the deposited inputs.

Table S5 previously reported the LG+G4 vs VT+G4 comparison from a single
maximum-likelihood search. Because independent searches on this alignment do not
converge on one topology (Analysis 3), that number varied between runs. It is
replaced here by the median and range over the 10 stored searches per model.

Table S14 is rebuilt from the BLAST output.
"""
import itertools
import json

import dendropy
import numpy as np
import pandas as pd
from dendropy.calculate import treecompare

TAXA = dendropy.TaxonNamespace()
N_TIPS = 19
MAX_RF = 2 * N_TIPS - 6


def rd(path=None, data=None):
    kw = dict(schema="newick", taxon_namespace=TAXA, preserve_underscores=True,
              rooting="force-unrooted")
    return dendropy.Tree.get(path=path, **kw) if path else dendropy.Tree.get(data=data, **kw)


def splits(t):
    t.encode_bipartitions()
    alll = {x.label for x in t.taxon_namespace}
    out = set()
    for nd in t.internal_nodes():
        lv = frozenset(l.taxon.label for l in nd.leaf_iter())
        if 1 < len(lv) < len(alll) - 1:
            out.add(min(lv, frozenset(alll - lv), key=lambda s: (len(s), sorted(s))))
    return out


def pair(t1, t2):
    rf = treecompare.symmetric_difference(t1, t2)
    return rf, len(splits(t1) & splits(t2))


def load_searches(path):
    return [rd(data=line.rstrip("\n").split("\t", 1)[1]) for line in open(path)]


ml = rd(path="data/aln.fa.treefile")
con = rd(path="data/aln.fa.contree")
nj = rd(path="out/tree_NJ_pairwise.nwk")
lg = load_searches("out/searches_LG_G4.nwk")
vt = load_searches("out/searches_VT_G4.nwk")

rows = []


def add(name1, name2, rf, cn, note=""):
    rows.append(dict(tree_1=name1, tree_2=name2, RF_raw=rf,
                     RF_max_2n_minus_6=MAX_RF, RF_normalised=rf / MAX_RF,
                     common_nodes=cn, internal_nodes_per_tree=N_TIPS - 3,
                     note=note))


# deterministic comparisons (published trees and the NJ tree)
rf, cn = pair(ml, con)
add("ML tree (LG+G4), published", "Extended majority-rule consensus, published", rf, cn,
    "deterministic; both trees as deposited")
rf, cn = pair(ml, nj)
add("ML tree (LG+G4), published", "NJ tree (pairwise alignments)", rf, cn,
    "deterministic")
rf, cn = pair(con, nj)
add("Extended majority-rule consensus, published", "NJ tree (pairwise alignments)", rf, cn,
    "deterministic")

# stochastic comparison: summarise over independent searches instead of one draw
cross = [pair(a, b) for a in lg for b in vt]
rfs = np.array([c[0] for c in cross], dtype=float)
cns = np.array([c[1] for c in cross], dtype=float)
rows.append(dict(
    tree_1="ML searches under LG+G4 (n=10)", tree_2="ML searches under VT+G4 (n=10)",
    RF_raw=f"{np.median(rfs):.0f} (range {rfs.min():.0f}–{rfs.max():.0f})",
    RF_max_2n_minus_6=MAX_RF,
    RF_normalised=f"{np.median(rfs)/MAX_RF:.3f} (range {rfs.min()/MAX_RF:.3f}–{rfs.max()/MAX_RF:.3f})",
    common_nodes=f"{np.median(cns):.0f} (range {cns.min():.0f}–{cns.max():.0f})",
    internal_nodes_per_tree=N_TIPS - 3,
    note="median over all 100 cross-model pairs; independent searches do not converge "
         "on one topology, so a single pair is not reproducible"))

# within-model spread, for context
for label, trees in [("LG+G4", lg), ("VT+G4", vt)]:
    within = [pair(a, b)[0] for a, b in itertools.combinations(trees, 2)]
    w = np.array(within, dtype=float)
    rows.append(dict(
        tree_1=f"ML searches under {label} (n=10)",
        tree_2=f"ML searches under {label}, pairwise within model",
        RF_raw=f"{np.median(w):.0f} (range {w.min():.0f}–{w.max():.0f})",
        RF_max_2n_minus_6=MAX_RF,
        RF_normalised=f"{np.median(w)/MAX_RF:.3f} (range {w.min()/MAX_RF:.3f}–{w.max()/MAX_RF:.3f})",
        common_nodes="—", internal_nodes_per_tree=N_TIPS - 3,
        note="search-to-search variation under one model and one alignment"))

df = pd.DataFrame(rows)
df.to_csv("out/TableS5_tree_congruence.csv", index=False)
print("=== Table S5 (regenerated) ===")
print(df[["tree_1", "tree_2", "RF_raw", "RF_normalised", "common_nodes"]]
      .to_string(index=False))

med = np.median(rfs)
print(f"\nLG+G4 vs VT+G4: median RF {med:.0f}, normalised {med/MAX_RF:.3f}, "
      f"median common nodes {np.median(cns):.0f}")
print(f"  full range of normalised RF: {rfs.min()/MAX_RF:.3f} to {rfs.max()/MAX_RF:.3f}")

# ---------------------------------------------------------------- Table S14
sup = pd.read_csv("/mnt/user-data/uploads/Supplementary_Table_S1.csv")
GROUPS = {
    "WLDSLLAIDA 100% identity (10 aa)":
        ["HEY3035445.1", "HEY3034229.1", "HEX7269988.1", "HEV8279095.1", "HKA97086.1"],
    "LDSLLAID-containing 11/12 identity (12 aa)":
        ["WP_280292205.1", "WP_371039922.1", "WP_012272903.1", "WP_338747024.1",
         "MCE7761539.1", "WP_406666753.1", "WP_182369622.1", "WP_229609235.1",
         "WP_060514690.1", "CAI3805646.1", "WP_064302260.1", "WP_060494541.1",
         "WP_075933238.1"],
}


def cluster(starts, tol=10):
    out, cur = [], [starts[0]]
    for v in starts[1:]:
        if v - cur[-1] <= tol:
            cur = cur + [v]
        else:
            out.append(cur)
            cur = [v]
    out.append(cur)
    return out


rows = []
for label, accs in GROUPS.items():
    sub = sup[sup.Subject_ID.isin(accs)]
    cl = cluster(sorted(sub.Subject_Start))
    for _, r in sub.iterrows():
        k = next(i for i, c in enumerate(cl, 1) if r.Subject_Start in c)
        rows.append(dict(hit_set=label, Subject_ID=r.Subject_ID,
                         Percent_Identity=r.Percent_Identity,
                         Alignment_Length=r.Alignment_Length,
                         Query_Start=r.Query_Start, Query_End=r.Query_End,
                         Subject_Start=r.Subject_Start, Subject_End=r.Subject_End,
                         E_value=r.E_value, Bit_Score=r.Bit_Score,
                         position_cluster=k, n_position_clusters_in_set=len(cl),
                         n_hits_in_set=len(sub)))
s14 = pd.DataFrame(rows)
s14.to_csv("out/TableS14_motif_hit_independence.csv", index=False)
print("\n=== Table S14 (regenerated) ===")
print(s14.groupby("hit_set").agg(hits=("Subject_ID", "count"),
                                 clusters=("n_position_clusters_in_set", "first"),
                                 E=("E_value", "first")).to_string())

with open("out/supplementary_regeneration.json", "w") as fh:
    json.dump(dict(lg_vs_vt_median_nRF=float(med / MAX_RF),
                   lg_vs_vt_min_nRF=float(rfs.min() / MAX_RF),
                   lg_vs_vt_max_nRF=float(rfs.max() / MAX_RF),
                   lg_vs_vt_median_common_nodes=float(np.median(cns))), fh, indent=2)
