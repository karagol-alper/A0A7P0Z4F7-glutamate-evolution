"""
Analysis 3 -- How reproducible is the ML topology on 47 sites?

Aggregates the independent ML searches run by 03a_search_chunk.py. Split
(bipartition) recovery frequencies show which parts of the tree the data
actually determine and which vary from search to search.

Addresses Reviewer 1 (bootstrap support must be shown) and Reviewer 2 pts 7-8
(node-based claims need methodological grounding).
"""
import collections
import json

import dendropy
import pandas as pd
from dendropy.calculate import treecompare

TAXA = dendropy.TaxonNamespace()
N_TIPS = 19
MAX_RF = 2 * N_TIPS - 6

MAMMAL = frozenset({"SLC1A3-252", "KAF6442292.1", "KAF6127198.1",
                    "XP_030699506.1", "XP_014312525.2"})
EAA1_CORE = frozenset({"SLC1A3-252", "KAF6442292.1", "KAF6127198.1", "XP_030699506.1"})


def to_dendro(nwk):
    return dendropy.Tree.get(data=nwk, schema="newick", taxon_namespace=TAXA,
                             preserve_underscores=True, rooting="force-unrooted")


def splits(tree):
    tree.encode_bipartitions()
    alll = {t.label for t in tree.taxon_namespace}
    out = set()
    for nd in tree.internal_nodes():
        lv = frozenset(l.taxon.label for l in nd.leaf_iter())
        if 1 < len(lv) < len(alll) - 1:
            out.add(min(lv, frozenset(alll - lv), key=lambda s: (len(s), sorted(s))))
    return out


summary, all_counts, rows = {}, {}, []
for model, path in [("LG+G4", "out/searches_LG_G4.nwk"),
                    ("VT+G4", "out/searches_VT_G4.nwk")]:
    trees, ctr = [], collections.Counter()
    for line in open(path):
        _, nwk = line.rstrip("\n").split("\t", 1)
        dt = to_dendro(nwk)
        trees.append(dt)
        ctr.update(splits(dt))
    n = len(trees)
    rfs = [treecompare.symmetric_difference(trees[i], trees[j])
           for i in range(n) for j in range(i + 1, n)]
    uniq = len({frozenset(splits(t)) for t in trees})
    summary[model] = dict(
        n_searches=n, n_distinct_topologies=uniq,
        mean_pairwise_RF=sum(rfs) / len(rfs),
        mean_pairwise_nRF=sum(rfs) / len(rfs) / MAX_RF,
        min_pairwise_RF=min(rfs), max_pairwise_RF=max(rfs),
        n_splits_always_recovered=sum(1 for v in ctr.values() if v == n),
        eaa1_core_clade_frequency=ctr.get(EAA1_CORE, 0) / n,
        mammal_clade_frequency=ctr.get(MAMMAL, 0) / n,
    )
    all_counts[model] = (ctr, n)
    for s, c in ctr.items():
        rows.append(dict(model=model, clade="; ".join(sorted(s)), clade_size=len(s),
                         n_searches=n, times_recovered=c, recovery_frequency=c / n))

    print(f"\n=== {model}: {n} independent ML searches ===")
    for k, v in summary[model].items():
        print(f"  {k:<30}: {v:.3f}" if isinstance(v, float) else f"  {k:<30}: {v}")
    print(f"  splits recovered in every search:")
    for s, c in sorted(ctr.items(), key=lambda kv: (-kv[1], len(kv[0]))):
        if c == n:
            print(f"     {sorted(s)}")

ctrL, nL = all_counts["LG+G4"]
ctrV, nV = all_counts["VT+G4"]
robust = {s for s, c in ctrL.items() if c == nL} & {s for s, c in ctrV.items() if c == nV}
print(f"\n=== Splits recovered in EVERY search under BOTH models: {len(robust)} of "
      f"{N_TIPS - 3} possible internal splits ===")
for s in sorted(robust, key=lambda x: (len(x), sorted(x))):
    print("  ", sorted(s))

print("\n=== Clades underpinning the manuscript's claims ===")
for label, clade in [("EAA1-type core (SLC1A3-252 + 3 mammalian homologues)", EAA1_CORE),
                     ("All five vertebrate EAA1-type sequences", MAMMAL)]:
    print(f"  {label}:")
    print(f"     LG+G4 {ctrL.get(clade,0)}/{nL} searches, "
          f"VT+G4 {ctrV.get(clade,0)}/{nV} searches")

pd.DataFrame(rows).sort_values(["model", "recovery_frequency"], ascending=[True, False]) \
    .to_csv("out/TableS6_split_recovery.csv", index=False)
with open("out/topology_stability.json", "w") as fh:
    json.dump(dict(summary=summary, robust_splits=[sorted(s) for s in robust]),
              fh, indent=2)
print("\nWrote out/TableS6_split_recovery.csv")
