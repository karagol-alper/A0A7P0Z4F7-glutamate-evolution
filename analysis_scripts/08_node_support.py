"""
Analysis 8 -- Branch support for every internal node, with descriptive names.

Addresses Reviewer 1 ("they did not include the bootstrap values on their tree.
Those values should be included") and Reviewer 2 pt 7 (nodes should be named by
the lineage they subtend, not by arbitrary numbers).

Parses the IQ-TREE ML tree, whose internal labels encode NodeN/SH-aLRT/bootstrap.
"""
import json
import re

import dendropy
import pandas as pd

TAXA = dendropy.TaxonNamespace()

tree = dendropy.Tree.get(path="data/aln.fa.treefile", schema="newick",
                         taxon_namespace=TAXA, preserve_underscores=True,
                         rooting="force-unrooted")

# short descriptors for the sequences, to build readable clade names
DESC = {
    "MDP6384877.1": "DUF1800 bacterium", "MDP6738567.1": "DUF1800 bacterium",
    "HJM58404.1": "DUF1800 bacterium", "MBJ76451.1": "DUF1800 bacterium",
    "HEY3684526.1": "acyl-CoA dehydrogenase-like", "MBK8207561.1": "bacterial hypothetical",
    "HRG14368.1": "bacterial hypothetical", "MEQ1896612.1": "bacterial methyltransferase-like",
    "HET9369145.1": "bacterial phenylalanyl-tRNA-synthetase-like",
    "MCC6555347.1": "alphaproteobacterial hypothetical",
    "WP_209430687.1": "trehalase-family glycosidase",
    "EYF00298.1": "actinobacterial hypothetical",
    "WP_231512010.1": "actinobacterial hypothetical",
    "HZE12409.1": "alpha/beta hydrolase",
    "XP_014312525.2": "EAA1, Myotis lucifugus",
    "KAF6127198.1": "EAA1, Phyllostomus discolor",
    "SLC1A3-252": "A0A7P0Z4F7 (human SLC1A3-252)",
    "KAF6442292.1": "EAA1, Rousettus aegyptiacus",
    "XP_030699506.1": "EAA1, Globicephala melas",
}

rows = []
for nd in tree.internal_nodes():
    lab = nd.label
    if not lab:
        continue
    m = re.match(r"(Node\d+)/([\d.]+)/([\d.]+)", lab)
    if not m:
        continue
    node, alrt, bs = m.group(1), float(m.group(2)), float(m.group(3))
    tips = sorted(l.taxon.label for l in nd.leaf_iter())
    # a readable name: the lineage this branch leads to
    if len(tips) <= 3:
        name = "branch leading to " + " + ".join(DESC.get(t, t) for t in tips)
    else:
        kinds = sorted({DESC.get(t, t).split(",")[0] for t in tips})
        name = (f"branch leading to the {len(tips)}-sequence clade containing "
                + "; ".join(kinds[:3]) + ("; ..." if len(kinds) > 3 else ""))
    rows.append(dict(iqtree_node=node, descriptive_name=name,
                     n_descendant_sequences=len(tips),
                     SH_aLRT_pct=alrt, bootstrap_pct=bs,
                     contains_A0A7P0Z4F7="SLC1A3-252" in tips,
                     descendants="; ".join(tips)))

df = pd.DataFrame(rows).sort_values("bootstrap_pct", ascending=False).reset_index(drop=True)
df.to_csv("out/TableS11_node_support.csv", index=False)

pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 70)
print("=== Branch support, ML tree (LG+G4), 1000 bootstrap + 1000 SH-aLRT replicates ===")
print(df[["iqtree_node", "n_descendant_sequences", "SH_aLRT_pct", "bootstrap_pct",
          "contains_A0A7P0Z4F7"]].to_string(index=False))

print("\n=== Support for the nodes the manuscript builds its argument on ===")
for n in ["Node1", "Node4", "Node5", "Node8", "Node7"]:
    sub = df[df.iqtree_node == n]
    if sub.empty:
        print(f"  {n}: not an internal label in the ML tree "
              f"(IQ-TREE draws the unrooted tree with Node1 at an arbitrary basal position)")
        continue
    r = sub.iloc[0]
    verdict = ("well supported" if r.bootstrap_pct >= 70 else
               "weakly supported" if r.bootstrap_pct >= 50 else "essentially unsupported")
    print(f"  {n}: SH-aLRT {r.SH_aLRT_pct}%, bootstrap {r.bootstrap_pct}% -> {verdict}")
    print(f"       {r.descriptive_name}")

print("\n=== Where does A0A7P0Z4F7 sit? ===")
sub = df[df.contains_A0A7P0Z4F7].sort_values("n_descendant_sequences")
print(sub[["iqtree_node", "n_descendant_sequences", "SH_aLRT_pct",
           "bootstrap_pct"]].to_string(index=False))
smallest = sub.iloc[0]
print(f"\nThe smallest clade containing A0A7P0Z4F7 is {smallest.iqtree_node} "
      f"({smallest.n_descendant_sequences} sequences), with SH-aLRT "
      f"{smallest.SH_aLRT_pct}% and bootstrap {smallest.bootstrap_pct}%.")
print(f"Its descendants: {smallest.descendants}")

n_strong = int((df.bootstrap_pct >= 70).sum())
n_weak = int((df.bootstrap_pct < 50).sum())
print(f"\nOf {len(df)} internal branches: {n_strong} reach bootstrap >= 70%, "
      f"{n_weak} fall below 50%.")

with open("out/node_support.json", "w") as fh:
    json.dump(df.to_dict("records"), fh, indent=2)
print("\nWrote out/TableS11_node_support.csv")
