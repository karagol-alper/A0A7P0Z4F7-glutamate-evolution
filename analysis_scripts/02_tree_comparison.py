"""
Analysis 2 -- Tree reconstruction under the best-fitting model, a distance-based
tree from pairwise alignments, and quantitative topology comparison.

Addresses:
  Reviewer 1, "Data & methodology" pts 5-6  -> normalised RF + Common Nodes metric
  Reviewer 1, "Statistics" pt 1             -> distance-based tree from pairwise
                                               alignment, for comparison with the
                                               MSA-based ML tree
  Reviewer 2, pt 7                          -> descriptive names for internal nodes
"""
import itertools
import json

import dendropy
import numpy as np
import pandas as pd
from Bio import Align
from Bio.Align import substitution_matrices
from dendropy.calculate import treecompare

import piqtree
from cogent3 import load_aligned_seqs

TAXA = dendropy.TaxonNamespace()
N_TIPS = 19


# ----------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------
def splits(tree):
    """Set of non-trivial bipartitions (as frozensets of the smaller side)."""
    tree.encode_bipartitions()
    out = set()
    all_labels = {t.label for t in tree.taxon_namespace}
    for nd in tree.internal_nodes():
        leaves = frozenset(l.taxon.label for l in nd.leaf_iter())
        if 1 < len(leaves) < len(all_labels) - 1:
            other = frozenset(all_labels - leaves)
            out.add(min(leaves, other, key=lambda s: (len(s), sorted(s))))
    return out


def compare(t1, t2, name1, name2):
    """Raw RF, normalised RF, and Common Nodes between two unrooted trees."""
    rf = treecompare.symmetric_difference(t1, t2)
    s1, s2 = splits(t1), splits(t2)
    common = len(s1 & s2)
    # maximum possible RF for two unrooted binary trees with n tips = 2n-6
    max_rf = 2 * N_TIPS - 6
    return dict(tree_1=name1, tree_2=name2,
                RF_raw=rf, RF_max_2n_minus_6=max_rf, RF_normalised=rf / max_rf,
                common_nodes=common,
                internal_nodes_tree_1=len(s1), internal_nodes_tree_2=len(s2),
                common_nodes_fraction=common / max(len(s1), len(s2)))


def read_tree(path=None, string=None):
    kw = dict(schema="newick", taxon_namespace=TAXA, preserve_underscores=True,
              rooting="force-unrooted")
    t = (dendropy.Tree.get(path=path, **kw) if path
         else dendropy.Tree.get(data=string, **kw))
    return t


# ----------------------------------------------------------------------
# 1. published trees from the repository
# ----------------------------------------------------------------------
ml_tree = read_tree(path="data/aln.fa.treefile")
con_tree = read_tree(path="data/aln.fa.contree")

results = [compare(ml_tree, con_tree, "ML tree (LG+G4)", "Extended majority-rule consensus")]

# ----------------------------------------------------------------------
# 2. ML tree under the best-fitting model (VT+G4), 1000 bootstrap replicates
# ----------------------------------------------------------------------
aln = load_aligned_seqs("data/aln.fa", moltype="protein")
vt = piqtree.build_tree(aln, "VT+G4", rand_seed=1, bootstrap_replicates=1000,
                        num_threads=1)
with open("out/tree_VT_G4.nwk", "w") as fh:
    fh.write(vt.get_newick(with_node_names=True, with_distances=True))
vt_tree = read_tree(string=vt.get_newick(with_distances=True))
results.append(compare(ml_tree, vt_tree, "ML tree (LG+G4)", "ML tree (VT+G4, best BIC)"))

# ----------------------------------------------------------------------
# 3. distance-based tree from PAIRWISE alignments (Reviewer 1)
#    Needleman-Wunsch on the ungapped sequences, BLOSUM62, then
#    Scoredist-style corrected distance, then neighbour joining.
# ----------------------------------------------------------------------
def read_fasta(path):
    d, nm = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            nm = line[1:].split()[0]
            d[nm] = ""
        elif line:
            d[nm] += line
    return d


# Ungapped sequences are taken from the alignment actually used for the published
# tree. The repository file "10SEQ10clustalO wogaps.fa" disagrees with it at one
# sequence (MCC6555347.1 carries an extra S), so it is not used as the source.
aln_raw = read_fasta("data/aln.fa")
seqs = {k: v.replace("-", "") for k, v in aln_raw.items()}
wogaps = read_fasta("data/ungapped.fa")
discrepant = sorted(k for k in seqs if seqs[k] != wogaps.get(k))
if discrepant:
    print(f"NOTE: repository ungapped file differs from the alignment at: {discrepant}")
    with open("out/data_discrepancies.txt", "w") as fh:
        for k in discrepant:
            fh.write(f"{k}\n  degapped aln.fa: {seqs[k]}\n  wogaps file    : {wogaps.get(k)}\n")
names = list(seqs)
print(f"Pairwise distances over {len(names)} ungapped sequences")

aligner = Align.PairwiseAligner()
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score = -11
aligner.extend_gap_score = -1
aligner.mode = "global"

n = len(names)
pid = np.zeros((n, n))
dist = np.zeros((n, n))
for i, j in itertools.combinations(range(n), 2):
    a = aligner.align(seqs[names[i]], seqs[names[j]])[0]
    s1, s2 = a[0], a[1]
    aligned = [(x, y) for x, y in zip(s1, s2) if x != "-" and y != "-"]
    ident = sum(x == y for x, y in aligned)
    p = ident / len(aligned) if aligned else 0.0
    pid[i, j] = pid[j, i] = p
    # Kimura (1983) correction; argument is the proportion of DIFFERENCES
    D = 1.0 - p
    inner = 1.0 - D - 0.2 * D * D
    d = -np.log(inner) if inner > 0 else 5.0
    dist[i, j] = dist[j, i] = min(d, 5.0)

pd.DataFrame(pid, index=names, columns=names).to_csv("out/pairwise_identity_matrix.csv")
pd.DataFrame(dist, index=names, columns=names).to_csv("out/TableS4_pairwise_distance_matrix.csv")

# build the matrix directly from a dict keyed by Taxon objects: reading it back
# from CSV silently permutes rows relative to the taxon namespace.
for nm in names:
    TAXA.require_taxon(label=nm)
tax = {t.label: t for t in TAXA}
dist_dict = {tax[names[i]]: {tax[names[j]]: float(dist[i, j]) for j in range(n)}
             for i in range(n)}
pdm = dendropy.PhylogeneticDistanceMatrix()
pdm.compile_from_dict(dist_dict, TAXA)

# sanity check: EYF00298.1 and WP_231512010.1 are 100% identical and must be sisters
assert pdm.distance(tax["EYF00298.1"], tax["WP_231512010.1"]) == 0.0, \
    "identical sequences do not have zero distance -- matrix is mis-indexed"

nj = pdm.nj_tree()
nj.write(path="out/tree_NJ_pairwise.nwk", schema="newick")
nj_tree = read_tree(path="out/tree_NJ_pairwise.nwk")
results.append(compare(ml_tree, nj_tree, "ML tree (LG+G4)", "NJ tree (pairwise alignments)"))
results.append(compare(con_tree, nj_tree, "Extended majority-rule consensus",
                       "NJ tree (pairwise alignments)"))
results.append(compare(vt_tree, nj_tree, "ML tree (VT+G4, best BIC)",
                       "NJ tree (pairwise alignments)"))

res = pd.DataFrame(results)
res.to_csv("out/TableS5_tree_congruence.csv", index=False)
print("\n=== Topological congruence ===")
print(res.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

# ----------------------------------------------------------------------
# 4. is the EAA1 + SLC1A3-252 clade recovered by every method?
# ----------------------------------------------------------------------
MAMMAL = {"SLC1A3-252", "KAF6442292.1", "KAF6127198.1", "XP_030699506.1", "XP_014312525.2"}
checks = {}
for label, t in [("ML LG+G4", ml_tree), ("Consensus", con_tree),
                 ("ML VT+G4", vt_tree), ("NJ pairwise", nj_tree)]:
    checks[label] = any(set(s) == MAMMAL for s in splits(t))
print("\nMonophyly of the five mammalian EAA1-type sequences "
      "(SLC1A3-252 + 4 vertebrate homologues):")
for k, v in checks.items():
    print(f"  {k:<14}: {'recovered' if v else 'NOT recovered'}")

with open("out/tree_comparison_summary.json", "w") as fh:
    json.dump(dict(congruence=results, mammalian_clade_recovered=checks),
              fh, indent=2, default=str)
print("\nWrote out/TableS4_pairwise_distance_matrix.csv, out/TableS5_tree_congruence.csv")
