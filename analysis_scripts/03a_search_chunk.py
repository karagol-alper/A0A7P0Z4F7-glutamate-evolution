"""Run a chunk of independent ML searches and append the resulting trees to disk.

Usage: python3 03a_search_chunk.py MODEL SEED_START SEED_END
"""
import sys

import piqtree
from cogent3 import load_aligned_seqs

model, s0, s1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
aln = load_aligned_seqs("data/aln.fa", moltype="protein")
out = f"out/searches_{model.replace('+', '_')}.nwk"

with open(out, "a") as fh:
    for seed in range(s0, s1):
        t = piqtree.build_tree(aln, model, rand_seed=seed, num_threads=1)
        fh.write(f"{seed}\t{t.get_newick(with_distances=True)}\n")
        fh.flush()
        print(f"{model} seed {seed} done", flush=True)
