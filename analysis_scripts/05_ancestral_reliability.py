"""
Analysis 5 -- Reliability of the ancestral sequence reconstructions.

The manuscript predicts structures for the ancestral sequences at Node 1,
Node 4 and Node 5 and draws evolutionary conclusions from them. This script
quantifies, site by site, how much information the reconstruction actually
carries, using the empirical-Bayes posterior probabilities IQ-TREE wrote to
aln.fa.state.

Addresses Reviewer 2 pt 9 (marginal vs joint reconstruction must be stated)
and underpins the toned-down claims about ancestral states.
"""
import json

import numpy as np
import pandas as pd

AA = list("ARNDCQEGHILKMFPSTWYV")

state = pd.read_csv("/home/claude/repo/IQTREE3/aln.fa.state", sep="\t", comment="#")
print("columns:", list(state.columns)[:6], "...")
print("nodes:", sorted(state.Node.unique()))

pcols = [f"p_{a}" for a in AA]

rows = []
for node, sub in state.groupby("Node"):
    sub = sub.sort_values("Site")
    probs = sub[pcols].to_numpy(dtype=float)
    maxpp = probs.max(axis=1)
    is_gap = (sub["State"] == "-").to_numpy()
    nz = ~is_gap
    seq = "".join(sub["State"].tolist()).replace("-", "")
    rows.append(dict(
        node=node, n_sites=len(sub), n_gap_sites=int(is_gap.sum()),
        reconstructed_length=len(seq),
        mean_max_posterior=float(maxpp.mean()),
        mean_max_posterior_non_gap=float(maxpp[nz].mean()) if nz.any() else np.nan,
        pct_sites_pp_ge95=float((maxpp >= 0.95).mean() * 100),
        pct_sites_pp_ge80=float((maxpp >= 0.80).mean() * 100),
        pct_sites_pp_lt50=float((maxpp < 0.50).mean() * 100),
        n_sites_essentially_uninformative=int((maxpp < 0.20).sum()),
        sequence=seq,
    ))

df = pd.DataFrame(rows).sort_values("node").reset_index(drop=True)
df.to_csv("out/TableS8_ancestral_reliability.csv", index=False)

pd.set_option("display.width", 250)
print("\n=== Ancestral reconstruction reliability (all nodes) ===")
print(df[["node", "reconstructed_length", "mean_max_posterior",
          "pct_sites_pp_ge95", "pct_sites_pp_ge80", "pct_sites_pp_lt50",
          "n_sites_essentially_uninformative"]]
      .to_string(index=False, float_format=lambda x: f"{x:.3f}"))

print("\n=== Nodes used in the manuscript ===")
focus = df[df.node.isin(["Node1", "Node4", "Node5"])]
for _, r in focus.iterrows():
    print(f"\n{r['node']}: {r['sequence']}")
    print(f"  length {r['reconstructed_length']}, mean max-posterior "
          f"{r['mean_max_posterior']:.3f}, "
          f"{r['pct_sites_pp_ge80']:.1f}% of sites with PP>=0.80, "
          f"{r['n_sites_essentially_uninformative']} sites with PP<0.20")

# per-site detail for the three focal nodes, for the supplement
detail = state[state.Node.isin(["Node1", "Node4", "Node5"])].copy()
detail["max_posterior"] = detail[pcols].max(axis=1)
detail[["Node", "Site", "State", "max_posterior"]].to_csv(
    "out/TableS9_ancestral_per_site_posteriors.csv", index=False)

# how many sites of the WLDSLLAIDA-bearing block are well supported?
# alignment columns 17-26 carry the W-L-D-S-L-L-A-I-D-A block
motif_cols = list(range(17, 27))
print("\n=== Posterior support across the motif block (alignment columns 17-26) ===")
for node in ["Node1", "Node4", "Node5"]:
    sub = state[(state.Node == node) & (state.Site.isin(motif_cols))].sort_values("Site")
    mp = sub[pcols].max(axis=1).to_numpy()
    print(f"  {node}: states {''.join(sub.State)}  mean PP {mp.mean():.3f}  min PP {mp.min():.3f}")

with open("out/ancestral_reliability.json", "w") as fh:
    json.dump(df.to_dict("records"), fh, indent=2)
print("\nWrote out/TableS8_ancestral_reliability.csv, out/TableS9_ancestral_per_site_posteriors.csv")
