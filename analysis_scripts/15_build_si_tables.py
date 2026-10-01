"""
Render the seven supplementary tables reproduced in full in the Supplementary
Information document, as Markdown, in ascending S-number order.

Writes to stdout; redirect into ms/si_body.md, which is concatenated with
si_head.md and si_figs.md and converted by pandoc.

Note on numbering: the files under out/ keep the numbers they were created with,
while the published supplementary tables are numbered in order of first citation.
The mapping is applied here and in 14_build_supplementary.py, and is:

    published  out/ file                     published  out/ file
    S1   <-  TableS1  (blast hits)           S8   <-  TableS6  (split recovery)
    S2   <-  TableS12 (chou-fasman)          S9   <-  TableS8  (ancestral reliability)
    S3   <-  TableS2  (model selection)      S10  <-  TableS10 (motif expectation)
    S4   <-  TableS3  (LRTs)                 S11  <-  TableS14 (motif independence)
    S5   <-  TableS11 (node support)         S12  <-  TableS7  (alphafold confidence)
    S6   <-  TableS5  (tree congruence)      S13  <-  TableS9  (per-site posteriors)
    S7   <-  TableS4  (pairwise distances)   S14  <-  TableS13 (EAA1 windows)
"""
import pandas as pd


def sect(num, title, note, df):
    print(f"## Supplementary Table {num}. {title}\n")
    print(note + "\n")
    print(df.to_markdown(index=False))
    print()


d = pd.read_csv("out/TableS12_chou_fasman.csv")
sect("S2", "Chou–Fasman propensities and segment assignment",
     "Helix former: P(α) > 1.03; sheet former: P(β) > 1.05; indifference at 1.00. The call "
     "follows the standard Chou–Fasman rule, assigning a segment to the state with the higher "
     "mean propensity. Every sequence listed exceeds 1.00 for both states.",
     pd.DataFrame({"Sequence": d.sequence_label, "aa": d.length,
                   "Mean P(α)": d.mean_P_alpha.round(3),
                   "Mean P(β)": d.mean_P_beta.round(3),
                   "P(α) − P(β)": d.delta_alpha_minus_beta.round(3),
                   "Call": d.chou_fasman_call}))

d = pd.read_csv("out/TableS3_likelihood_ratio_tests.csv")
sect("S4", "Nested likelihood-ratio tests",
     "Fitted on the 19-sequence, 47-site alignment. Gamma-distributed rate heterogeneity is "
     "strongly supported; a proportion of invariant sites and free-rate heterogeneity are not. "
     "Empirical frequencies improve the likelihood but cost 19 parameters, which BIC rejects.",
     pd.DataFrame({"Null model": d.null, "Alternative": d.alt,
                   "ln L (null)": d.lnL_null.round(2), "ln L (alt)": d.lnL_alt.round(2),
                   "2Δln L": d.LR_statistic.map(lambda x: f"{x:.3g}"), "df": d.df,
                   "P": d.p_value.map(lambda x: f"{x:.3g}")}))

d = pd.read_csv("out/TableS11_node_support.csv")
sect("S5", "Branch support",
     "Maximum-likelihood tree (LG+G4), 1000 bootstrap and 1000 SH-aLRT replicates. Three of 16 "
     "internal branches reach bootstrap 70%; eleven fall below 50%. Lineage descriptions for "
     "each node are given in the machine-readable version.",
     pd.DataFrame({"Node": d.iqtree_node, "Descendants": d.n_descendant_sequences,
                   "SH-aLRT %": d.SH_aLRT_pct, "Bootstrap %": d.bootstrap_pct,
                   "Includes A0A7P0Z4F7": d.contains_A0A7P0Z4F7.map({True: "yes", False: "—"})}))

d = pd.read_csv("out/TableS5_tree_congruence.csv")
sect("S6", "Topological congruence",
     "Normalised RF is RF/(2n − 6) with n = 19, giving a maximum of 32; there are 16 internal "
     "bipartitions per tree. Comparisons involving independent searches are summarised over "
     "all stored searches rather than one pair, because searches on this alignment do not "
     "converge on a single topology.",
     pd.DataFrame({"Comparison": d.tree_1 + " vs " + d.tree_2, "RF": d.RF_raw.astype(str),
                   "Normalised RF": d.RF_normalised.astype(str),
                   "Common nodes": d.common_nodes.astype(str)}))

d = pd.read_csv("out/TableS8_ancestral_reliability.csv")
sect("S9", "Ancestral reconstruction reliability",
     "Marginal empirical-Bayes reconstruction. Node 4's mean posterior of 1.000 is an artefact "
     "of a zero-length branch, which makes its reconstruction a copy of terminal sequence "
     "HEY3684526.1 carrying no independent ancestral information.",
     pd.DataFrame({"Node": d.node, "aa": d.reconstructed_length,
                   "Mean max posterior": d.mean_max_posterior.round(3),
                   "% sites PP ≥ 0.80": d.pct_sites_pp_ge80.round(1),
                   "Sites PP < 0.20": d.n_sites_essentially_uninformative}))

d = pd.read_csv("out/TableS10_motif_chance_expectation.csv")
sect("S10", "Chance expectation for exact motif occurrences",
     "Expectation under an i.i.d. amino-acid background, for two estimates of the effective "
     "size of nr. The Poisson probability assumes independent occurrences; Table S11 shows "
     "that assumption fails for the observed hits.",
     pd.DataFrame({"Motif": d.motif, "aa": d.length, "Database": d.database,
                   "Expected by chance": d.expected_exact_matches.map(lambda x: f"{x:.3g}"),
                   "Observed": d.observed_matches,
                   "P(≥ observed)": d.P_observed_or_more.map(lambda x: f"{x:.3g}")}))

d = pd.read_csv("out/TableS7_alphafold_confidence.csv")
sect("S12", "AlphaFold3 model confidence",
     "Top-ranked model of each prediction. pLDDT above 70 indicates confident backbone "
     "placement, 50–70 low confidence and below 50 very low; ipTM above 0.8 indicates a "
     "confident interface and below 0.6 one that should not be interpreted. Every oligomeric "
     "assembly falls below both thresholds.",
     pd.DataFrame({"Assembly": d.assembly, "State": d.state, "Chains": d.n_chains,
                   "Mean pLDDT": d.mean_pLDDT.round(1),
                   "% atoms ≥70": d.pct_atoms_pLDDT_ge70.round(1),
                   "pTM": d.ptm, "ipTM": d.iptm}))
