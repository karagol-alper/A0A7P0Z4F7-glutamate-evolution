# Analysis scripts

Every quantitative statement in the revised manuscript is produced by one of these. They expect to be run from a working directory containing:

```
data/        aln.fa, aln.fa.treefile, aln.fa.contree      (from IQTREE3/ in the project repo)
out/         created by the scripts
fig/         created by the scripts
cif/         AlphaFold3 model_0 CIF files                 (extracted from AlphaFold3/*.zip)
```

and a clone of the project repository at `/home/claude/repo`. Paths to the repository and to the uploaded `Supplementary_Table_S1.csv` are at the top of each script that needs them.

## Dependencies

```
pip install piqtree dendropy biopython pandas numpy scipy matplotlib openpyxl tabulate
```

`piqtree` supplies IQ-TREE 3 as a Python binding, so no separate IQ-TREE install is needed. Everything else is standard.

## Run order

| Script | Produces | Notes |
|---|---|---|
| `01_model_selection.py` | Table S3, S4 | ~4 min; fits 120 models |
| `02_tree_comparison.py` | Tables S6, S7 | ~4 min; includes a 1000-replicate bootstrap |
| `03a_search_chunk.py` | `out/searches_*.nwk` | run as `03a_search_chunk.py "LG+G4" 1001 1011`, then again for `"VT+G4"`; ~18 s per search |
| `03b_stability_summary.py` | Table S8 | aggregates the stored searches; deterministic |
| `04_alphafold_confidence.py` | Table S12 | reads the AlphaFold3 zips directly |
| `05_ancestral_reliability.py` | Tables S9, S13 | reads `aln.fa.state` |
| `06_motif_statistics.py` | Table S10 | |
| `07_motif_independence.py` | Table S11 inputs | |
| `08_node_support.py` | Table S5 | parses support values from the treefile |
| `09_chou_fasman.py` | Table S2 | |
| `10_cf_context.py` | Table S14 | the 521-window control |
| `11_figures.py` | Figures S1–S3 | |
| `12_main_figures.py` | Figures 1–3 | needs `structviz.py` and `cif/` |
| `13_regenerate_supplementary.py` | Tables S6, S11 (final) | replaces the stochastic Table S6 row with a summary over all stored searches |
| `14_build_supplementary.py` | `Supplementary_Tables_S1-S14.xlsx` | applies the published numbering |
| `15_build_si_tables.py` | `ms/si_body.md` | redirect stdout |
| `structviz.py` | — | module: renders CIF backbones coloured by pLDDT |
| `renumber_supp.py` | — | utility used once to renumber supplementary items into citation order |

Run `13` after `03b` and `02`, since it reads their outputs.

## A note on numbering

Files under `out/` keep the numbers they were created with; the published supplementary tables are numbered in order of first citation. The mapping is applied in `14_build_supplementary.py` and `15_build_si_tables.py`, and is documented in the docstring of the latter:

```
S1  <- TableS1   (blast hits)          S8  <- TableS6   (split recovery)
S2  <- TableS12  (chou-fasman)         S9  <- TableS8   (ancestral reliability)
S3  <- TableS2   (model selection)     S10 <- TableS10  (motif expectation)
S4  <- TableS3   (LRTs)                S11 <- TableS14  (motif independence)
S5  <- TableS11  (node support)        S12 <- TableS7   (alphafold confidence)
S6  <- TableS5   (tree congruence)     S13 <- TableS9   (per-site posteriors)
S7  <- TableS4   (pairwise distances)  S14 <- TableS13  (EAA1 windows)
```

Renaming the `out/` files to match would be tidier, but it would also silently invalidate anyone's notes against the intermediate outputs already in the repository, so the mapping is made explicit instead.

## What is and is not reproducible

Deterministic given the deposited inputs: everything except the maximum-likelihood tree search. Independent searches do not converge on one topology on this 47-site alignment, which is why `03a` stores its trees and `13` summarises over them rather than reporting a single run. Re-running `03a` with the same seeds reproduces the stored searches; re-running `02`'s bootstrap will not reproduce byte-identical trees, which is the reason the model-comparison row of Table S6 is reported as a median and range.
