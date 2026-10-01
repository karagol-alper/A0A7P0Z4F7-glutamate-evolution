"""Package the supplementary tables into a single Excel workbook with an index sheet."""
import os

import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

OUT = "/mnt/user-data/outputs/Supplementary/Supplementary_Tables_S1-S14.xlsx"

TABLES = [
    ("S1", "BLAST hits", "out/TableS1_blast_hits.csv",
     "Complete blastp output for query A0A7P0Z4F7: percent identity, alignment length, "
     "mismatches, gap openings, query and subject coordinates, E-value, bit score and "
     "percent positives. All 100 hits are listed; 3 are statistically significant."),
    ("S2", "Chou-Fasman", "out/TableS12_chou_fasman.csv",
     "Chou-Fasman mean propensities with threshold comparisons, nucleation tests and the "
     "resulting segment assignment for the motif, the isoform, three homologues and two "
     "ancestral sequences."),
    ("S3", "Model selection", "out/TableS2_model_selection.csv",
     "Substitution-model comparison over 120 fitted models: log-likelihood, free parameters, "
     "tree length, AIC, AICc and BIC, ranked by BIC. VT+G4 is preferred, not the LG+G4 used "
     "in the original analysis."),
    ("S4", "Likelihood ratio tests", "out/TableS3_likelihood_ratio_tests.csv",
     "Nested likelihood-ratio tests against LG+G4. Gamma rate heterogeneity is strongly "
     "supported; invariant sites and free-rate heterogeneity are not."),
    ("S5", "Node support", "out/TableS11_node_support.csv",
     "SH-aLRT and bootstrap support for every internal branch of the maximum-likelihood tree, "
     "with descriptive names for the lineage each branch subtends."),
    ("S6", "Tree congruence", "out/TableS5_tree_congruence.csv",
     "Raw and normalised Robinson-Foulds distances and Common Nodes counts between "
     "reconstructions. Comparisons involving independent searches are summarised over all "
     "stored searches, because a single search is not reproducible on this alignment."),
    ("S7", "Pairwise distances", "out/TableS4_pairwise_distance_matrix.csv",
     "Kimura-corrected protein distances from global pairwise alignments (BLOSUM62, gap open "
     "11, extend 1) of all 171 sequence pairs. Input to the neighbour-joining tree."),
    ("S8", "Split recovery", "out/TableS6_split_recovery.csv",
     "Frequency with which each bipartition was recovered across 10 independent "
     "maximum-likelihood searches under each of LG+G4 and VT+G4."),
    ("S9", "Ancestral reliability", "out/TableS8_ancestral_reliability.csv",
     "Reliability of the marginal ancestral sequence reconstruction at every internal node: "
     "mean maximum posterior, proportion of sites above 0.80 and 0.95, and the number of sites "
     "at which no state exceeds 0.20."),
    ("S10", "Motif chance expectation", "out/TableS10_motif_chance_expectation.csv",
     "Expected number of exact motif occurrences in a database the size of nr under an i.i.d. "
     "amino-acid background, with Poisson probabilities, for the 10-mer, the 8-mer core and "
     "the full 22-residue isoform."),
    ("S11", "Motif hit independence", "out/TableS14_motif_hit_independence.csv",
     "Alignment geometry and subject-position clustering for the motif-bearing hits, showing "
     "that they are not independent occurrences."),
    ("S12", "AlphaFold3 confidence", "out/TableS7_alphafold_confidence.csv",
     "Confidence metrics for the top-ranked model of every AlphaFold3 prediction: mean, median "
     "and range of per-atom pLDDT, proportion of atoms above 70, pTM, ipTM, ranking score and "
     "clash indicator."),
    ("S13", "Ancestral posteriors", "out/TableS9_ancestral_per_site_posteriors.csv",
     "Per-site maximum posterior probability for the three ancestral nodes used in the "
     "manuscript."),
    ("S14", "EAA1 window propensities", "out/TableS13_EAA1_window_propensities.csv",
     "Mean alpha and beta propensities and the Chou-Fasman call for all 521 overlapping "
     "22-residue windows of canonical EAA1 (P43003)."),
]

HDR_FILL = PatternFill("solid", fgColor="DDE5EE")
TITLE = Font(name="Arial", size=12, bold=True)
HDR = Font(name="Arial", size=10, bold=True)
BODY = Font(name="Arial", size=10)

with pd.ExcelWriter(OUT, engine="openpyxl") as xw:
    idx = pd.DataFrame(
        [{"Table": t, "Sheet": f"Table {t}", "Short name": n, "Description": d}
         for t, n, _, d in TABLES])
    idx.to_excel(xw, sheet_name="Index", index=False)
    for tag, name, path, desc in TABLES:
        df = pd.read_csv(path)
        df.to_excel(xw, sheet_name=f"Table {tag}", index=False)
        print(f"Table {tag}: {df.shape[0]} rows x {df.shape[1]} cols  ({name})")

wb = load_workbook(OUT)
for ws in wb.worksheets:
    ws.freeze_panes = "A2"
    for cell in ws[1]:
        cell.font = HDR
        cell.fill = HDR_FILL
        cell.alignment = Alignment(vertical="top", wrap_text=True)
    for row in ws.iter_rows(min_row=2):
        for cell in row:
            cell.font = BODY
            cell.alignment = Alignment(vertical="top")
    for col in ws.columns:
        letter = get_column_letter(col[0].column)
        longest = max((len(str(c.value)) for c in col if c.value is not None), default=10)
        ws.column_dimensions[letter].width = min(max(longest + 2, 10), 58)

ws = wb["Index"]
ws.column_dimensions["D"].width = 90
for row in ws.iter_rows(min_row=2, min_col=4, max_col=4):
    for cell in row:
        cell.alignment = Alignment(vertical="top", wrap_text=True)
        ws.row_dimensions[cell.row].height = 46
wb.save(OUT)
print(f"\nWrote {OUT}  ({os.path.getsize(OUT)/1024:.0f} kB, {len(wb.worksheets)} sheets)")
