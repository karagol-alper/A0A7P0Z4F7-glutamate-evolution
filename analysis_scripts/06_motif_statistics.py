"""
Analysis 6 -- Is the recurrence of WLDSLLAIDA more than would be expected by chance?

Addresses Reviewer 2 pt 5 ("recurrence of short motifs ~10 residues is not
uncommon and can arise by chance ... additional statistical analysis would be
required"), Reviewer 2 pt 6 (weak E-values over-interpreted), Reviewer 1
(convergent evolution never considered), and Reviewer 3 (state whether the
LDSLLAID matches are significant).

Three independent lines of evidence:
  (a) analytic expectation of exact 10-mer occurrences in a database the size
      of NCBI nr, under an i.i.d. background amino-acid composition;
  (b) the same calculation for the full 22-residue isoform, as a positive
      control showing the method distinguishes signal from noise;
  (c) the BLAST E-values actually reported for these hits.
"""
import json
import math

import numpy as np
import pandas as pd
from scipy.stats import poisson

# ---------------------------------------------------------------- background
# Robinson & Robinson (1991) / UniProtKB-TrEMBL 2025 background frequencies.
# Values are the standard composition used for BLAST amino-acid statistics.
BG = {
    "A": 0.0825, "R": 0.0553, "N": 0.0406, "D": 0.0545, "C": 0.0137,
    "Q": 0.0393, "E": 0.0675, "G": 0.0707, "H": 0.0227, "I": 0.0596,
    "L": 0.0966, "K": 0.0584, "M": 0.0242, "F": 0.0386, "P": 0.0470,
    "S": 0.0656, "T": 0.0534, "W": 0.0108, "Y": 0.0292, "V": 0.0687,
}
assert abs(sum(BG.values()) - 1.0) < 0.02, sum(BG.values())

MOTIF10 = "WLDSLLAIDA"
MOTIF8 = "LDSLLAID"
ISOFORM22 = "NIWLDSLLAIDARMLVLRTTRT"

# Effective size of the searched database. NCBI nr at the time of the search
# held ~1.0e9 sequences; mean protein length ~330 aa gives ~3.3e11 residues.
# Two scenarios are reported so the conclusion does not hinge on one estimate.
DB_RESIDUES = {"nr (conservative, 1.0e11 aa)": 1.0e11,
               "nr (realistic, 3.3e11 aa)": 3.3e11}

# observed exact matches in the authors' own BLAST output
OBSERVED_10MER = 5          # HEY3035445.1, HEY3034229.1, HEX7269988.1, HEV8279095.1, HKA97086.1
OBSERVED_8MER_LIKE = 13     # the LDSLLAID-containing set listed in the manuscript


def pmotif(motif):
    p = 1.0
    for a in motif:
        p *= BG[a]
    return p


rows = []
for motif, label, observed in [
    (MOTIF10, "WLDSLLAIDA (10-mer, 100% identity hits)", OBSERVED_10MER),
    (MOTIF8, "LDSLLAID (8-mer core)", OBSERVED_8MER_LIKE),
    (ISOFORM22, "NIWLDSLLAIDARMLVLRTTRT (full 22-mer isoform)", 3),
]:
    p = pmotif(motif)
    for db_label, N in DB_RESIDUES.items():
        expected = p * N
        # P(X >= observed) under Poisson with that mean
        p_ge = poisson.sf(observed - 1, expected) if expected > 0 else 0.0
        rows.append(dict(
            motif=motif, description=label, length=len(motif),
            database=db_label, db_residues=N,
            prob_per_position=p, expected_exact_matches=expected,
            observed_matches=observed,
            P_observed_or_more=p_ge,
        ))

df = pd.DataFrame(rows)
df.to_csv("out/TableS10_motif_chance_expectation.csv", index=False)

pd.set_option("display.width", 250)
print("=== Expected number of EXACT matches by chance alone ===")
for _, r in df.iterrows():
    print(f"\n{r['description']}")
    print(f"  database            : {r['database']}")
    print(f"  P(motif at a given position) = {r['prob_per_position']:.3e}")
    print(f"  expected exact matches       = {r['expected_exact_matches']:.3g}")
    print(f"  observed                     = {r['observed_matches']}")
    print(f"  P(>= observed | chance)      = {r['P_observed_or_more']:.3g}")

# ------------------------------------------------------------------ summary
print("\n" + "=" * 70)
e10 = df[(df.motif == MOTIF10) & (df.db_residues == 3.3e11)].iloc[0]
e22 = df[(df.motif == ISOFORM22) & (df.db_residues == 3.3e11)].iloc[0]
print(f"10-mer WLDSLLAIDA : ~{e10['expected_exact_matches']:.1f} exact copies expected "
      f"by chance; {OBSERVED_10MER} observed -> P = {e10['P_observed_or_more']:.2f}")
print(f"22-mer isoform    : ~{e22['expected_exact_matches']:.2e} expected by chance; "
      f"its mammalian matches are therefore NOT attributable to chance")
print("=" * 70)

# ---------------------------------------------- BLAST E-values for these hits
sup = pd.read_csv("/mnt/user-data/uploads/Supplementary_Table_S1.csv")
motif_hits = ["HEY3035445.1", "HEY3034229.1", "HEX7269988.1", "HEV8279095.1", "HKA97086.1"]
sub = sup[sup.Subject_ID.isin(motif_hits)]
print("\n=== BLAST statistics actually reported for the 100%-identity motif hits ===")
print(sub[["Subject_ID", "Percent_Identity", "Alignment_Length",
           "E_value", "Bit_Score"]].to_string(index=False))
print(f"\nAll five have E = {sub.E_value.unique()}, i.e. ~{sub.E_value.iloc[0]:.0f} such "
      f"alignments are expected by chance in a search of this database.")

ldsl = ["WP_280292205.1", "WP_371039922.1", "WP_012272903.1", "WP_338747024.1",
        "MCE7761539.1", "WP_406666753.1", "WP_182369622.1", "WP_229609235.1",
        "WP_060514690.1", "CAI3805646.1", "WP_064302260.1", "WP_060494541.1",
        "WP_075933238.1"]
sub2 = sup[sup.Subject_ID.isin(ldsl)]
print(f"\nThe 13 LDSLLAID-containing hits: alignment length "
      f"{sorted(sub2.Alignment_Length.unique())}, identity "
      f"{sorted(sub2.Percent_Identity.unique())}%, E-value "
      f"{sorted(sub2.E_value.unique())}, bit score {sorted(sub2.Bit_Score.unique())}")

# top mammalian hits for contrast
top = sup[sup.E_value < 1e-5]
print("\n=== For contrast, the hits that ARE statistically significant ===")
print(top[["Subject_ID", "Percent_Identity", "Alignment_Length", "E_value",
           "Bit_Score"]].to_string(index=False))

with open("out/motif_statistics_summary.json", "w") as fh:
    json.dump(dict(
        background="Robinson & Robinson amino-acid composition",
        expected_10mer_nr=float(e10["expected_exact_matches"]),
        observed_10mer=OBSERVED_10MER,
        P_10mer=float(e10["P_observed_or_more"]),
        expected_22mer_nr=float(e22["expected_exact_matches"]),
        blast_E_motif_hits=float(sub.E_value.iloc[0]),
        blast_E_ldsllaid_hits=sorted(sub2.E_value.unique().tolist()),
    ), fh, indent=2)
print("\nWrote out/TableS10_motif_chance_expectation.csv")
