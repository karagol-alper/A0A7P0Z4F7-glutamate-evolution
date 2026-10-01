"""
Analysis 1 -- Substitution-model comparison and likelihood-ratio tests.
Addresses Reviewer 2, point 10 (log-likelihood reported without model comparison).

Runs ModelFinder over a panel of empirical amino-acid exchangeability matrices
and rate-heterogeneity models on the 19-sequence x 47-site alignment, computes
AIC/AICc/BIC, and performs nested likelihood-ratio tests against LG+G4.
"""
import json
import math
import piqtree
import pandas as pd
from cogent3 import load_aligned_seqs
from scipy.stats import chi2

aln = load_aligned_seqs("data/aln.fa", moltype="protein")
n_sites = len(aln)
print(f"Alignment: {aln.num_seqs} sequences x {n_sites} sites")

MODELS = ["LG", "WAG", "JTT", "Dayhoff", "VT", "Blosum62", "cpREV", "rtREV", "PMB", "mtMAM"]
RATES = ["", "G4", "I", "I+G4", "R2", "R3"]

mf = piqtree.model_finder(
    aln, model_set=MODELS, rate_set=RATES, rand_seed=1, num_threads=1
)

rows = []
for name, val in mf.model_stats.items():
    lnL, k = val.lnL, val.nfp
    aic = -2 * lnL + 2 * k
    denom = n_sites - k - 1          # AICc undefined when k >= n_sites-1
    aicc = aic + (2 * k * (k + 1) / denom) if denom > 0 else float("nan")
    bic = -2 * lnL + k * math.log(n_sites)
    rows.append(
        dict(model=name, lnL=lnL, n_free_params=k, tree_length=val.tree_length,
             AIC=aic, AICc=aicc, BIC=bic)
    )

df = pd.DataFrame(rows).sort_values("BIC").reset_index(drop=True)
df["dBIC"] = df["BIC"] - df["BIC"].min()
df["dAIC"] = df["AIC"] - df["AIC"].min()
df.to_csv("out/TableS2_model_selection.csv", index=False)

print("\n=== Top 12 models by BIC ===")
print(df.head(12).to_string(index=False, float_format=lambda x: f"{x:.3f}"))

print(f"\nBest by BIC : {df.iloc[0]['model']}")
print(f"Best by AIC : {df.sort_values('AIC').iloc[0]['model']}")
print(f"ModelFinder best_bic={mf.best_bic}, best_aic={mf.best_aic}, best_aicc={mf.best_aicc}")

# ---- nested likelihood-ratio tests ----
S = {r["model"]: r for r in rows}


def lrt(null, alt, ddf):
    if null not in S or alt not in S:
        print(f"  (skipped {null} vs {alt}: not fitted)")
        return None
    d = 2 * (S[alt]["lnL"] - S[null]["lnL"])
    p = chi2.sf(d, ddf) if d > 0 else 1.0
    return dict(null=null, alt=alt, lnL_null=S[null]["lnL"], lnL_alt=S[alt]["lnL"],
                LR_statistic=d, df=ddf, p_value=p)


tests = [
    lrt("LG", "LG+G4", 1),
    lrt("LG", "LG+I", 1),
    lrt("LG+G4", "LG+I+G4", 1),
    lrt("LG+G4", "LG+F+G4", 19),
    lrt("LG+G4", "LG+R3", 2),
]
lrt_df = pd.DataFrame([t for t in tests if t])
lrt_df.to_csv("out/TableS3_likelihood_ratio_tests.csv", index=False)
print("\n=== Nested likelihood-ratio tests ===")
print(lrt_df.to_string(index=False, float_format=lambda x: f"{x:.4g}"))

with open("out/model_selection_summary.json", "w") as fh:
    json.dump(dict(n_sites=n_sites, n_models=len(rows),
                   best_bic=str(mf.best_bic), best_aic=str(mf.best_aic),
                   best_aicc=str(mf.best_aicc),
                   top_bic=df.head(5).to_dict("records")), fh, indent=2, default=str)
print("\nWrote out/TableS2_model_selection.csv and out/TableS3_likelihood_ratio_tests.csv")
