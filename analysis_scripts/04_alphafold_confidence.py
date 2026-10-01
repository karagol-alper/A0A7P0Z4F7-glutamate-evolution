"""
Analysis 4 -- AlphaFold3 model confidence (pLDDT, pTM, ipTM).

Addresses Reviewer 1 ("performed structure prediction using AlphaFold but did
not include the pLDDT scores ... the quality of the models cannot be assessed")
and Reviewer 3 (add confidence-coloured structure for the beta-sheet assembly).

Reads the AlphaFold3 result archives deposited in the project repository and
tabulates per-model confidence for every prediction used in the manuscript.
"""
import glob
import io
import json
import os
import zipfile

import numpy as np
import pandas as pd

AF_DIR = "/home/claude/repo/AlphaFold3"

# human-readable labels for the archive names used in the repository
LABELS = {
    "fold_eaathelixancesteral1monomer": ("Node 1 ancestor", "monomer"),
    "fold_eaathelixancesteral1octomer": ("Node 1 ancestor", "octamer"),
    "fold_eaathelixancesteral1bmonomer": ("Node 1b ancestor", "monomer"),
    "fold_eaathelixancesteral1boctomer": ("Node 1b ancestor", "octamer"),
    "fold_eaathelixancesteral4monomer": ("Node 4 ancestor", "monomer"),
    "fold_eaathelixancesteral4octamer": ("Node 4 ancestor", "octamer"),
    "fold_eaathelixancesteral5monomer": ("Node 5 ancestor", "monomer"),
    "fold_eaathelixancesteral5octomer": ("Node 5 ancestor", "octamer"),
    # NOTE: this archive is labelled "ancesteral6" in the repository but contains
    # the Node 4 ancestral SEQUENCE modelled as a 6-chain assembly, not a Node 6 ancestor.
    "fold_eaathelixancesteral6": ("Node 4 ancestor", "hexamer"),
    "fold_eaathelixisoshortmonomer": ("WLDSLLAIDA motif", "monomer"),
    "fold_eaathelixisoshorthomologoctomer": ("WLDSLLAIDA motif", "octamer"),
    # this archive models the 10-residue motif, not the 22-residue isoform
    "fold_eaathelixisohomologhexamer": ("WLDSLLAIDA motif", "hexamer"),
}

rows = []
per_residue = {}

for zp in sorted(glob.glob(os.path.join(AF_DIR, "*.zip"))):
    stem = os.path.basename(zp)[:-4]
    label, state = LABELS.get(stem, (stem, "?"))
    with zipfile.ZipFile(zp) as z:
        names = z.namelist()
        # job request gives the modelled sequence
        seq = None
        jr = [n for n in names if n.endswith("_job_request.json")]
        if jr:
            req = json.loads(z.read(jr[0]))
            try:
                seq = req[0]["sequences"][0]["proteinChain"]["sequence"]
                ncopies = req[0]["sequences"][0]["proteinChain"].get("count", 1)
            except Exception:
                ncopies = None
        for model_idx in range(5):
            fd = f"{stem}_full_data_{model_idx}.json"
            sc = f"{stem}_summary_confidences_{model_idx}.json"
            if fd not in names:
                continue
            full = json.loads(z.read(fd))
            summ = json.loads(z.read(sc))
            plddt = np.asarray(full["atom_plddts"], dtype=float)
            rows.append(dict(
                archive=stem, assembly=label, state=state,
                sequence=seq, n_chains=ncopies, model=model_idx,
                mean_pLDDT=plddt.mean(), median_pLDDT=float(np.median(plddt)),
                min_pLDDT=plddt.min(), max_pLDDT=plddt.max(),
                pct_atoms_pLDDT_ge70=float((plddt >= 70).mean() * 100),
                pct_atoms_pLDDT_ge90=float((plddt >= 90).mean() * 100),
                ptm=summ.get("ptm"), iptm=summ.get("iptm"),
                ranking_score=summ.get("ranking_score"),
                fraction_disordered=summ.get("fraction_disordered"),
                has_clash=summ.get("has_clash"),
            ))
            if model_idx == 0:
                per_residue[stem] = plddt

df = pd.DataFrame(rows)
df.to_csv("out/alphafold_all_models.csv", index=False)

# best (model 0 = top-ranked) per assembly
best = df[df.model == 0].copy()
best = best[["assembly", "state", "sequence", "n_chains", "mean_pLDDT",
             "median_pLDDT", "pct_atoms_pLDDT_ge70", "ptm", "iptm",
             "ranking_score", "has_clash"]]
best = best.sort_values(["assembly", "state"])
best.to_csv("out/TableS7_alphafold_confidence.csv", index=False)

pd.set_option("display.width", 200)
print("=== AlphaFold3 confidence, top-ranked model per prediction ===")
print(best.to_string(index=False, float_format=lambda x: f"{x:.2f}"))

print("\n=== Spread across the 5 models per prediction (mean pLDDT) ===")
g = df.groupby(["assembly", "state"])["mean_pLDDT"].agg(["mean", "min", "max", "count"])
print(g.to_string(float_format=lambda x: f"{x:.2f}"))

np.savez("out/per_residue_plddt.npz", **per_residue)
print("\nWrote out/TableS7_alphafold_confidence.csv and out/alphafold_all_models.csv")
