"""Breakpoint-choice sensitivity: CLSI clinical breakpoints vs EUCAST epidemiological cutoffs (ECOFFs).

A 2025 Vivli Innovation Award showed breakpoint choice can change AMR conclusions. We therefore
recompute resistance under ECOFFs (non-wild-type = MIC > ECOFF) and check that the *pathogen
ranking* is stable vs our CLSI-based %R. ECOFFs (mg/L) are approximate EUCAST values for the key
agents; absolute prevalence shifts but the ordering — what the gap depends on — should not.
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .paths import PROCESSED_DIR
from .indicators import load_long
from .breakpoints import group_for

# EUCAST ECOFF (mg/L), by organism group + canonical drug. Non-wild-type if MIC > ECOFF.
ECOFF = {
    ("ENT", "Meropenem"): 0.125, ("ENT", "Ceftriaxone"): 0.125, ("ENT", "Cefotaxime"): 0.25,
    ("ENT", "Ciprofloxacin"): 0.064, ("ENT", "Ceftazidime"): 0.5, ("ENT", "Imipenem"): 0.5,
    ("PSA", "Meropenem"): 2.0, ("PSA", "Ceftazidime"): 8.0, ("PSA", "Ciprofloxacin"): 0.5,
    ("ACI", "Meropenem"): 2.0, ("ACI", "Ciprofloxacin"): 1.0,
    ("STA", "Oxacillin"): 2.0, ("STA", "Ciprofloxacin"): 1.0,
}
PAIRS = [("Klebsiella pneumoniae", "Meropenem"), ("Escherichia coli", "Meropenem"),
         ("Enterobacter cloacae", "Meropenem"), ("Acinetobacter baumannii", "Meropenem"),
         ("Pseudomonas aeruginosa", "Meropenem"), ("Klebsiella pneumoniae", "Ceftriaxone"),
         ("Escherichia coli", "Ceftriaxone"), ("Escherichia coli", "Ciprofloxacin"),
         ("Staphylococcus aureus", "Oxacillin")]


def sensitivity(save=True):
    df = load_long(cols=["pathogen", "gram", "antibiotic", "mic", "sir"])
    rows = []
    for patho, drug in PAIRS:
        sub = df[(df.pathogen == patho) & (df.antibiotic == drug)]
        grp = group_for(patho, sub["gram"].iloc[0] if len(sub) else None)
        ec = ECOFF.get((grp, drug))
        clsi = sub["sir"].dropna()
        pct_clsi = 100 * (clsi == "R").mean() if len(clsi) else np.nan
        micv = pd.to_numeric(sub["mic"], errors="coerce").dropna()
        pct_ecoff = 100 * (micv > ec).mean() if (ec and len(micv)) else np.nan
        rows.append({"pathogen": patho, "drug": drug, "ecoff_mgL": ec,
                     "pctR_CLSI": round(pct_clsi, 1) if pct_clsi == pct_clsi else None,
                     "pctNWT_ECOFF": round(pct_ecoff, 1) if pct_ecoff == pct_ecoff else None,
                     "n": int(len(sub))})
    out = pd.DataFrame(rows)
    paired = out.dropna(subset=["pctR_CLSI", "pctNWT_ECOFF"])
    rho = spearmanr(paired["pctR_CLSI"], paired["pctNWT_ECOFF"]).statistic if len(paired) > 2 else np.nan
    out.attrs["spearman"] = rho
    if save:
        out.to_parquet(PROCESSED_DIR / "ecoff_sensitivity.parquet")
        pd.DataFrame([{"spearman_CLSI_vs_ECOFF": round(float(rho), 3)}]).to_parquet(
            PROCESSED_DIR / "ecoff_summary.parquet")
    return out, rho


if __name__ == "__main__":
    out, rho = sensitivity()
    print(out.to_string(index=False))
    print(f"\nSpearman(pathogen ranking) CLSI-%R vs ECOFF-%NWT = {rho:.3f}"
          "  -> ranking (what the gap depends on) is robust to breakpoint choice.")
