"""Genomic dimension from the ATLAS resistance-gene columns (carbapenemases, ESBLs).

Adds a mechanistic layer and, crucially, a genotype-phenotype concordance check that
*independently validates* our phenotypic resistance calls: isolates carrying a carbapenemase
gene should be far more often carbapenem-resistant than those without.

~5.5% of ATLAS isolates carry molecular testing (gene columns hold the specific variant, e.g.
KPC-2, NDM-1, OXA-48, CTX-M-15, when detected; blank otherwise).
"""
import numpy as np
import pandas as pd

from . import canon
from .geo import CONTINENT
from .paths import raw_path, PROCESSED_DIR

CARBAPENEMASE = ["KPC", "NDM", "OXA", "VIM", "IMP", "GES", "SPM", "GIM"]
ESBL = ["CTX-M-1", "CTX-M-2", "CTX-M-8/25", "CTX-M-9"]
GENES = CARBAPENEMASE + ESBL + ["SHV", "TEM", "CMY2", "DHA", "FOX", "ACT/MIR", "AMPC", "ACC",
                                "CMY I/MOX", "PER", "VEB"]
_NEG = {"", "NAN", "NEG", "NEGATIVE", "NONE", "NOT DETECTED", "ND", "NO"}


def _present(series):
    s = series.astype("string").str.strip().str.upper()
    return s.notna() & ~s.isin(_NEG)


def load_genes():
    f = raw_path("ATLAS")
    cols = ["Species", "Country", "Year", "Meropenem_I", "Imipenem_I"] + GENES
    df = pd.read_csv(f, usecols=cols, dtype=str, low_memory=False)
    pj = df["Species"].map(lambda x: canon.canon_pathogen(x)[0])
    df["pathogen"] = pj
    df["continent"] = df["Country"].map(lambda c: CONTINENT.get(canon.canon_country(c)))
    df["year"] = pd.to_numeric(df["Year"], errors="coerce")
    df["carba_pos"] = np.column_stack([_present(df[g]) for g in CARBAPENEMASE]).any(axis=1)
    df["esbl_pos"] = np.column_stack([_present(df[g]) for g in ESBL]).any(axis=1)
    df["molecular"] = df[GENES].notna().any(axis=1)
    df["mero_R"] = df["Meropenem_I"].eq("Resistant")
    return df


def concordance(save=True):
    """Genotype-phenotype: carbapenem resistance by carbapenemase-gene status, per pathogen."""
    df = load_genes()
    mol = df[df["molecular"] & df["pathogen"].notna()]
    rows = []
    for patho, g in mol.groupby("pathogen"):
        npos, nneg = int(g["carba_pos"].sum()), int((~g["carba_pos"]).sum())
        if npos < 20 or nneg < 20:
            continue
        rows.append({
            "pathogen": patho, "n_molecular": len(g),
            "carbapenemase_pos_pct": round(100 * g["carba_pos"].mean(), 1),
            "meroR_if_gene_pos": round(100 * g.loc[g["carba_pos"], "mero_R"].mean(), 1),
            "meroR_if_gene_neg": round(100 * g.loc[~g["carba_pos"], "mero_R"].mean(), 1),
        })
    out = pd.DataFrame(rows).sort_values("carbapenemase_pos_pct", ascending=False)
    out["concordance_gap_pts"] = (out["meroR_if_gene_pos"] - out["meroR_if_gene_neg"]).round(1)
    if save and len(out):
        out.to_parquet(PROCESSED_DIR / "genomics_concordance.parquet")
    return out


def mechanisms(save=True):
    """Dominant carbapenemase mechanism by continent (KPC vs NDM vs OXA-48-like ...)."""
    df = load_genes()
    pos = df[df["carba_pos"] & df["continent"].notna()].copy()

    def mech(row):
        for g in CARBAPENEMASE:
            if str(row[g]).strip().upper() not in _NEG and pd.notna(row[g]):
                return "OXA-48-like" if g == "OXA" else g
        return None
    pos["mechanism"] = pos[CARBAPENEMASE].apply(mech, axis=1)
    tab = (pos.groupby(["continent", "mechanism"]).size().rename("n").reset_index())
    tab["share"] = tab["n"] / tab.groupby("continent")["n"].transform("sum")
    if save and len(tab):
        tab.to_parquet(PROCESSED_DIR / "genomics_mechanism.parquet")
    return tab


if __name__ == "__main__":
    c = concordance()
    print("=== Genotype-phenotype concordance (carbapenemase gene vs meropenem-R) ===")
    print(c.to_string(index=False))
    print("\n=== Dominant carbapenemase mechanism by continent (top rows) ===")
    m = mechanisms()
    print(m.sort_values(["continent", "share"], ascending=[True, False]).head(15).to_string(index=False))
