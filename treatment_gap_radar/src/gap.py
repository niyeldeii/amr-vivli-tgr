"""Treatment Gap: join RNI vs RAI, classify quadrants, score the gap."""
import pandas as pd

from .paths import PROCESSED_DIR
from .rni import compute_rni
from .rai import compute_rai


def compute_gap():
    rni = compute_rni()[["who", "n_isolates", "RNI"]]
    rai = compute_rai()[["projects", "investment", "pipeline", "RAI"]]
    g = rni.join(rai, how="left")
    g["RAI"] = g["RAI"].fillna(g["RAI"].min())

    rni_mid = g["RNI"].median()
    rai_mid = g["RAI"].median()

    def quad(r):
        hi_need = r["RNI"] >= rni_mid
        hi_att = r["RAI"] >= rai_mid
        if hi_need and not hi_att:
            return "PRIORITY GAP (high need / low attention)"
        if hi_need and hi_att:
            return "Well-served (high need / high attention)"
        if not hi_need and hi_att:
            return "Possible over-investment (low need / high attention)"
        return "Low priority (low need / low attention)"

    g["quadrant"] = g.apply(quad, axis=1)
    g["gap_score"] = g["RNI"] - g["RAI"]      # >0 => under-served relative to need
    g = g.sort_values("gap_score", ascending=False)
    g.to_parquet(PROCESSED_DIR / "gap.parquet")
    return g


def compute_group_gap(save=True):
    """Gap at the Gram-class level -- the resolution the R&D Hub data ACTUALLY supports (avoids
    projecting class-level R&D onto species). Resistance burden (isolate-weighted mean RNI) vs
    external R&D investment ($) and pipeline, per Gram class. This is the rigorous primary view;
    the species-level quadrant is exploratory."""
    from .rai import load_projects
    rni = pd.read_parquet(PROCESSED_DIR / "rni.parquet")
    rni = rni[rni["gram"].isin(["negative", "positive", "afb"])]

    def wmean(s, w):
        return float((s * w).sum() / w.sum())
    grp = rni.groupby("gram").apply(
        lambda d: pd.Series({"n_isolates": int(d["n_isolates"].sum()),
                             "mean_RNI": round(wmean(d["RNI"], d["n_isolates"]), 3),
                             "n_pathogens": len(d)}), include_groups=False)

    proj = load_projects()
    pools = {"negative": proj["is_gn"], "positive": proj["is_gp"], "afb": proj["is_tb"]}
    grp["rd_usd_bn"] = [round(proj.loc[pools[g], "usd"].sum() / 1e9, 2) for g in grp.index]
    grp["rd_pipeline"] = [int(proj.loc[pools[g], "Product Name"].notna().sum()) for g in grp.index]
    # investment per unit need (lower => under-resourced relative to resistance burden)
    grp["usd_bn_per_RNI"] = (grp["rd_usd_bn"] / grp["mean_RNI"]).round(2)
    grp.index = grp.index.map({"negative": "Gram-negative", "positive": "Gram-positive", "afb": "Tuberculosis"})
    grp = grp.sort_values("mean_RNI", ascending=False)
    if save:
        grp.reset_index(names="group").to_parquet(PROCESSED_DIR / "gap_group.parquet")
    return grp


if __name__ == "__main__":
    print("=== Group-level gap (Gram-class resolution — rigorous primary view) ===")
    print(compute_group_gap().to_string())
    print()
    g = compute_gap()
    pd.set_option("display.width", 160)
    print(g[["who", "n_isolates", "RNI", "RAI", "gap_score", "quadrant"]].round(3).to_string())
