# 🛰️ Treatment Gap Radar

**Does global antimicrobial R&D go where resistance is actually getting worse?**

A reproducible framework for the **Vivli AMR Surveillance Open Data Re-use Data Challenge**
(AMR ID 00013367) that integrates **13 AMR surveillance datasets** with **Global AMR R&D Hub** 
investment/pipeline data to score, for every pathogen, whether R&D attention matches resistance
need — and to flag the gaps.

> 📄 **Full report:** [`treatment_gap_radar/REPORT.md`](treatment_gap_radar/REPORT.md) ·
> 📝 Manuscript: [`treatment_gap_radar/MANUSCRIPT.md`](treatment_gap_radar/MANUSCRIPT.md) ·
> 🖥️ Slides: [`treatment_gap_radar/SLIDES.md`](treatment_gap_radar/SLIDES.md) ·
> 📓 Notebook: [`treatment_gap_radar/notebooks/Treatment_Gap_Radar.ipynb`](treatment_gap_radar/notebooks/Treatment_Gap_Radar.ipynb)

---

## What it does (one paragraph)

Harmonizes ~1.09 M isolates / ~17.9 M susceptibility results into one schema, builds a **Resistance
Need Index** (six indicators) and an **R&D Attention Index** (Global AMR R&D Hub), overlays them into
a **treatment-gap** map, and hardens the result with bootstrap CIs, logistic time-trends,
PCA-justified weighting, a blind-spot ML model (R² = 0.74 on unseen countries), a causal
reactive-R&D test, genomic validation, and breakpoint-sensitivity checks. See the
[**report**](treatment_gap_radar/REPORT.md) for methods, results, and findings.

## Quick start

```bash
# 1. Environment
conda create -n tgr python=3.12 -y && conda activate tgr
pip install numpy "pandas==2.2.2" openpyxl xlrd matplotlib seaborn plotly streamlit \
            pycountry rapidfuzz jupyter pyarrow pyyaml scikit-learn statsmodels

# 2. Place the raw Vivli datasets in the parent challenge folder (see treatment_gap_radar/src/paths.py).
#    They are NOT in this repo (Vivli Data Use Agreement).

# 3. Build everything (from the treatment_gap_radar/ folder)
cd treatment_gap_radar
python -m src.pipeline            # harmonize → indicators → RNI/RAI/gap → rigor + ML + causal
#   python -m src.pipeline --no-harmonize   # reuse existing isolates_long.parquet
#   python -m src.pipeline --fast           # skip the slower blind-spot model

# 4. Explore
streamlit run app/dashboard.py    # 9-tab interactive dashboard (reads precomputed parquets)
jupyter notebook notebooks/Treatment_Gap_Radar.ipynb
```

> **Just want the dashboard?** It reads the precomputed aggregate parquets in
> `treatment_gap_radar/data_processed/`, so `pip install -r requirements.txt` (streamlit, plotly,
> pandas, numpy, pyarrow) + `streamlit run treatment_gap_radar/app/dashboard.py` is enough — no
> pipeline run or raw data needed.

## Repository layout

```
.
├── README.md              ← this file (code / quick start)
├── requirements.txt       minimal deploy deps for the dashboard
└── treatment_gap_radar/
    ├── REPORT.md          full project report  ·  MANUSCRIPT.md  ·  SLIDES.md  ·  PROFILING_NOTES.md
    ├── config/            canonical antibiotics, pathogens, indicator weights (YAML)
    ├── src/               pipeline: canon · mic · breakpoints · ecoff · genomics · loaders ·
    │                      harmonize · indicators · rni · rai · gap · models · forecast ·
    │                      geo · predict · causal · validate · viz · pipeline
    ├── app/dashboard.py   Streamlit app (9 tabs)
    ├── notebooks/         analysis notebook + builder
    └── data_processed/    aggregate results (parquet) — isolate-level data excluded
```

## Data governance

Raw Vivli surveillance data is **restricted under the Vivli Data Use Agreement** and is **not** in
this repository — an allowlist `.gitignore` ensures it is never committed. Only **aggregate results**
(minimum cell count **n ≥ 30**) are published; the ~135 MB isolate-level `isolates_long.parquet`
stays local.

## Acknowledgement

> This publication or presentation is based on research using data from GSK, Innoviva Specialty
> Therapeutics, Johnson & Johnson, Paratek, Pfizer, Shionogi, Venatorx, Venus Remedies Limited,
> obtained through https://amr.vivli.org

*Built with Claude Code.*
