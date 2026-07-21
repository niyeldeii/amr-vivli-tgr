# Treatment Gap Radar — Project Report

**Does global antimicrobial R&D go where resistance is actually getting worse? A reproducible framework that measures resistance need against R&D attention for every pathogen, and flags the gaps.**

| | |
|---|---|
| **Project** | Treatment Gap Radar |
| **Challenge** | Vivli AMR Surveillance Open Data Re-use Data Challenge |
| **AMR ID** | 00013367 |
| **Lead researcher** | Olakulehin Adebusuyi — Faculty of Pharmaceutical Sciences, University of Ibadan, Nigeria |
| **ORCID** | 0000-0001-9282-432X |
| **Purpose** | AMR trends over time · Inform antimicrobial stewardship |
| **Companion docs** | Academic paper: `MANUSCRIPT.md` · slides: `SLIDES.md` · schema notes: `PROFILING_NOTES.md` · dashboard: `app/dashboard.py` |

---

## Abstract

Antimicrobial resistance (AMR) advances fastest where the therapeutic pipeline is thinnest,
but that misalignment is rarely measured directly. The **Treatment Gap Radar** integrates
**13 antimicrobial-resistance surveillance datasets** from the Vivli AMR Register
(~1.09 million isolates analysed; ~17.9 million isolate–antibiotic results, 2004–2025) with the
**Global AMR R&D Hub** investment/pipeline register (19,023 projects, ~US $18.9 billion). For
every pathogen it computes two comparable 0–1 scores — a **Resistance Need Index (RNI)** from six
surveillance indicators, and an **R&D Attention Index (RAI)** from investment and pipeline activity
— and overlays them to locate **treatment gaps** (high need, low attention). The framework adds
statistical rigor (bootstrap CIs, logistic time-trends, PCA-justified weighting, sensitivity
analysis), a machine-learning **blind-spot model** that predicts resistance for unsurveilled
countries (R² = 0.74 on held-out countries), a **causal panel** testing whether R&D is reactive,
a **genomic** genotype–phenotype validation layer, and **breakpoint-sensitivity** checks. The
clearest treatment gaps are Gram-positive (*Enterococcus faecium* / VRE and *Staphylococcus
epidermidis*); broad-spectrum Gram-negative R&D already covers the Enterobacterales; and the
largest blind spot is geographic — Sub-Saharan Africa is barely surveilled yet shows very high
third-generation-cephalosporin resistance. The pipeline is fully reproducible, and the restricted
Vivli data never leaves the local machine (only aggregate results, n ≥ 30, are published).

**Keywords:** antimicrobial resistance; surveillance; R&D investment; composite index;
Gram-negative bacteria; stewardship; data harmonization; blind-spot prediction.

---

## 1. Problem and motivation

Resistance keeps rising; drug development is slow, expensive and finite, and funders concentrate on
a handful of "famous" pathogens. Nobody routinely checks, in a data-driven way, whether R&D money
flows to the bacteria whose resistance is genuinely escalating. Two independently uneven
distributions — **where resistance is emerging** and **where innovation is invested** — have never
been placed on a common, quantitative pathogen axis. Where they diverge (high resistance, low
investment), patients lose effective therapy. The Treatment Gap Radar makes that divergence
measurable by putting **two scores per pathogen on the same map**.

## 2. Objectives

1. Harmonize every eligible Vivli surveillance dataset into one analysable schema.
2. Quantify resistance pressure per pathogen from six indicators → a **Resistance Need Index**.
3. Quantify innovation attention per pathogen from the Global AMR R&D Hub → an **R&D Attention Index**.
4. Overlay the two to locate treatment gaps and flag low-surveillance blind spots.
5. Make the result **defensible** (statistical rigor, validation, sensitivity) and **reproducible**.

## 3. Novelty and contributions

1. **A computable "treatment gap."** Pooled multi-sponsor surveillance and R&D financing are placed
   on one comparable pathogen axis with an explicit gap metric and quadrant taxonomy — not a
   qualitative assertion.
2. **A reusable AMR harmonization layer** reconciling 13 incompatible schemas and two MIC encodings
   (textual comparators `<=`, `>`, unicode `≤`, and censored numerics) into one long table with
   canonical pathogen, antibiotic + drug class, and ISO-3 country.
3. **A class-aware R&D attribution** that credits broad-spectrum investment to the pathogens it
   actually treats (by Gram class) instead of only species that are explicitly named — correcting a
   naïve analysis that would falsely flag the Enterobacterales as neglected.
4. **Beyond a static index:** early-warning **forecasting**, a **blind-spot ML model** for
   unsurveilled geographies, a **causal** reactive-R&D test, a **genomic** mechanism-validation
   layer, and **breakpoint-sensitivity** analysis.
5. **Governance by construction:** an allowlist `.gitignore` guarantees restricted data is never
   published; only aggregates (n ≥ 30) leave the machine.

## 4. Data

### 4.1 Surveillance (resistance side) — 13 Vivli AMR Register datasets

~1.09 M isolates analysed; ~17.9 M isolate–antibiotic results, 2004–2025.

| Dataset | Contributor | Notes |
|---|---|---|
| ATLAS Antibiotics | Pfizer | Primary; 1,011,168 isolates, 83 countries, native S/I/R |
| GEARS | Venatorx | Gram-negative surveillance |
| SIDERO-WT | Shionogi | Cefiderocol-era Gram-negatives |
| KEYSTONE | Paratek | Omadacycline; Gram-positive heavy |
| SOAR ×3 (201818/201910/207965) | GSK | Respiratory (*S. pneumoniae*, *H. influenzae*) |
| *Acinetobacter* surveillance | Innoviva | *A. baumannii* focus |
| DREAM | Johnson & Johnson | MDR-tuberculosis (bedaquiline) |
| PLEA I/II, GASAR III | Venus Remedies | Polymyxin studies (India) |
| SPIDAAR RWE | Pfizer | Real-world cohort, Sub-Saharan Africa |

### 4.2 R&D (attention side) — Global AMR R&D Hub

19,023 projects, ~US $18.9 billion, with funder, amount, product pipeline, research area, and
infectious-agent tags. Records resolve mostly to **Gram class** and by **funder geography**.

## 5. Methodology

### 5.1 Harmonization
Each dataset differs in schema, drug naming, date format and header layout. `src/canon.py`,
`src/loaders.py` and `src/harmonize.py` normalize everything into one long table
(`isolate × antibiotic × susceptibility`) with canonical pathogen, antibiotic + drug class, and
ISO-3 country (fuzzy matching for stragglers). `src/mic.py` parses censored MICs (`<=`, `>`,
unicode `≤`/`≥`).

### 5.2 Susceptibility (S/I/R)
ATLAS ships native interpretations. For the 12 MIC-only datasets, S/I/R is derived with a **curated
CLSI M100 breakpoint table** (8 organism groups) plus **tuberculosis critical concentrations**
(`src/breakpoints.py`), validated by cross-dataset agreement.

### 5.3 Resistance Need Index (RNI)
Per pathogen, the mean of six min–max-normalized (0–1) indicators (`src/indicators.py`, `src/rni.py`):

| Indicator | Meaning |
|---|---|
| Resistance prevalence | overall %R |
| MIC drift | worsening trend of %R over time |
| MDR frequency | % isolates resistant to ≥ 3 classes (standardized ≥ 5-class panel) |
| Geographic spread | share of countries with elevated resistance |
| Therapeutic scarcity | share of drug classes compromised |
| Pediatric involvement | %R among pediatric isolates |

$$\mathrm{RNI}_p = \sum_{k} w_k\,\tilde{x}_{k,p}, \qquad \textstyle\sum_k w_k = 1$$

Default weights are **equal**, and this is *data-justified*: the first principal component of the
indicator matrix explains **≈ 67%** of variance with near-equal loadings, and RNI rankings are
stable across weighting schemes (Spearman 0.98–0.99).

### 5.4 R&D Attention Index (RAI)
Because Hub records resolve mostly to Gram class, each pathogen inherits its **Gram-class
broad-spectrum investment pool** (Gram-negative ≈ $4.9 B · Gram-positive ≈ $3.0 B · TB ≈ $4.6 B)
**plus a bonus for work naming the species** (`src/rai.py`). This is the defensible attribution: a
broad-spectrum Gram-negative antibiotic genuinely treats *Providencia* even when that genus is never
named.

### 5.5 Gap and quadrants
$$\mathrm{Gap}_p = \mathrm{RNI}_p - \mathrm{RAI}_p$$

| Quadrant | Interpretation |
|---|---|
| 🔴 High need / low attention | **Treatment gaps** (priority) |
| 🟢 High need / high attention | Well-served |
| 🔵 Low need / high attention | Possible over-investment |
| ⚪ Low need / low attention | Lower priority |

### 5.6 Statistical rigor (`src/models.py`)
- **Bootstrap 95% CIs** for resistance prevalence.
- **Logistic time-trend models** — odds ratio of resistance per year + 95% CI + p-value
  (e.g. *A. baumannii* meropenem OR ≈ 1.07/yr, p < 0.001 → rising).
- **PCA-justified weighting** — PC1 ≈ 67% of variance, near-equal loadings.
- **Weight-sensitivity** — rankings stable (Spearman 0.98–0.99).

### 5.7 Forecasting (`src/forecast.py`)
Projects resistance trajectories to the 50% threshold as an early-warning signal
(e.g. *K. pneumoniae* carbapenem resistance projected to cross 50% by ≈ 2036, 95% CI 2035–2038).

### 5.8 Blind-spot prediction (`src/predict.py`, `src/geo.py`)
A gradient-boosted model predicts resistance from **generalizable** features (pathogen, drug, drug
class, Gram, continent, income tier, year) and **never country identity**, so it can estimate
resistance for countries with no surveillance. Validated by holding out **entire countries**
(GroupKFold): **R² = 0.74** on unseen countries, weighted MAE **8.1%** vs **18.4%** for a
global-mean baseline. LMIC error (MAE 0.16) is ~2× the high-income error (0.07) — disclosed, not
hidden.

### 5.9 Causal layer (`src/causal.py`)
A pathogen × year resistance panel with a year × R&D-attention interaction and **pathogen fixed
effects** tests whether R&D relates to the *rate* of resistance growth. The highest-R&D pathogens
are those still rising (+0.18 %R/yr, p < 0.001) while lower-attention pathogens are stable/declining
→ R&D **chases** resistance rather than pre-empting it (observational, cluster-robust SEs).

### 5.10 Genomic and breakpoint validation (`src/genomics.py`, `src/ecoff.py`, `src/validate.py`)
- **Genotype–phenotype:** carbapenemase-gene-positive *K. pneumoniae* are 88.9% meropenem-resistant
  vs 3.1% gene-negative — phenotype validated; Africa/Asia NDM, Europe KPC.
- **Breakpoint sensitivity:** CLSI vs EUCAST ECOFF leaves rankings stable (Spearman 0.73);
  fluoroquinolone/oxacillin prevalence is breakpoint-sensitive (quantified).
- **External validity:** RNI vs WHO GLASS 2022 (ρ ≈ 0.49); leave-one-out cohort stability ρ ≈ 0.999.

## 6. System architecture

```
raw data ─▶ harmonize ─▶ isolates_long (17.9M rows) ─▶ indicators ─▶ RNI ─┐
Projects.xlsx ─▶ R&D Attention Index (RAI) ───────────────────────────────┼─▶ GAP ─▶ deliverables
                                                                          │
              rigor (CIs, trends, PCA, sensitivity) + ML (blind-spot) + causal┘
```

| Module | Responsibility |
|---|---|
| `paths.py` | data locations |
| `canon.py` | pathogen/drug/country normalization (+ fuzzy match) |
| `mic.py` | censored-MIC parsing |
| `breakpoints.py` | curated CLSI M100 + TB critical concentrations |
| `ecoff.py` | EUCAST ECOFF breakpoint-sensitivity |
| `genomics.py` | ATLAS resistance-gene genotype–phenotype layer |
| `loaders.py` / `harmonize.py` | per-dataset loaders → `isolates_long.parquet` |
| `indicators.py` / `rni.py` / `rai.py` / `gap.py` | the six indicators, two indices, and gap |
| `models.py` | trends, PCA weights, sensitivity, bootstrap CIs |
| `forecast.py` | trajectory projection to 50% threshold |
| `geo.py` / `predict.py` | blind-spot prediction model |
| `causal.py` | reactive-R&D panel model + counterfactual |
| `validate.py` | external validation vs WHO GLASS |
| `viz.py` | shared Plotly figures |
| `pipeline.py` | single end-to-end build |
| `app/dashboard.py` | 9-tab Streamlit dashboard |

## 7. Results and findings

### 7.1 Gap quadrants (23 pathogens scored)
| Quadrant | Count | Examples |
|---|---:|---|
| 🔴 Priority gap | 3 | *E. faecium*, *S. epidermidis*, (TB — borderline) |
| 🟢 Well-served | 9 | *A. baumannii*, *K. pneumoniae*, *Providencia stuartii* |
| 🔵 Possible over-investment | 4 | — |
| ⚪ Lower priority | 7 | — |

### 7.2 Priority gaps (need ≫ attention)
| Pathogen | RNI | RAI | Gap score |
|---|---:|---:|---:|
| *Enterococcus faecium* (VRE) | 0.84 | 0.14 | 0.70 |
| *Staphylococcus epidermidis* | 0.52 | 0.00 | 0.52 |
| *Mycobacterium tuberculosis* (borderline) | 0.66 | 0.62 | 0.04 |

### 7.3 Well-served (high need, high attention)
*A. baumannii* (RNI 0.81 / RAI 0.75), *Providencia stuartii* (0.75 / 0.62), *K. pneumoniae*
(0.66 / 0.77), *Enterobacter cloacae* (0.64 / 0.64) — broad-spectrum Gram-negative R&D already
reaches the Enterobacterales.

### 7.4 Key findings
- **The clearest treatment gaps are Gram-positive** — *E. faecium* (VRE) and *S. epidermidis*.
- **Broad-spectrum Gram-negative R&D already covers the Enterobacterales** (*Providencia*, *Proteus*,
  *Serratia*, *Citrobacter*); attributing R&D only to *named* species would falsely flag these.
- **WHO-critical *A. baumannii* / *K. pneumoniae* are well-served; TB sits on the boundary.**
- **Resistance is actively worsening** for critical Gram-negatives (significant positive trends).
- **The biggest blind spot is geographic** — Sub-Saharan Africa is barely surveilled, yet SPIDAAR
  shows **82% (*E. coli*) and 90% (*K. pneumoniae*) ceftriaxone resistance**: high burden, low
  visibility — a double failure of surveillance *and* R&D reach.
- **R&D is reactive, not pre-emptive** — the highest-R&D pathogens are those still rising
  (+0.18 %R/yr, p < 0.001); investment chases resistance instead of getting ahead of it.

### 7.5 Stewardship implications
1. Targeted R&D for the Gram-positive gaps (VRE).
2. Sustained investment in the well-served critical Gram-negatives, where resistance is still climbing.
3. **Expand LMIC surveillance**, where the blind-spot model flags the highest unmeasured resistance.

## 8. Robustness and validity

| Check | Result |
|---|---|
| Gram-class-resolution (primary) | R&D ≈ proportionate to burden at the level the data supports; species "gaps" treated as exploratory |
| Genotype–phenotype (ATLAS genes) | carbapenemase-gene+ *K. pneumoniae* 88.9% vs 3.1% meropenem-R → validated |
| Breakpoint sensitivity (CLSI vs EUCAST ECOFF) | ranking stable (Spearman 0.73); FQ/oxacillin breakpoint-sensitive (quantified) |
| Index validity | RNI cohort-stable (leave-one-out Spearman 0.999); external validity vs WHO list ρ 0.49 |
| MDR de-confounding | computed only on a standardized ≥ 5-class panel |
| Causal de-biasing | pathogen FE, cluster-robust SEs → reactive-R&D signal holds |
| Blind-spot honesty | LMIC error (0.16) ~2× high-income (0.07) — disclosed |

> **Honest headline:** at the resolution the R&D data supports (Gram class), investment broadly
> tracks resistance burden. The robust contributions are the validated harmonization, resistance
> trends/forecasting, the genomic mechanism layer, the geographic blind spots, and the reactive-R&D
> finding — not a strong species-level "treatment void" claim.

## 9. Limitations

- Only ATLAS provides native S/I/R; other datasets use a curated, simplified CLSI/TB breakpoint table
  (documented; not for clinical use).
- R&D Hub records are tagged mostly at Gram-class level and by funder geography; attention is
  attributed at Gram-class level (plus a species bonus) — no species-level over-claim.
- Continents / income tiers in the prediction model are coarse, documented approximations.
- Surveillance over-represents high-income hospital settings, biasing global estimates.

## 10. Reproducibility

```bash
conda create -n tgr python=3.12 -y && conda activate tgr
pip install numpy "pandas==2.2.2" openpyxl xlrd matplotlib seaborn plotly streamlit \
            pycountry rapidfuzz jupyter pyarrow pyyaml scikit-learn statsmodels
# Place raw Vivli datasets in the parent challenge folder (see src/paths.py) — NOT in this repo.
python -m src.pipeline          # harmonize → indicators → RNI/RAI/gap → rigor + ML + causal
streamlit run app/dashboard.py  # 9-tab interactive dashboard
```
`python -m src.pipeline --no-harmonize` reuses `isolates_long.parquet`; `--fast` skips the
blind-spot model.

## 11. Deliverables

| Deliverable | Path |
|---|---|
| This report | `treatment_gap_radar/REPORT.md` |
| Academic manuscript (Wellcome format) | `treatment_gap_radar/MANUSCRIPT.md` |
| Slide deck (Marp) | `treatment_gap_radar/SLIDES.md` |
| Reproducible notebook (+ HTML) | `treatment_gap_radar/notebooks/Treatment_Gap_Radar.ipynb` / `.html` |
| Interactive dashboard (9 tabs) | `treatment_gap_radar/app/dashboard.py` |
| Schema findings | `treatment_gap_radar/PROFILING_NOTES.md` |

## 12. Data governance

The raw Vivli surveillance data is **restricted under the Vivli Data Use Agreement** and is **not**
in this repository — an allowlist `.gitignore` and pre-commit guards ensure it is never committed.
Only **aggregate results** (minimum cell count **n ≥ 30**) are published. The ~135 MB isolate-level
`isolates_long.parquet` stays local.

## 13. Conclusion

The Treatment Gap Radar turns a qualitative concern — that antimicrobial R&D may not track resistance
need — into a measured, auditable quantity on a common pathogen axis, and extends it with
forecasting, blind-spot prediction, causal analysis, and genomic validation. At the resolution the
R&D data supports, investment broadly tracks burden; the actionable signals are the Gram-positive
gaps (VRE), the geographic blind spots in LMIC settings, and the reactive nature of R&D. Because
every step is transparent and reproducible, the framework can be re-run as surveillance and funding
evolve — a living instrument for aligning innovation with need.

## Acknowledgement

> This publication or presentation is based on research using data from GSK, Innoviva Specialty
> Therapeutics, Johnson & Johnson, Paratek, Pfizer, Shionogi, Venatorx, Venus Remedies Limited,
> obtained through https://amr.vivli.org
