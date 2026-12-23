# Genomic and Kinetic Modeling of Nanoparticle-Mediated Delivery of GBS19 Chitinase Against *Tuta absoluta*

This repository contains the consolidated, reproducible R analysis pipeline (`GBS19_Master_Revised_Pipeline.R`) supporting the manuscript on recombinant chitinase (**GBS19_ChiA**, 61.1 kDa) immobilized onto starch-coated silica nanoparticles against the tomato leafminer (*Tuta absoluta*).

> **Important Scope Notice:**  
> All kinetic simulations in this repository are **deterministic, hypothesis-generating models** rather than experimental validation or proof of an intrinsic biological efficacy ceiling. No whole-cell insect infection, septicemia, or melanization assays were conducted as part of the computational genomic workflow; all genomic functional annotations represent sequence-similarity predictions.

---

## Key Methodological & Reproducibility Updates

### 1. Observed Bioassay Efficacy (Not an Intrinsic Ceiling)
Under the tested laboratory conditions (**5000 U/mL, Day 6**), the starch-coated silica nanoparticle formulation achieved a maximum observed second-instar (L2) larval mortality of **62.5%** (compared with **25.0%** for free purified chitinase), while preserving **85%** relative activity over 10 weeks of storage. This value reflects performance under the tested conditions and does not establish an intrinsic efficacy ceiling.

### 2. Reconciled Baseline Kinetic Equations (Deterministic)
Because the model is completely deterministic (no stochastic sampling), no `set.seed()` call is used. The three baseline dimensionless curves over simulated time `t` (hours) are:
* `larval_entry  = min(100, (100 / 2.5) * t)` — conservative assumed **2.5-h** post-hatching leaf-penetration window
* `static_enzyme = min(100, 18 * t)` — reaches **45.0%** at 2.5 h and **100%** at **5.56 h**
* `gbs19_living  = min(100, 15 * t^1.5)` — reaches **59.3%** at 2.5 h and **100%** at **3.54 h**

> **Timing Reconciliation:** The baseline combined-activity equation (`15 * t^1.5`) reaches the normalized 100% hypothetical breach threshold at **3.54 h** (not 1.8 h).  
> **Exposure Window Note:** The 2.5-h mark is a conservative model assumption (longer than the 70-minute / 1.17-h reference duration reported for first-instar larvae in Cuthbertson et al., 2013) and was not directly measured as the surface exposure duration for the L2 larvae transferred onto treated leaf discs.

### 3. Expanded Parametric Sensitivity Analysis (Including Window Duration)
The script systematically tests how parameter assumptions affect whether a hypothetical damage threshold is reached within the exposure window:
* **Combined activity coefficient (`k_triad`):** `{10, 15, 20, 25, 30}`
* **Synergy exponent (`alpha`):** `{1.2, 1.5, 1.8, 2.0}`
* **Hypothetical damage threshold (`D_thresh`):** `{60%, 80%, 100%}`
* **Assumed exposure window (`window_h`):** `{1.0, 1.17, 1.5, 2.0, 2.5, 3.0}` hours

### 4. Separate Exploratory $K_m / V_{max}$ Scaling Bridge (SI Analysis)
The baseline heuristic curves (`18 * t` and `15 * t^1.5`) are **not** derived directly from *in vitro* Michaelis–Menten constants. As a separate exploratory Supplementary Information analysis, experimental parameters measured on colloidal chitin (Table 5) are converted from **`µg/mL·min`** to `mg/mL·min` (`/ 1000`) and scaled at `[S] = 10.0 mg/mL` using hypothetical dimensionless accessibility factors (`phi` ∈ `{0.005, 0.01, 0.02}`):
* **Free ChiA:** $K_m = 3.12\text{ mg/mL}$, $V_{max} = 16.32\text{ µg/mL}\cdot\text{min}$ (`0.01632 mg/mL·min`)
* **Immobilized ChiA:** $K_m = 4.05\text{ mg/mL}$, $V_{max} = 15.71\text{ µg/mL}\cdot\text{min}$ (`0.01571 mg/mL·min`)

### 5. Genomic Annotation Tables (Exploratory)
* **Table S5 (`Table_S5_Complete_Alignment_Stats.csv`):** Putative virulence-associated proteins (including `GBS19_ChiC`, the corrected **27.5%** identity for the exploratory `WP_400518441.1` Vip3A-like hit, and all low-stringency hits). Rows marked `VERIFY_FROM_BLASTP` should be verified against raw Prokka/BLASTp output files before final submission.
* **Table S6 (Fisher’s Exact Test):** Prints the contingency matrix, odds ratio, 95% confidence interval, and exact *P*-value directly from `fisher.test()`.
* **Table S7 (`Table_S7_T6SS_Component_Audit.csv`):** Audits all 13 core T6SS structural components (`tssA`–`tssM`, `clpV`).

---

## Repository Structure

```text
├── GBS19_Master_Revised_Pipeline.R            # Consolidated analysis, tables & 300 DPI plotting script
├── README.md                                  # Repository documentation
├── Table_S5_Complete_Alignment_Stats.csv      # Generated Table S5 (verify placeholder cells)
├── Table_S7_T6SS_Component_Audit.csv          # Generated T6SS core component audit table
├── GBS19_Sensitivity_With_Window_Table.csv    # Full parametric sensitivity grid (incl. window_h)
├── Figure12_ACS_300DPI.png                    # ACS-compliant Figure 12 (Panels a–d, 300 DPI)
├── Figure12_ACS_300DPI.tiff                   # LZW-compressed journal-ready TIFF (300 DPI)
├── Figure_Bioassay_Observed_300DPI.png        # Observed L2 larval mortality plot (300 DPI)
├── GBS19_SI_Sensitivity_and_KmVmax_300DPI.png # Combined window heatmap & Km/Vmax scaling (300 DPI)
└── GBS19_Enrichment_Reconciled_300DPI.png     # Reconciled Fisher's exact test plot (300 DPI)

Citation

İspirli, Y., Can, A., Keçeci, M., Şahin, S. S., Ayan, S. E., & Baysal, Ö. (2026). 
Nano-Immobilization of a Novel Serratia marcescens GBS19 Chitinase Against Tuta absoluta: E
valuating the Kinetic Limitations of Monomeric Formulations and the Requirement for Multi-Enzyme Synergy. 
(Corresponding author: Ö. Baysal, omurbaysal@mu.edu.tr; obaysal@worc.ac.uk)



















