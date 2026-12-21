# GBS19 vs. *Tuta absoluta*: Kinetic Modeling & Sensitivity Analysis

This repository contains the reproducible R pipeline (`GBS19_Sensitivity_and_KmVmax_Analysis.R`) supporting the manuscript on recombinant chitinase (**GBS19_ChiA**, 61.1 kDa) from *Serratia marcescens* GBS19 immobilized onto starch-coated silica nanoparticles against the tomato leafminer (*Tuta absoluta*).

## Overview & Key Clarifications

1. **Observed Bioassay Efficacy:**  
   Under the tested laboratory conditions (5000 U/mL, Day 6), the immobilized single-enzyme nanoformulation achieved a maximum observed larval mortality of **62.5%** (compared with **25.0%** for free purified chitinase), while retaining **85%** activity over 10 weeks of storage. This value reflects performance under the tested conditions rather than an intrinsic biological efficacy ceiling.

2. **Reconciled Baseline Equations (Hypothesis-Generating):**  
   The illustrative baseline model compares three dimensionless curves over time `t` (hours):
   * `larval_entry = min(100, (100 / 2.5) * t)` — assumed 2.5-h post-hatching leaf-penetration window
   * `static_enzyme = min(100, 18 * t)` — reaches **45.0%** at 2.5 h and **100%** at **5.56 h**
   * `gbs19_living = min(100, 15 * t^1.5)` — reaches **59.3%** at 2.5 h and **100%** at **3.54 h**  
   These parameters are heuristic, assumption-based inputs used to explore hypotheses—not empirically fitted cuticular-erosion rates or independent validation. Note that the **2.5-h** window is a literature-based post-hatching assumption rather than a directly measured surface exposure duration for second-instar (L2) larvae transferred onto treated leaf discs.

3. **Parametric Sensitivity Analysis (Section 2.9):**  
   The script systematically evaluates how the time to reach a hypothetical damage threshold (`D_thresh` = 60%, 80%, 100%) changes across:
   * Combined activity coefficient: `k_triad` ∈ {10, 15, 20, 25, 30}
   * Synergy exponent: `alpha` ∈ {1.2, 1.5, 1.8, 2.0}  
   Results are exported to `GBS19_Sensitivity_Analysis_Table.csv` and plotted as a heatmap highlighting parameter combinations that meet the ≤ 2.5-h threshold.

4. **Exploratory $K_m/V_{max}$ Conversion Bridge:**  
   In vitro Michaelis–Menten parameters measured on colloidal chitin (Table 3.4) are scaled into hypothetical cuticular-damage proxies using a dimensionless accessibility factor (`phi` ∈ {0.005, 0.01, 0.02}) at reference substrate concentration `[S] = 10.0 mg/mL`:
   * **Free ChiA:** $K_m = 3.12\text{ mg/mL}$, $V_{max} = 16.32\text{ mg/mL}\cdot\text{min}$
   * **Immobilized ChiA:** $K_m = 4.05\text{ mg/mL}$, $V_{max} = 15.71\text{ mg/mL}\cdot\text{min}$

## Repository Structure

```text
├── GBS19_Sensitivity_and_KmVmax_Analysis.R  # Baseline check, sensitivity grid, & Km/Vmax scaling
├── README.md                                # Repository documentation
├── GBS19_Sensitivity_Analysis_Table.csv     # Generated sensitivity matrix output
└── GBS19_Sensitivity_Analysis_300DPI.png    # Combined heatmap & Km/Vmax figure (300 DPI)

Requirements & Installation
Requires R (≥ 4.0.0) and the following CRAN packages (automatically installed if missing):
install.packages(c("ggplot2", "dplyr", "tidyr", "patchwork", "knitr"))
Usage
Clone the repository:

Run the script in RStudio or from the terminal:

Rscript GBS19_Sensitivity_and_KmVmax_Analysis.R

Check the console output for the exact baseline checkpoints (3.54 h for 15 * t^1.5 and 45.0% at 2.5 h for 18 * t) and the formatted sensitivity summary table.

Citation

İspirli, Y., Can, A., Keçeci, M., Şahin, S. S., Ayan, S. E., & Baysal, Ö. (2026). 
Nano-Immobilization of a Novel Serratia marcescens GBS19 Chitinase Against Tuta absoluta: E
valuating the Kinetic Limitations of Monomeric Formulations and the Requirement for Multi-Enzyme Synergy. 
(Corresponding author: Ö. Baysal, omurbaysal@mu.edu.tr; obaysal@worc.ac.uk)



















