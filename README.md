# GBS19 vs. *Tuta absoluta*: Genomic Annotation & Hypothesis-Generating Kinetic Modeling

This repository hosts the reproducible R analysis pipeline (`GBS19_Master_Analysis_Revised.R`) supporting our study on the recombinant 61.1 kDa chitinase (**GBS19_ChiA**) from *Serratia marcescens* GBS19, immobilized on starch-coated silica nanoparticles for evaluation against the tomato leafminer (*Tuta absoluta*).

## Overview & Key Scope

1. **Observed Bioassay Efficacy (Not an Intrinsic Ceiling):**  
   Under the tested laboratory conditions (5000 U/mL, Day 6), the starch-coated silica nanoparticle formulation achieved a maximum observed larval mortality of **62.5%** (compared with **25.0%** for free purified chitinase), while preserving 85% activity over 10 weeks of storage. This maximum observed value reflects performance under the tested conditions rather than an intrinsic biological efficacy ceiling.

2. **Hypothesis-Generating Kinetic Simulation:**  
   The R-based kinetic model compares a linear single-enzyme softening assumption (`k = 18.0%/h`) against a hypothetical combined-activity curve (`k = 25.0`, `α = 1.6`, with a sensitivity ribbon spanning `k = 18–32` and `α = 1.3–1.9`).  
   * At **1.8 h**, the assumed single-enzyme curve reaches **32.4%**.  
   * At **2.5 h**, the assumed single-enzyme curve reaches **45.0%**.  
   Under the simulation assumptions, greater combined chitinolytic activity reduces the modeled time required to reach a hypothetical damage threshold. These curves represent **a testable hypothesis**, not experimental evidence of synergy or independent predictive validation.

3. **Modeled Exposure Window vs. Experimental Life Stage:**  
   The **2.5-h** leaf-penetration mark is a literature-based **post-hatching model assumption** and was not directly measured as the surface exposure duration for the second-instar (L2) larvae transferred onto treated leaf discs in the bioassays.

4. **Sequence-Based Genomic Annotations (Exploratory):**  
   * **Table 7 (`Table7_Putative_Virulence_Associated_Proteins.csv`)** distinguishes sequence similarity, predicted localization, domain evidence, and evidence tier (including reference accessions, alignment coverage/length, and E-values). Low-stringency hits such as the 34.2%-identity Vip3A-like sequence are flagged strictly as **exploratory**.
   * **T6SS Component Audit:** Lists core structural genes (`tssA`–`tssM`, `clpV`) detected in the assembly; presence of `hcp` and `vgrG` alone is not used to claim a complete or insect-active secretion system.
   * **Enrichment Analysis:** Runs `fisher.test()` directly on the verified contingency matrix and prints the exact odds ratio, 95% confidence interval, and exact *P*-value to ensure full numerical consistency.

## Repository Structure

```text
├── GBS19_Master_Analysis_Revised.R                # Main analysis & plotting script
├── README.md                                      # Repository documentation
├── Table7_Putative_Virulence_Associated_Proteins.csv  # Generated putative annotation table
├── GBS19_Revised_Kinetic_and_Bioassay_300DPI.png  # Composite simulation & bioassay figure (300 DPI)
├── GBS19_Revised_Kinetic_and_Bioassay_300DPI.tiff # LZW-compressed journal-ready TIFF (300 DPI)
└── GBS19_Enrichment_Reconciled_300DPI.png         # Reconciled Fisher's exact test plot (300 DPI)

Requirements & Installation
The script requires R (≥ 4.0.0) and the following CRAN packages (auto-installed if missing):

R
install.packages(c("ggplot2", "dplyr", "tidyr", "patchwork", "knitr"))
Usage
Clone this repository:

Bash
git clone [https://github.com/yourusername/GBS19-Tuta-Kinetics.git](https://github.com/yourusername/GBS19-Tuta-Kinetics.git)
cd GBS19-Tuta-Kinetics
Open GBS19_Master_Analysis_Revised.R in RStudio (or run from terminal):

Bash
Rscript GBS19_Master_Analysis_Revised.R
Inspect the console output for:

Formatted Table 7 (Putative virulence-associated proteins)

T6SS Core Component Audit summary (detected / 13)

Exact Fisher's Exact Test contingency table, odds ratio, 95% CI, and P-value

Exact kinetic checkpoints at 1.8 h and 2.5 h

All figures are exported at 300 DPI with white backgrounds and LZW-compressed TIFF support.

Citation
İspirli, Y., Can, A., Keçeci, M., Şahin, S. S., Ayan, S. E., & Baysal, Ö. (2026). Nano-Immobilization of a Novel Serratia marcescens GBS19 Chitinase Against Tuta absoluta: Evaluating the Kinetic Limitations of Monomeric Formulations and the Requirement for Multi-Enzyme Synergy. (Corresponding author: Ö. Baysal, omurbaysal@mu.edu.tr).
