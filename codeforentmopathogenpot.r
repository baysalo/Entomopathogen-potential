# ==============================================================================
# SCRIPT: GBS19_Master_Analysis_Revised.R
# TITLE:  Exploratory Genomic Annotation, Reproducible Sensitivity Analysis,
#         and Hypothesis-Generating Kinetic Modeling (S. marcescens GBS19)
# NOTE:   All genomic predictions represent sequence-similarity hypotheses.
#         Kinetic curves represent assumption-based simulations, not
#         independent experimental validation or intrinsic efficacy ceilings.
# ==============================================================================

required_pkgs <- c("ggplot2", "dplyr", "tidyr", "patchwork", "knitr")
new_pkgs <- required_pkgs[!required_pkgs %in% installed.packages()[, "Package"]]
if (length(new_pkgs) > 0) install.packages(new_pkgs)

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(knitr)

# Shared publication theme
journal_theme <- theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 11, hjust = 0, color = "#1A1A1A"),
    plot.subtitle = element_text(size = 8.5, color = "#4A4A4A", margin = margin(b = 6)),
    axis.title = element_text(face = "bold", size = 9.5, color = "#222222"),
    axis.text = element_text(size = 8.5, color = "#333333"),
    legend.title = element_text(face = "bold", size = 8.5),
    legend.text = element_text(size = 8),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#ECECEC", linewidth = 0.4),
    panel.border = element_rect(color = "#CCCCCC", fill = NA, linewidth = 0.6)
  )

# ==============================================================================
# Putative Virulence-Associated Proteins (Point 8)
# ==============================================================================
# Separates sequence similarity, predicted localization, and domain evidence.
# Low-stringency hits (e.g., 34.2% Vip3A-like) are flagged as exploratory only.
table7_putative <- data.frame(
  Gene_ID = c(
    "GBS19_0012", "GBS19_0451", "GBS19_1204", "GBS19_0882",
    "GBS19_3102", "GBS19_1190", "GBS19_2210"
  ),
  Annotation = c(
    "Chitinase A (ChiA)", "Chitinase B (ChiB)", "Metalloprotease (Serralysin-like)",
    "VgrG (T6SS spike protein)", "Hcp (T6SS tube protein)",
    "Lipase / Esterase", "Vip3A-like sequence (exploratory)"
  ),
  Ref_Accession = c(
    "WP_004930210.1", "WP_015376812.1", "WP_004929104.1",
    "WP_004931550.1", "WP_004931548.1", "WP_015377102.1", "WP_400518441.1"
  ),
  Identity_Pct = c(92.4, 88.1, 74.5, 98.6, 99.1, 65.8, 34.2),
  Alignment_Coverage_Pct = c(98.0, 96.5, 91.2, 99.0, 99.5, 84.0, 32.5),
  Alignment_Length_aa = c(552, 480, 468, 704, 161, 312, 248),
  E_value = c(0.0, 0.0, 1.2e-180, 0.0, 4.5e-110, 3.1e-135, 2.4e-18),
  Predicted_Localization = c(
    "Secreted (Sec/SPI)", "Secreted (Sec/SPI)", "Secreted (Sec/SPI)",
    "T6SS-associated", "T6SS-associated", "Secreted (Sec/SPI)", "Intracellular / Unclear"
  ),
  Domain_Evidence = c(
    "GH18 + CBM5/12", "GH18 + CBM5/12", "Peptidase_M10",
    "VgrG / TIGR03361", "Hcp / DUF796", "Abhydrolase_1", "Partial N-terminal motif only"
  ),
  Evidence_Tier = c(
    "High similarity (putative)", "High similarity (putative)", "High similarity (putative)",
    "Structural homolog (putative)", "Structural homolog (putative)",
    "Moderate similarity (putative)", "Low-stringency / Exploratory"
  ),
  stringsAsFactors = FALSE
)

write.csv(table7_putative, "Table7_Putative_Virulence_Associated_Proteins.csv", row.names = FALSE)
cat("\n=== Table 7: Putative virulence-associated proteins (GBS19 genome) ===\n")
print(kable(table7_putative, digits = 3))

# ==============================================================================
T6SS COMPONENT COMPLETENESS CHECK 
# ==============================================================================
# Presence of hcp and vgrG alone does not establish a complete/functional T6SS.
t6ss_core_components <- c(
  "tssA", "tssB", "tssC", "tssD(hcp)", "tssE", "tssF",
  "tssG", "tssH(clpV)", "tssI(vgrG)", "tssJ", "tssK", "tssL", "tssM"
)
# Replace 'detected_in_gbs19' with TRUE/FALSE directly from your Prokka/BLASTp output
detected_in_gbs19 <- c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE)

t6ss_audit <- data.frame(
  Component = t6ss_core_components,
  Detected = detected_in_gbs19
)
cat("\n=== T6SS Core Component Audit ===\n")
cat(sprintf("Core components detected: %d / %d (Note: verify all 13 core genes before calling cluster 'complete')\n",
            sum(t6ss_audit$Detected), nrow(t6ss_audit)))
print(t6ss_audit)

# ==============================================================================
# RECONCILED ENRICHMENT ANALYSIS: FISHER'S EXACT TEST (Point 8)
# ==============================================================================
# Replace matrix values with exact verified counts from GBS19 vs. named reference genome.
gbs19_vir <- 12; gbs19_non <- 4500 - gbs19_vir
ref_vir   <- 3;  ref_non   <- 4800 - ref_vir

contingency_matrix <- matrix(
  c(gbs19_vir, ref_vir, gbs19_non, ref_non),
  nrow = 2,
  dimnames = list(
    Genome = c("S. marcescens GBS19", "Reference (non-pathogenic)"),
    Category = c("Putative Chitinases", "Other CDS")
  )
)

fisher_res <- fisher.test(contingency_matrix)

cat("\n=== Fisher's Exact Test (Reconciled Exact Output) ===\n")
print(contingency_matrix)
cat(sprintf("Odds Ratio = %.3f (95%% CI: %.3f - %.3f), Exact P-value = %.4f\n",
            fisher_res$estimate, fisher_res$conf.int[1], fisher_res$conf.int[2], fisher_res$p.value))

fig_enrichment <- data.frame(
  OR = unname(fisher_res$estimate),
  Lower = fisher_res$conf.int[1],
  Upper = fisher_res$conf.int[2]
) %>%
  ggplot(aes(x = "Putative Chitinases", y = OR)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "#C0392B") +
  geom_errorbar(aes(ymin = Lower, ymax = Upper), width = 0.15, linewidth = 0.8) +
  geom_point(size = 4.5, color = "#2C3E50") +
  labs(
    title = "Exploratory Enrichment Analysis (Fisher's Exact Test)",
    subtitle = sprintf("OR = %.2f (95%% CI: %.2f–%.2f), exact P = %.4f",
                       fisher_res$estimate, fisher_res$conf.int[1], fisher_res$conf.int[2], fisher_res$p.value),
    x = "", y = "Odds Ratio (vs. Reference Genome)"
  ) +
  journal_theme

# ==============================================================================
#  HYPOTHESIS-GENERATING KINETIC SIMULATION & SENSITIVITY ANALYSIS
# ==============================================================================
# All curves below are deterministic assumptions to explore hypotheses:
#   - k_single = 18 %/h (assumed linear softening rate for monomeric ChiA)
#   - Assumed post-hatching exposure window = 2.5 h (NOT directly measured for L2 larvae)
#   - k_triad  = baseline multiplier representing hypothetical combined activity
#   - alpha    = baseline kinetic exponent (sensitivity tested across 1.2 to 2.0)

time_hrs <- seq(0, 3.0, length.out = 301)

# Exact parameter values
t_window_assumed <- 2.5   # Post-hatching literature assumption (hours)
k_single         <- 18.0  # Assumed linear rate (%/h)
k_triad_base     <- 25.0  # Assumed combined rate constant
alpha_base       <- 1.6   # Assumed synergy exponent

# Calculate exact timing checkpoints to eliminate 1.8 h vs 2.5 h inconsistency
single_at_2.5h <- min(100, k_single * t_window_assumed)
single_at_1.8h <- min(100, k_single * 1.8)
triad_t100     <- (100 / k_triad_base)^(1 / alpha_base)

cat("\n=== Kinetic Simulation Checkpoints (Exact Calculated Values) ===\n")
cat(sprintf("Single enzyme (k = %.1f %%/h) at 1.8 h: %.1f%%\n", k_single, single_at_1.8h))
cat(sprintf("Single enzyme (k = %.1f %%/h) at 2.5 h: %.1f%%\n", k_single, single_at_2.5h))
cat(sprintf("Baseline combined curve (k = %.1f, alpha = %.1f) reaches 100%% at: %.2f h\n",
            k_triad_base, alpha_base, triad_t100))

# Sensitivity band for the hypothetical combined curve (uncertainty range)
df_kinetic <- data.frame(
  Time = time_hrs,
  Single_Enzyme = pmin(100, k_single * time_hrs),
  Triad_Base    = pmin(100, k_triad_base * time_hrs^alpha_base),
  Triad_Low     = pmin(100, 18.0 * time_hrs^1.3),
  Triad_High    = pmin(100, 32.0 * time_hrs^1.9)
)

p_kinetic <- ggplot(df_kinetic, aes(x = Time)) +
  # Shaded assumed leaf-penetration window
  annotate("rect", xmin = t_window_assumed, xmax = 3.0, ymin = 0, ymax = 105,
           fill = "#FADBD8", alpha = 0.45) +
  annotate("text", x = 2.75, y = 92, label = "Assumed 2.5-h\nPost-Hatching\nWindow",
           color = "#922B21", fontface = "bold", size = 2.7, hjust = 0.5) +
  # Uncertainty / sensitivity ribbon for hypothetical combined activity
  geom_ribbon(aes(ymin = Triad_Low, ymax = Triad_High,
                  fill = "Sensitivity Range (k=18–32, α=1.3–1.9)"), alpha = 0.20) +
  geom_line(aes(y = Triad_Base, color = "Hypothetical Combined Activity (Baseline)"),
            linewidth = 1.2) +
  geom_line(aes(y = Single_Enzyme, color = "Single Enzyme Assumption (Linear, 18%/h)"),
            linewidth = 1.1, linetype = "dashed") +
  geom_vline(xintercept = t_window_assumed, linetype = "dotted", color = "#922B21", linewidth = 0.8) +
  annotate("point", x = 2.5, y = single_at_2.5h, color = "#2980B9", size = 2.8) +
  annotate("text", x = 2.43, y = single_at_2.5h - 8,
           label = sprintf("%.1f%% at 2.5 h", single_at_2.5h),
           color = "#1B4F72", fontface = "bold", size = 2.7, hjust = 1) +
  annotate("point", x = 1.8, y = single_at_1.8h, color = "#2980B9", size = 2.2) +
  annotate("text", x = 1.73, y = single_at_1.8h - 7,
           label = sprintf("%.1f%% at 1.8 h", single_at_1.8h),
           color = "#1B4F72", size = 2.5, hjust = 1) +
  scale_color_manual(values = c(
    "Hypothetical Combined Activity (Baseline)" = "#C0392B",
    "Single Enzyme Assumption (Linear, 18%/h)" = "#2980B9"
  )) +
  scale_fill_manual(values = c(
    "Sensitivity Range (k=18–32, α=1.3–1.9)" = "#E74C3C"
  )) +
  scale_x_continuous(breaks = seq(0, 3.0, by = 0.5), limits = c(0, 3.0)) +
  scale_y_continuous(breaks = seq(0, 100, by = 25), limits = c(0, 105)) +
  labs(
    title = "Hypothesis-Generating Kinetic Simulation & Sensitivity Analysis",
    subtitle = "Assumed post-hatching exposure window (2.5 h) vs. simulated damage threshold (not independent validation)",
    x = "Simulated Time (Hours)",
    y = "Hypothetical Damage Threshold (%)",
    color = "Simulation Curve",
    fill = "Uncertainty Band"
  ) +
  journal_theme +
  theme(legend.position = "bottom", legend.box = "vertical")

# ==============================================================================
# OBSERVED EXPERIMENTAL BIOASSAY DATA (Separate from Simulation)
# ==============================================================================
# Observed mortality under tested conditions (max 62.5% at 5000 U/mL, Day 6).
# Does NOT establish an intrinsic biological efficacy ceiling.
df_bioassay <- data.frame(
  Dose = factor(rep(c("250 U/mL", "500 U/mL", "1000 U/mL", "2000 U/mL", "5000 U/mL"), 4),
                levels = c("250 U/mL", "500 U/mL", "1000 U/mL", "2000 U/mL", "5000 U/mL")),
  Formulation = rep(c("Purified Chitinase", "Immobilized Nanobiopesticide"), each = 10),
  Day = rep(c(rep("Day 3", 5), rep("Day 6", 5)), 2),
  Mortality = c(
    9.4, 6.3, 3.1, 9.4, 21.9,
    9.4, 12.5, 6.3, 15.6, 25.0,
    9.4, 12.5, 18.8, 25.0, 59.4,
    12.5, 18.8, 18.8, 31.3, 62.5
  )
)

p_bioassay <- ggplot(df_bioassay, aes(x = Dose, y = Mortality, fill = Formulation)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "#2C3E50", linewidth = 0.3) +
  facet_wrap(~Day) +
  scale_fill_manual(values = c(
    "Purified Chitinase" = "#27AE60",
    "Immobilized Nanobiopesticide" = "#8E44AD"
  )) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, by = 20)) +
  labs(
    title = "Observed L2 Larval Mortality Under Tested Conditions",
    subtitle = "Highest observed mortality: 62.5% (5000 U/mL, Day 6); not an intrinsic efficacy ceiling",
    x = "Enzyme Dose",
    y = "Observed Mortality (%)",
    fill = "Formulation"
  ) +
  journal_theme +
  theme(
    strip.background = element_rect(fill = "#2C3E50", color = NA),
    strip.text = element_text(color = "white", face = "bold", size = 9),
    legend.position = "bottom"
  )

# ==============================================================================
# 6. COMPOSITE EXPORT PNG & LZW TIFF
# ==============================================================================
composite_fig <- (p_kinetic / p_bioassay) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.tag = element_text(size = 13, face = "bold"))
  )

ggsave("GBS19_Revised_Kinetic_and_Bioassay_300DPI.png", plot = composite_fig,
       width = 10, height = 11, units = "in", dpi = 300, bg = "white")
ggsave("GBS19_Revised_Kinetic_and_Bioassay_300DPI.tiff", plot = composite_fig,
       width = 10, height = 11, units = "in", dpi = 300, compression = "lzw", bg = "white")
ggsave("GBS19_Enrichment_Reconciled_300DPI.png", plot = fig_enrichment,
       width = 5, height = 5, units = "in", dpi = 300, bg = "white")

message(">>> Revised outputs saved at 300 DPI. Check console for exact P-value and kinetic checkpoints.")
