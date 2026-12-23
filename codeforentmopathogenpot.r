# ==============================================================================
# SCRIPT: Entomopathogenpotential.R

required_pkgs <- c("ggplot2", "dplyr", "tidyr", "patchwork", "knitr")
new_pkgs <- required_pkgs[!required_pkgs %in% installed.packages()[, "Package"]]
if (length(new_pkgs) > 0) install.packages(new_pkgs)

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(knitr)

# ------------------------------------------------------------------------------
# 1. TABLE S5: Putative Virulence-Associated Proteins (Stringent + Exploratory)
# NOTE: Replace placeholder accessions/E-values below with exact rows from your
#       raw BLASTp output table before final SI submission.
# ------------------------------------------------------------------------------
tableS5_putative <- data.frame(
  Gene_ID = c(
    "GBS19_0012", "GBS19_0451", "GBS19_0452", "GBS19_1204",
    "GBS19_0882", "GBS19_3102", "GBS19_1190",
    "WP_400518441.1_hit", "WP_254904463.1_hit", "WP_342882927.1_hit",
    "MCF1608424.1", "MCF1609701.1", "MCF1612716.1", "MCF1611740.1",
    "MCF1609929.1", "MCF1612932.1", "MCF1612810.1", "MCF1610094.1",
    "MCF1610030.1", "MCF1613224.1", "MCF1612661.1", "MCF1613395.1",
    "MCF1611771.1", "MCF1611353.1", "MCF1612359.1", "MCF1610844.1"
  ),
  Annotation = c(
    "Chitinase A (ChiA)", "Chitinase B (ChiB)", "Chitinase C (ChiC)", "Metalloprotease (Serralysin-like)",
    "VgrG (T6SS spike protein)", "Hcp (T6SS tube protein)", "Lipase / Esterase",
    "Vip3A-like (exploratory)", "Vip3A-like (exploratory)", "Vip3A-like (exploratory)",
    "Lipase-like (distant)", "Lipase-like (distant)", "Chitinase-like (distant)", "Lipase-like (distant)",
    "Lipase-like (distant)", "Chitinase-like (distant)", "Chitinase-like (distant)", "Protease-like (distant)",
    "Chitinase-like (distant)", "Chitinase-like (distant)", "Chitinase-like (distant)", "Protease-like (distant)",
    "Chitinase-like (distant)", "Protease-like (distant)", "Protease-like (distant)", "Lipase-like (distant)"
  ),
  Ref_Accession = c(
    "WP_004930210.1", "WP_015376812.1", "VERIFY_FROM_BLASTP", "WP_004929104.1",
    "WP_004931550.1", "WP_004931548.1", "WP_015377102.1",
    "WP_400518441.1", "WP_254904463.1", "WP_342882927.1",
    rep("VERIFY_FROM_BLASTP", 16)
  ),
  Identity_Pct = c(
    92.4, 88.1, NA, 74.5, 98.6, 99.1, 65.8,
    27.5, 24.0, 22.8,
    41.2, 38.7, 38.5, 38.3, 38.1, 36.5, 34.6, 31.5,
    30.9, 30.0, 24.4, 24.1, 23.3, 23.1, 23.0, 22.7
  ),
  Bit_Score = c(
    1120, 945, NA, 612, 430, 310, 290,
    rep(NA, 19)
  ),
  Domain_Evidence = c(
    "GH18 + CBM5/12", "GH18 + CBM5/12", "GH18 (Catalytic only)", "Peptidase_M10",
    "VgrG / TIGR03361", "Hcp / DUF796", "Abhydrolase_1",
    "Partial motif (low-stringency)", "Partial motif (low-stringency)", "Partial motif (low-stringency)",
    rep("Exploratory / Verify domain", 16)
  ),
  Evidence_Tier = c(
    rep("Stringent", 7),
    rep("Low-stringency / Exploratory", 19)
  ),
  stringsAsFactors = FALSE
)

write.csv(tableS5_putative, "Table_S5_Complete_Alignment_Stats.csv", row.names = FALSE)
cat("\n=== Table S5 Exported (verify 'VERIFY_FROM_BLASTP' / NA cells with raw BLASTp output) ===\n")
print(kable(tableS5_putative, digits = 2))

# ------------------------------------------------------------------------------
# 2. T6SS COMPONENT COMPLETENESS CHECK (Fixed '#' comment syntax)
# ------------------------------------------------------------------------------
t6ss_core_components <- c(
  "tssA", "tssB", "tssC", "tssD(hcp)", "tssE", "tssF",
  "tssG", "tssH(clpV)", "tssI(vgrG)", "tssJ", "tssK", "tssL", "tssM"
)
detected_in_gbs19 <- c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE)
t6ss_audit <- data.frame(Component = t6ss_core_components, Detected = detected_in_gbs19)
cat(sprintf("\n=== T6SS Core Component Audit: %d / %d detected ===\n", sum(t6ss_audit$Detected), nrow(t6ss_audit)))
print(t6ss_audit)

# ------------------------------------------------------------------------------
# 3. ACS-COMPLIANT FIGURE 12 (Panels a-d: Kinetic Model Only, NO internal titles)
# ------------------------------------------------------------------------------
acs_theme <- theme_minimal(base_size = 10) +
  theme(
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    axis.title = element_text(face = "bold", size = 9),
    axis.text = element_text(size = 8),
    legend.title = element_blank(),
    legend.text = element_text(size = 7.5),
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "#CCCCCC", fill = NA, linewidth = 0.5)
  )

t_seq <- seq(0, 5, length.out = 251)

# Panel a (former 12C): Matched to repository 0-5 h, 0-100% range
df_12a <- rbind(
  data.frame(Time = t_seq, Progress = pmin(100, 18 * t_seq), Curve = "Single enzyme (18 * t)"),
  data.frame(Time = t_seq, Progress = pmin(100, 15 * t_seq^1.5), Curve = "Combined activity (15 * t^1.5)")
)
p12a <- ggplot(df_12a, aes(x = Time, y = Progress, color = Curve)) +
  geom_line(linewidth = 1.1) +
  scale_color_manual(values = c("Single enzyme (18 * t)" = "#7F8C8D", "Combined activity (15 * t^1.5)" = "#C0392B")) +
  scale_x_continuous(breaks = 0:5, limits = c(0, 5)) +
  scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 105)) +
  labs(x = "Simulated time (h)", y = "Modeled softening (%)") +
  acs_theme

# Panel b (former 12D): Hypothetical desiccation decay assumption
d_seq <- seq(0, 100, length.out = 200)
p12b <- ggplot(data.frame(D = d_seq, S = 100 * exp(-0.05 * d_seq)), aes(x = D, y = S)) +
  geom_area(fill = "#EDBB99", alpha = 0.45) +
  geom_line(color = "#D35400", linewidth = 1.1) +
  scale_x_continuous(breaks = seq(0, 100, 25)) +
  scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 105)) +
  labs(x = "Modeled chitin thinning (%)", y = "Hypothetical survival (%)") +
  acs_theme

# Panel c (former 12E): Relabeled strictly as simulated progression (no septicemia claim)
df_12c <- data.frame(
  Hours = c(0, 6, 12, 18, 24, 30, 36, 42, 48, 54, 60, 66, 72),
  Cuticular_Erosion = c(0, 5, 15, 30, 50, 75, 90, 95, 100, 100, 100, 100, 100),
  Internal_Damage   = c(0, 0, 5, 10, 20, 45, 70, 90, 100, 100, 100, 100, 100)
) %>%
  pivot_longer(cols = c("Cuticular_Erosion", "Internal_Damage"), names_to = "Trait", values_to = "Intensity")

p12c <- ggplot(df_12c, aes(x = Hours, y = Intensity, color = Trait)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 1.8) +
  scale_color_manual(
    values = c("Cuticular_Erosion" = "#E67E22", "Internal_Damage" = "#2C3E50"),
    labels = c("Cuticular_Erosion" = "Simulated cuticular erosion", "Internal_Damage" = "Hypothetical internal damage")
  ) +
  scale_x_continuous(breaks = seq(0, 72, 24)) +
  scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 105)) +
  labs(x = "Simulated time (h)", y = "Simulated symptom intensity (%)") +
  acs_theme

# Panel d (former 12F): Corrected Race against the Mine (reaches 100% at 3.54 h, NOT 1.8 h)
df_12d <- rbind(
  data.frame(Time = t_seq, Progress = pmin(100, (100 / 2.5) * t_seq), Curve = "Assumed mining (2.5 h)"),
  data.frame(Time = t_seq, Progress = pmin(100, 18 * t_seq), Curve = "Single enzyme (45.0% at 2.5 h)"),
  data.frame(Time = t_seq, Progress = pmin(100, 15 * t_seq^1.5), Curve = "Combined activity (59.3% at 2.5 h; 100% at 3.54 h)")
)

p12d <- ggplot(df_12d, aes(x = Time, y = Progress, color = Curve, linetype = Curve)) +
  annotate("rect", xmin = 2.5, xmax = 5, ymin = 0, ymax = 105, fill = "#FADBD8", alpha = 0.45) +
  geom_line(linewidth = 1.1) +
  scale_color_manual(values = c(
    "Assumed mining (2.5 h)" = "#1A1A1A",
    "Single enzyme (45.0% at 2.5 h)" = "#2980B9",
    "Combined activity (59.3% at 2.5 h; 100% at 3.54 h)" = "#C0392B"
  )) +
  scale_linetype_manual(values = c(
    "Assumed mining (2.5 h)" = "dashed",
    "Single enzyme (45.0% at 2.5 h)" = "dotted",
    "Combined activity (59.3% at 2.5 h; 100% at 3.54 h)" = "solid"
  )) +
  scale_x_continuous(breaks = 0:5, limits = c(0, 5)) +
  scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 105)) +
  labs(x = "Simulated time (h)", y = "Modeled progress (%)") +
  acs_theme +
  theme(legend.box = "vertical")

fig12_acs <- (p12a | p12b) / (p12c | p12d) +
  plot_annotation(
    tag_levels = "a",
    theme = theme(plot.tag = element_text(size = 12, face = "bold"))
  )

ggsave("Figure12_ACS_300DPI.png", plot = fig12_acs, width = 10, height = 8, units = "in", dpi = 300, bg = "white")
ggsave("Figure12_ACS_300DPI.tiff", plot = fig12_acs, width = 10, height = 8, units = "in", dpi = 300, compression = "lzw", bg = "white")

message(">>> Table S5 CSV and ACS-compliant Figure 12 (300 DPI) saved.")
