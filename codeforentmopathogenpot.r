# ==============================================================================
# SCRIPT: GBS19_Sensitivity_and_KmVmax_Analysis.R
# PURPOSE:
#   1. Reconcile repository baseline equations (15 * t^1.5 -> 3.54 h, NOT 1.8 h)
#   2. Perform parametric sensitivity analysis for Section 2.9
#   3. Provide a transparent, assumption-based Km/Vmax scaling exploration
# ==============================================================================

required_pkgs <- c("ggplot2", "dplyr", "tidyr", "patchwork", "knitr")
new_pkgs <- required_pkgs[!required_pkgs %in% installed.packages()[, "Package"]]
if (length(new_pkgs) > 0) install.packages(new_pkgs)

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(knitr)

# ------------------------------------------------------------------------------
# 1. VERIFY EXACT REPOSITORY BASELINE EQUATIONS
# ------------------------------------------------------------------------------
t_seq <- seq(0, 5, length.out = 501)

baseline_df <- data.frame(
  Time = t_seq,
  Larval_Entry = pmin(100, (100 / 2.5) * t_seq),
  Static_Enzyme = pmin(100, 18 * t_seq),
  Triad_Baseline = pmin(100, 15 * t_seq^1.5)
)

t100_static <- 100 / 18
t100_triad  <- (100 / 15)^(2 / 3)

cat("=== REPOSITORY BASELINE CHECK (EXACT VALUES) ===\n")
cat(sprintf("Static enzyme (18 * t) at 2.5 h:    %.1f%% | Reaches 100%% at: %.2f h\n", 18 * 2.5, t100_static))
cat(sprintf("Triad (15 * t^1.5) at 2.5 h:        %.1f%% | Reaches 100%% at: %.2f h\n", 15 * 2.5^1.5, t100_triad))
cat("Note: Repository baseline reaches 100% at 3.54 h, NOT 1.8 h.\n\n")

# ------------------------------------------------------------------------------
# 2. PARAMETRIC SENSITIVITY ANALYSIS (k_triad, alpha, and Damage Threshold)
# ------------------------------------------------------------------------------
# Test across k_triad = 10 to 30 and synergy exponent alpha = 1.2 to 2.0
sens_grid <- expand.grid(
  k_triad = c(10, 15, 20, 25, 30),
  alpha = c(1.2, 1.5, 1.8, 2.0),
  D_thresh = c(60, 80, 100)
) %>%
  mutate(
    Time_to_Threshold_h = (D_thresh / k_triad)^(1 / alpha),
    Meets_2.5h_Window = Time_to_Threshold_h <= 2.5,
    Progress_at_2.5h = pmin(100, k_triad * 2.5^alpha)
  )

write.csv(sens_grid, "GBS19_Sensitivity_Analysis_Table.csv", row.names = FALSE)

cat("=== SENSITIVITY SUMMARY (D_thresh = 100%) ===\n")
print(kable(
  sens_grid %>% filter(D_thresh == 100) %>% select(k_triad, alpha, Progress_at_2.5h, Time_to_Threshold_h, Meets_2.5h_Window),
  digits = 2
))

# Plot 1: Heatmap of Time to Reach Hypothetical 100% Damage Threshold
p_heatmap <- sens_grid %>%
  filter(D_thresh == 100) %>%
  ggplot(aes(x = factor(k_triad), y = factor(alpha), fill = Time_to_Threshold_h)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f h", Time_to_Threshold_h)), color = "white", fontface = "bold", size = 3.5) +
  scale_fill_gradient2(
    low = "#27AE60", mid = "#F39C12", high = "#C0392B",
    midpoint = 2.5, name = "Time to 100%\nThreshold (h)"
  ) +
  labs(
    title = "Sensitivity Analysis: Time to Reach 100% Hypothetical Damage Threshold",
    subtitle = "Green cells (<= 2.5 h) breach within the assumed post-hatching window; repository baseline (k=15, alpha=1.5) = 3.54 h",
    x = "Combined Activity Coefficient (k_triad)",
    y = "Synergy Exponent (alpha)"
  ) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11))

# ------------------------------------------------------------------------------
# 3. EXPERIMENTAL Km / Vmax CONVERSION BRIDGE (IN VITRO -> CUTICLE HYPOTHESIS)
# ------------------------------------------------------------------------------
# Experimental values from Table 3.4 (in vitro colloidal chitin assay):
Km_free  <- 3.12; Vmax_free  <- 16.32  # mg/mL, mg/mL*min
Km_immob <- 4.05; Vmax_immob <- 15.71  # mg/mL, mg/mL*min

# Effective in vitro velocity at reference substrate concentration [S] = 10 mg/mL
S_ref <- 10.0
v_free_in_vitro  <- (Vmax_free  * S_ref) / (Km_free  + S_ref)
v_immob_in_vitro <- (Vmax_immob * S_ref) / (Km_immob + S_ref)

# Note: Crystalline insect cuticle is much less accessible than colloidal chitin.
# Define a hypothetical accessibility/conversion factor phi (fraction of in vitro rate)
# and show sensitivity across phi = 0.005, 0.01, 0.02 (0.5% to 2% effective rate).
phi_vals <- c(0.005, 0.01, 0.02)
mm_df <- expand.grid(
  Time_h = seq(0, 5, length.out = 200),
  Form = c("Free ChiA (Km=3.12, Vmax=16.32)", "Immobilized ChiA (Km=4.05, Vmax=15.71)"),
  phi = phi_vals
) %>%
  mutate(
    v_base = ifelse(grepl("Free", Form), v_free_in_vitro, v_immob_in_vitro),
    # Convert hypothetical scaled velocity (mg/mL*h) into % damage proxy (capped at 100%)
    Damage_Proxy_Pct = pmin(100, (v_base * 60 * phi) * Time_h),
    Phi_Label = sprintf("Accessibility Factor phi = %.3f", phi)
  )

p_mm <- ggplot(mm_df, aes(x = Time_h, y = Damage_Proxy_Pct, color = Form, linetype = Form)) +
  geom_vline(xintercept = 2.5, linetype = "dotted", color = "#922B21", linewidth = 0.8) +
  geom_line(linewidth = 1.1) +
  facet_wrap(~Phi_Label) +
  scale_color_manual(values = c("Free ChiA (Km=3.12, Vmax=16.32)" = "#27AE60",
                                "Immobilized ChiA (Km=4.05, Vmax=15.71)" = "#8E44AD")) +
  labs(
    title = "Exploratory Scaling of Experimental Km/Vmax Parameters",
    subtitle = "Illustrative conversion from colloidal chitin kinetics using hypothetical accessibility factors (phi)",
    x = "Time (Hours)",
    y = "Hypothetical Damage Proxy (%)",
    color = "Enzyme Form", linetype = "Enzyme Form"
  ) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 11))

# Export 300 DPI combined sensitivity figure
combined_sens <- (p_heatmap / p_mm) + plot_annotation(tag_levels = "A")
ggsave("GBS19_Sensitivity_Analysis_300DPI.png", plot = combined_sens,
       width = 10.5, height = 9, units = "in", dpi = 300, bg = "white")

message(">>> Sensitivity analysis table and 300 DPI figure saved.")
