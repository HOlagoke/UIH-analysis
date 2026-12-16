# ============================================================
# 06j_cri_only_check.R — Classification from credible intervals alone
# instead of BH-adjusted p-values. No fitting; reads primary_results.csv (06d).
#
# For each outcome-pollutant pair and each model (spatial BYM2, non-spatial):
#   cri_excludes_zero  the 95% CrI of the AME per IQR excludes zero
#   bh_significant     the BH-adjusted p < 0.05 (BH within each model family, as in 06d)
# Pair classification (SAP §11.2, labels as in 06d):
#   label_bh   current rule: attenuated if the spatial BH-adjusted p >= 0.05;
#              otherwise retained if the spatial and non-spatial medians share
#              a sign, and reversed if they do not
#   label_cri  the same rule with "spatial 95% CrI includes zero" in place of
#              "spatial BH-adjusted p >= 0.05"
# ============================================================

source("R/00_setup.R")

classify <- function(spatial_null, b_sp, b_ns) {
  case_when(spatial_null              ~ "attenuated",
            sign(b_sp) == sign(b_ns)  ~ "retained",
            TRUE                      ~ "reversed")
}

primary <- read_csv(path_table("primary_results.csv"), show_col_types = FALSE)

pairs <- primary |>
  mutate(sp_cri_excludes_zero = ame_q025 > 0 | ame_q975 < 0,
         ns_cri_excludes_zero = ns_ame_q025 > 0 | ns_ame_q975 < 0,
         label_bh  = classify(p_bh >= 0.05, b_median, ns_b_median),
         label_cri = classify(!sp_cri_excludes_zero, b_median, ns_b_median),
         label_changes = label_bh != label_cri)

cri_only_check <- bind_rows(
  pairs |> transmute(outcome, pollutant, model = "spatial",
                     ame_median, ame_q025, ame_q975, p_bh,
                     cri_excludes_zero = sp_cri_excludes_zero,
                     bh_significant    = p_bh < 0.05,
                     label_bh, label_cri, label_changes),
  pairs |> transmute(outcome, pollutant, model = "non-spatial",
                     ame_median = ns_ame_median, ame_q025 = ns_ame_q025,
                     ame_q975 = ns_ame_q975, p_bh = ns_p_bh,
                     cri_excludes_zero = ns_cri_excludes_zero,
                     bh_significant    = ns_p_bh < 0.05,
                     label_bh, label_cri, label_changes)) |>
  mutate(significance_changes = cri_excludes_zero != bh_significant) |>
  arrange(match(outcome, c("cancer", "depression", "fmd")),
          match(pollutant, c("pm25", "no2")), desc(model))

write_csv(cri_only_check, path_table("cri_only_check.csv"))

print(cri_only_check |> select(outcome, pollutant, model, p_bh, cri_excludes_zero,
                               bh_significant, label_bh, label_cri), n = Inf)

changed <- cri_only_check |> filter(significance_changes | label_changes)
if (nrow(changed) == 0) {
  message("No pair changes its conclusion when classified by CrIs alone")
} else {
  message("Rows where the CrI-only conclusion differs from the BH-based one:")
  print(changed |> select(outcome, pollutant, model, ame_q025, ame_q975, p_bh,
                          cri_excludes_zero, bh_significant, label_bh, label_cri), n = Inf)
}
