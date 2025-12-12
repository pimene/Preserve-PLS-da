library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(ropls)

# -----------------------------
# 1. Define GFR group based on a user-defined cutoff
# -----------------------------
gfr_cutoff <- 4  # <-- change this value to test different cutoffs
additional_metadata$GFR_group <- ifelse(additional_metadata$slope <= gfr_cutoff, "Rapid", "Stable")

# -----------------------------
# 2. Pivot to wide format (keep Treatment from long df)
# -----------------------------
preserve_met_wide_2 <- pivot_wider(
  preserve_met_long,
  id_cols = c(SampleID, GFR, Treatment),  # Treatment comes from long df
  names_from = Metabolite,
  values_from = delta_Value
) %>% as.data.frame()

# -----------------------------
# 3. Merge with metadata including GFR_group
# -----------------------------
metadata_cols <- c("SampleID","Age","mean_egfr","GFR_group")  # Sex removed
preserve_met_wide <- merge(
  additional_metadata[, metadata_cols],
  preserve_met_wide_2,
  by = "SampleID"
)

# Set rownames and remove SampleID column
rownames(preserve_met_wide) <- preserve_met_wide$SampleID
preserve_met_wide$SampleID <- NULL

# -----------------------------
# 4. Create grouping factor (GFR_group only)
# -----------------------------
combined_group <- factor(preserve_met_wide$GFR_group)

# -----------------------------
# 5. Select only numeric metabolite columns
# -----------------------------
non_numeric_cols <- c("Age", "GFR", "GFR_group", "Treatment")  # exclude all metadata
metabolite_matrix <- as.matrix(preserve_met_wide[, !(colnames(preserve_met_wide) %in% non_numeric_cols)])

# -----------------------------
# 6. Run PLS-DA
# -----------------------------
plsda_res <- opls(metabolite_matrix, combined_group, predI = 2, orthoI = 0)

# -----------------------------
# 7. Extract scores
# -----------------------------
scores_df <- as.data.frame(plsda_res@scoreMN)
scores_df$Sample <- rownames(scores_df)
scores_df$Group <- combined_group

# -----------------------------
# 8. Extract top loadings for biplot
# -----------------------------
loadings_Nx <- plsda_res@loadingMN
loading_magnitude <- sqrt(loadings_Nx[,1]^2 + loadings_Nx[,2]^2)
top_n <- 5
top_metabolites_idx <- order(loading_magnitude, decreasing = TRUE)[1:top_n]

loadings_df <- as.data.frame(loadings_Nx[top_metabolites_idx, 1:2])
colnames(loadings_df) <- c("LV1", "LV2")
loadings_df$Metabolite <- colnames(metabolite_matrix)[top_metabolites_idx]

# Scale loadings for biplot
score_sd <- apply(scores_df[, 1:2], 2, sd)
loading_sd <- apply(loadings_Nx[top_metabolites_idx, 1:2], 2, sd)
scaling_factor <- score_sd / loading_sd
final_scale <- min(scaling_factor) * 0.7
loadings_df$LV1 <- loadings_Nx[top_metabolites_idx, 1] * final_scale
loadings_df$LV2 <- loadings_Nx[top_metabolites_idx, 2] * final_scale

# -----------------------------
# 9. Variance contribution for axis labels
# -----------------------------
score_var <- apply(plsda_res@scoreMN, 2, var)
lv_contrib <- score_var / sum(score_var)

# -----------------------------
# 10. Plot biplot
# -----------------------------
Biplot_GFR <- ggplot(scores_df, aes(x = p1, y = p2, color = Group)) +
  geom_point(size = 2) +
  stat_ellipse(aes(group = Group), linetype = 2) +
  geom_segment(data = loadings_df,
               aes(x = 0, y = 0, xend = LV1, yend = LV2),
               arrow = arrow(length = unit(0.2, "cm")), color = "red") +
  geom_text_repel(data = loadings_df,
                  aes(x = LV1, y = LV2, label = Metabolite),
                  color = "red", size = 4,
                  max.overlaps = Inf,
                  force = 0.5,
                  box.padding = 0.2,
                  point.padding = 0.4,
                  nudge_x = 0.8 * sign(loadings_df$LV1),
                  nudge_y = 0.8 * sign(loadings_df$LV2)) +
  labs(
    x = paste0("PLS-DA LV1 (", round(lv_contrib[1] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)"),
    y = paste0("PLS-DA LV2 (", round(lv_contrib[2] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)")
  ) +
  theme_minimal() +
  scale_color_discrete(name = "GFR group") +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12)
  )

Biplot_GFR


### Testing various cutoffs

###

library(dplyr)
library(tidyr)
library(ropls)

# Define the range of cutoffs to test
cutoff_range <- -3:4

# Store results
results <- data.frame(
  cutoff = numeric(),
  R2Y = numeric(),
  Q2 = numeric(),
  stringsAsFactors = FALSE
)

# Pivot wide once (Treatment is in long df)
preserve_met_wide_2 <- pivot_wider(
  preserve_met_long,
  id_cols = c(SampleID, GFR, Treatment),
  names_from = Metabolite,
  values_from = delta_Value
) %>% as.data.frame()

metadata_cols <- c("SampleID","Age","mean_egfr")  # GFR_group will be added in the loop
non_numeric_cols <- c("Age", "GFR", "GFR_group", "Treatment")  # columns to exclude from metabolite matrix

# Loop over each cutoff
for (gfr_cutoff in cutoff_range) {
  
  # Define GFR group based on current cutoff
  additional_metadata$GFR_group <- ifelse(additional_metadata$slope <= gfr_cutoff, "Rapid", "Stable")
  
  # Merge with wide metabolite data
  preserve_met_wide <- merge(
    additional_metadata[, c(metadata_cols, "GFR_group")],
    preserve_met_wide_2,
    by = "SampleID"
  )
  
  rownames(preserve_met_wide) <- preserve_met_wide$SampleID
  preserve_met_wide$SampleID <- NULL
  
  # Create grouping factor
  combined_group <- factor(preserve_met_wide$GFR_group)
  
  # Select numeric metabolite matrix
  metabolite_matrix <- as.matrix(preserve_met_wide[, !(colnames(preserve_met_wide) %in% non_numeric_cols)])
  
  # Skip cutoffs that create a group with <2 samples
  if (any(table(combined_group) < 2)) next
  
  # Run PLS-DA (removed printL argument)
  plsda_res <- opls(metabolite_matrix, combined_group, predI = 2, orthoI = 0)
  
  # Store R2Y and Q2
  results <- rbind(results, data.frame(
    cutoff = gfr_cutoff,
    R2Y = plsda_res@summaryDF$`R2Y(cum)`,
    Q2  = plsda_res@summaryDF$`Q2(cum)`
  ))
}

# Find the cutoff with the maximum Q2 (predictive ability)
best_cutoff <- results$cutoff[which.max(results$Q2)]
best_cutoff
results