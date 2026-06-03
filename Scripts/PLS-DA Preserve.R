
setwd("\\\\storage.erasmusmc.nl/m/MyDocs/094546/My Documents/R/Preserve-PLS-da/Raw data")
setwd("C:/Users/peaga/Documents/R/CIAmetabolon/Preserve-PLS-da/Raw data")
library(tidyr)
library(vegan)
library(ropls)


dir()

#preserve_met_long <- read.table("preserve_urine_metamerged_delta_2.csv", dec = ".", sep = ",", head=T, fill=T)
#preserve_met_long$SampleID <- sub("^U_", "", preserve_met_long$SampleID)

#preserve_met_long <- read.table("urine_targeted_delta.csv", dec = ".", sep = ",", head=T, fill=T)
#preserve_met_long <- read.table("plasma_targeted_delta.csv", dec = ".", sep = ",", head=T, fill=T)

## Urine
#preserve_met_long_pqn <- read.table("values_delta_urine_preserve_noU.csv", dec = ".", sep = ",", head=T, fill=T)
## Plasma
preserve_met_long_pqn <- read.table("values_delta_plasma_preserve_noU.csv", dec = ".", sep = ",", head=T, fill=T)

additional_metadata <- read.table("Additional metadata.csv", dec = ".", sep = ";", head=T, fill=T)

#View(preserve_met_long)
#View(preserve_met_long_pqn)
str(additional_metadata)

colnames(additional_metadata)[colnames(additional_metadata) == "mnpaid"] <- "SampleID"

preserve_met_wide_2 <- pivot_wider(
  preserve_met_long_pqn,
  id_cols = c(SampleID, GFR, Treatment),  # Add all columns you want to keep
  names_from = Metabolite,
  values_from = Delta
)

#View(preserve_met_wide_2)

preserve_met_wide_2 <- as.data.frame(preserve_met_wide_2)
preserve_met_wide <- merge(additional_metadata[,c(2,7,8,11)], preserve_met_wide_2, by = "SampleID")
dim(preserve_met_wide)
str(additional_metadata[,c(2,7,8,11)])

colnames(preserve_met_wide_2)
colnames(additional_metadata)
dim(additional_metadata[,c(2,7,8,11)])
dim(preserve_met_wide_2)
dim(preserve_met_wide)
#View(preserve_met_wide)


rownames(preserve_met_wide) <- preserve_met_wide$SampleID
preserve_met_wide$SampleID <- NULL
preserve_met_wide <- preserve_met_wide[!(rownames(preserve_met_wide) %in% c("BE_035","GE_16")), ]
#preserve_met_wide <- preserve_met_wide[!(rownames(preserve_met_wide) %in% c("U")), ]

# Ensure GFR (or Treatment) is matched to sample order in the matrix
group_labels <- preserve_met_long[!duplicated(preserve_met_long$SampleID), c("SampleID", "GFR")]
group_vec <- group_labels$GFR[match(rownames(preserve_met_wide), group_labels$SampleID)]
group_vec <- factor(group_vec)
group_vec <- droplevels(group_vec)


# metabolite_matrix should be numeric
metabolite_matrix <- as.matrix(preserve_met_wide[, -c(1,2,3,4,5)])
plsda_res <- opls(metabolite_matrix, group_vec, predI = 2, orthoI = 0)

scores_df <- as.data.frame(plsda_res@scoreMN)
scores_df$Sample <- rownames(scores_df)
scores_df$Group <- group_vec

colnames(metabolite_matrix)

loadings_Nx <- plsda_res@loadingMN
loading_magnitude <- sqrt(loadings_Nx[,1]^2 + loadings_Nx[,2]^2)
top_n <- 5
top_metabolites_idx <- order(loading_magnitude, decreasing = TRUE)[1:top_n]
loadings_df <- as.data.frame(loadings_Nx[top_metabolites_idx, 1:2])
colnames(loadings_df) <- c("LV1", "LV2")
loadings_df$Metabolite <- colnames(metabolite_matrix)[top_metabolites_idx]

# Scale loadings to scores for biplot
score_sd <- apply(scores_df[, c("p1", "p2")], 2, sd)
loading_sd <- apply(loadings_Nx[top_metabolites_idx, 1:2], 2, sd)
scaling_factor <- score_sd / loading_sd
final_scale <- min(scaling_factor) * 0.7
loadings_df$LV1 <- loadings_Nx[top_metabolites_idx, 1] * final_scale
loadings_df$LV2 <- loadings_Nx[top_metabolites_idx, 2] * final_scale

# Variance contribution for axis labels
score_var <- apply(plsda_res@scoreMN, 2, var)
lv_contrib <- score_var / sum(score_var)

# Define group labels for legend
group_labels_for_legend <- c(
  "Rapid eGFR decline" = "Rapid",
  "Stable eGFR" = "Stable"
)

library(ggplot2)
library(ggrepel)

Biplot_GFR <- ggplot(scores_df, aes(x = p1, y = p2, color = Group)) +
  geom_point(size = 2) +
  stat_ellipse(aes(group = Group), linetype = 2) +
  geom_segment(data = loadings_df,
               aes(x = 0, y = 0, xend = LV1, yend = LV2),
               arrow = arrow(length = unit(0.2, "cm")), color = "red") +
  geom_text_repel(
    data = loadings_df,
    aes(x = LV1, y = LV2, label = Metabolite),
    color = "red", size = 4,
    max.overlaps = Inf,
    force = 0.5,
    box.padding = 0.2,
    point.padding = 0.4,
    nudge_x = 0.8 * sign(loadings_df$LV1),
    nudge_y = 0.8 * sign(loadings_df$LV2)
  ) +
  labs(
    x = paste0("PLS-DA LV1 (", round(lv_contrib[1] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)"),
    y = paste0("PLS-DA LV2 (", round(lv_contrib[2] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)")
  ) +
  theme_minimal() +
  scale_color_discrete(name = NULL, labels = group_labels_for_legend) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12)
  )

Biplot_GFR

Biplot_GFR <- ggplot(scores_df, aes(x = p1, y = p2, color = Group)) +
  geom_point(size = 2) +
  stat_ellipse(aes(group = Group), linetype = 2) +
  # Add sample ID labels to each point
  geom_text_repel(
    aes(label = Sample),  # This labels each data point with its SampleID
    size = 3,
    max.overlaps = Inf
  ) +
  geom_segment(data = loadings_df,
               aes(x = 0, y = 0, xend = LV1, yend = LV2),
               arrow = arrow(length = unit(0.2, "cm")), color = "red") +
  geom_text_repel(
    data = loadings_df,
    aes(x = LV1, y = LV2, label = Metabolite),
    color = "red", size = 4,
    max.overlaps = Inf,
    force = 0.5,
    box.padding = 0.2,
    point.padding = 0.4,
    nudge_x = 0.8 * sign(loadings_df$LV1),
    nudge_y = 0.8 * sign(loadings_df$LV2)
  ) +
  labs(
    x = paste0("PLS-DA LV1 (", round(lv_contrib[1] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)"),
    y = paste0("PLS-DA LV2 (", round(lv_contrib[2] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)")
  ) +
  theme_minimal() +
  scale_color_discrete(name = NULL, labels = group_labels_for_legend) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12)
  )

Biplot_GFR


# Analysis of combined metadata to check what causes differences
preserve_met_wide <- preserve_met_wide[!(rownames(preserve_met_wide) %in% c("BE_035","GE_16")), ]
meta_df <- preserve_met_wide[, c("Sex","GFR","Age","Treatment")]
metabolite_matrix_exc <- metabolite_matrix[!(rownames(metabolite_matrix) %in% c("BE_035","GE_16")), ]

#View(meta_df)
#View(metabolite_matrix)

adonis2(metabolite_matrix_exc ~ Sex + GFR + Age + Treatment, data = meta_df, method = "euclidean")

rda_res <- rda(metabolite_matrix_exc ~ Sex + GFR + Age + Treatment, data = meta_df)
summary(rda_res)
anova(rda_res)  

rda_full <- rda(metabolite_matrix_exc ~ Sex + GFR + Age + Treatment, data = meta_df)
rda_null <- rda(metabolite_matrix_exc ~ 1, data = meta_df)

step_rda <- ordiR2step(rda_null, scope = formula(rda_full), direction = "both")
step_rda  # shows which variables are selected


##### TREATMENT EFFECT
#####

preserve_met_wide <- pivot_wider(
  preserve_met_long_pqn,
  id_cols = c(SampleID, GFR, Treatment),  # Add all columns you want to keep
  names_from = Metabolite,
  values_from = Delta
)


preserve_met_wide <- as.data.frame(preserve_met_wide)
rownames(preserve_met_wide) <- preserve_met_wide$SampleID
preserve_met_wide$SampleID <- NULL
#preserve_met_wide <- preserve_met_wide[!(rownames(preserve_met_wide) %in% c("U_ZH_083", "U_ZH_083_V11","U_GE_16")), ]
preserve_met_wide <- preserve_met_wide[!(rownames(preserve_met_wide) %in% c("BE_035")), ]

# Ensure GFR (or Treatment) is matched to sample order in the matrix
group_labels <- preserve_met_long[!duplicated(preserve_met_long$SampleID), c("SampleID", "Treatment")]
group_vec <- group_labels$Treatment[match(rownames(preserve_met_wide), group_labels$SampleID)]
group_vec <- factor(group_vec)
group_vec <- droplevels(group_vec)



library(ropls)

metabolite_matrix <- as.matrix(preserve_met_wide[, -c(1,2)])
plsda_res <- opls(metabolite_matrix, group_vec, predI = 2, orthoI = 0)

scores_df <- as.data.frame(plsda_res@scoreMN)
scores_df$Sample <- rownames(scores_df)
scores_df$Group <- group_vec

colnames(metabolite_matrix)

loadings_Nx <- plsda_res@loadingMN
loading_magnitude <- sqrt(loadings_Nx[,1]^2 + loadings_Nx[,2]^2)
top_n <- 5
top_metabolites_idx <- order(loading_magnitude, decreasing = TRUE)[1:top_n]
loadings_df <- as.data.frame(loadings_Nx[top_metabolites_idx, 1:2])
colnames(loadings_df) <- c("LV1", "LV2")
loadings_df$Metabolite <- colnames(metabolite_matrix)[top_metabolites_idx]

# Scale loadings to scores for biplot
score_sd <- apply(scores_df[, c("p1", "p2")], 2, sd)
loading_sd <- apply(loadings_Nx[top_metabolites_idx, 1:2], 2, sd)
scaling_factor <- score_sd / loading_sd
final_scale <- min(scaling_factor) * 0.7
loadings_df$LV1 <- loadings_Nx[top_metabolites_idx, 1] * final_scale
loadings_df$LV2 <- loadings_Nx[top_metabolites_idx, 2] * final_scale

# Variance contribution for axis labels
score_var <- apply(plsda_res@scoreMN, 2, var)
lv_contrib <- score_var / sum(score_var)

# Define group labels for legend
group_labels_for_legend <- c(
  "Placebo" = "Plac",
  "NaHCO3" = "Bic"
)

# Biplot
Biplot_Treatment <- ggplot(scores_df, aes(x = p1, y = p2, color = Group)) +
  geom_point(size = 2) +
  stat_ellipse(aes(group = Group), linetype = 2) +
  geom_segment(data = loadings_df,
               aes(x = 0, y = 0, xend = LV1, yend = LV2),
               arrow = arrow(length = unit(0.2, "cm")), color = "red") +
  geom_text_repel(
    data = loadings_df,
    aes(x = LV1, y = LV2, label = Metabolite),
    color = "red", size = 4,
    max.overlaps = Inf,
    force = 0.5,
    box.padding = 0.2,
    point.padding = 0.4,
    nudge_x = 0.8 * sign(loadings_df$LV1),
    nudge_y = 0.8 * sign(loadings_df$LV2)
  ) +
  labs(
    x = paste0("PLS-DA LV1 (", round(lv_contrib[1] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)"),
    y = paste0("PLS-DA LV2 (", round(lv_contrib[2] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)")
  ) +
  theme_minimal() +
  scale_color_discrete(name = NULL, labels = group_labels_for_legend) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12)
  )

Biplot_Treatment


###
#preserve_met_wide <- preserve_met_wide[!(rownames(preserve_met_wide) %in% c("U_ZH_113","U_BE_038","U_ZH_090","U_BE_048")), ]

# Ensure GFR (or Treatment) is matched to sample order in the matrix
group_labels <- additional_metadata[!duplicated(additional_metadata$SampleID), c("SampleID", "Sex")]
group_vec <- group_labels$Sex[match(rownames(preserve_met_wide), group_labels$SampleID)]
group_vec <- factor(group_vec)
group_vec <- droplevels(group_vec)

library(ropls)

metabolite_matrix <- as.matrix(preserve_met_wide[, -c(1,2,3,4,5)])
plsda_res <- opls(metabolite_matrix, group_vec, predI = 2, orthoI = 0)

scores_df <- as.data.frame(plsda_res@scoreMN)
scores_df$Sample <- rownames(scores_df)
scores_df$Group <- group_vec

colnames(metabolite_matrix)

loadings_Nx <- plsda_res@loadingMN
loading_magnitude <- sqrt(loadings_Nx[,1]^2 + loadings_Nx[,2]^2)
top_n <- 7
top_metabolites_idx <- order(loading_magnitude, decreasing = TRUE)[1:top_n]
loadings_df <- as.data.frame(loadings_Nx[top_metabolites_idx, 1:2])
colnames(loadings_df) <- c("LV1", "LV2")
loadings_df$Metabolite <- colnames(metabolite_matrix)[top_metabolites_idx]

# Scale loadings to scores for biplot
score_sd <- apply(scores_df[, c("p1", "p2")], 2, sd)
loading_sd <- apply(loadings_Nx[top_metabolites_idx, 1:2], 2, sd)
scaling_factor <- score_sd / loading_sd
final_scale <- min(scaling_factor) * 0.7
loadings_df$LV1 <- loadings_Nx[top_metabolites_idx, 1] * final_scale
loadings_df$LV2 <- loadings_Nx[top_metabolites_idx, 2] * final_scale

# Variance contribution for axis labels
score_var <- apply(plsda_res@scoreMN, 2, var)
lv_contrib <- score_var / sum(score_var)

# Define group labels for legend
group_labels_for_legend <- c(
  "Rapid eGFR decline" = "Rapid",
  "Stable eGFR" = "Stable"
)

library(ggplot2)
library(ggrepel)

Biplot_Sex <- ggplot(scores_df, aes(x = p1, y = p2, color = Group)) +
  geom_point(size = 2) +
  stat_ellipse(aes(group = Group), linetype = 2) +
  geom_segment(data = loadings_df,
               aes(x = 0, y = 0, xend = LV1, yend = LV2),
               arrow = arrow(length = unit(0.2, "cm")), color = "red") +
  geom_text_repel(
    data = loadings_df,
    aes(x = LV1, y = LV2, label = Metabolite),
    color = "red", size = 4,
    max.overlaps = Inf,
    force = 0.5,
    box.padding = 0.2,
    point.padding = 0.4,
    nudge_x = 0.8 * sign(loadings_df$LV1),
    nudge_y = 0.8 * sign(loadings_df$LV2)
  ) +
  labs(
    x = paste0("PLS-DA LV1 (", round(lv_contrib[1] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)"),
    y = paste0("PLS-DA LV2 (", round(lv_contrib[2] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)")
  ) +
  theme_minimal() +
  scale_color_discrete(name = NULL, labels = group_labels_for_legend) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12)
  )

Biplot_Sex

Biplot_Sex_2 <- ggplot(scores_df, aes(x = p1, y = p2, color = Group)) +
  geom_point(size = 2) +
  stat_ellipse(aes(group = Group), linetype = 2) +
  # Add sample ID labels to each point
  geom_text_repel(
    aes(label = Sample),  # This labels each data point with its SampleID
    size = 3,
    max.overlaps = Inf
  ) +
  geom_segment(data = loadings_df,
               aes(x = 0, y = 0, xend = LV1, yend = LV2),
               arrow = arrow(length = unit(0.2, "cm")), color = "red") +
  geom_text_repel(
    data = loadings_df,
    aes(x = LV1, y = LV2, label = Metabolite),
    color = "red", size = 4,
    max.overlaps = Inf,
    force = 0.5,
    box.padding = 0.2,
    point.padding = 0.4,
    nudge_x = 0.8 * sign(loadings_df$LV1),
    nudge_y = 0.8 * sign(loadings_df$LV2)
  ) +
  labs(
    x = paste0("PLS-DA LV1 (", round(lv_contrib[1] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)"),
    y = paste0("PLS-DA LV2 (", round(lv_contrib[2] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)")
  ) +
  theme_minimal() +
  scale_color_discrete(name = NULL, labels = group_labels_for_legend) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12)
  )

Biplot_Sex_2


#### Sex + GFR grouping
###

combined_group <- factor(paste0(preserve_met_wide$Sex, "_", preserve_met_wide$GFR))
table(combined_group)  # check how many samples per group

# Identify metadata columns
metadata_cols <- c("SampleID","Age","mean_egfr","Sex", "GFR", "Treatment")  
# Keep only numeric metabolite columns
metabolite_matrix <- as.matrix(preserve_met_wide[, !(colnames(preserve_met_wide) %in% metadata_cols)])

plsda_res <- opls(metabolite_matrix, combined_group, predI = 2, orthoI = 0)

scores_df <- as.data.frame(plsda_res@scoreMN)
scores_df$Sample <- rownames(scores_df)
scores_df$Group <- combined_group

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

score_var <- apply(plsda_res@scoreMN, 2, var)
lv_contrib <- score_var / sum(score_var)

group_labels_for_legend <- levels(combined_group)

Biplot_SexGFR <- ggplot(scores_df, aes(x = p1, y = p2, color = Group)) +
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
  scale_color_discrete(name = "Sex + GFR") +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12)
  )

Biplot_SexGFR

#### ONLY MALES

####


#preserve_met_wide <- preserve_met_wide[!(rownames(preserve_met_wide) %in% c("U_ZH_113","U_BE_038","U_ZH_090","U_BE_048")), ]
preserve_met_wide_males <-  subset(preserve_met_wide, Sex=="male")
preserve_met_wide_males$GFR

# Ensure GFR (or Treatment) is matched to sample order in the matrix
group_labels <- preserve_met_long[!duplicated(preserve_met_long$SampleID), c("SampleID", "GFR")]
group_vec <- group_labels$GFR[match(rownames(preserve_met_wide_males), group_labels$SampleID)]
group_vec <- factor(group_vec)
group_vec <- droplevels(group_vec)


library(ropls)

metabolite_matrix <- as.matrix(preserve_met_wide_males[, -c(1,2,3,4,5)])
plsda_res <- opls(metabolite_matrix, group_vec, predI = 2, orthoI = 0)

scores_df <- as.data.frame(plsda_res@scoreMN)
scores_df$Sample <- rownames(scores_df)
scores_df$Group <- group_vec

colnames(metabolite_matrix)

loadings_Nx <- plsda_res@loadingMN
loading_magnitude <- sqrt(loadings_Nx[,1]^2 + loadings_Nx[,2]^2)
top_n <- 5
top_metabolites_idx <- order(loading_magnitude, decreasing = TRUE)[1:top_n]
loadings_df <- as.data.frame(loadings_Nx[top_metabolites_idx, 1:2])
colnames(loadings_df) <- c("LV1", "LV2")
loadings_df$Metabolite <- colnames(metabolite_matrix)[top_metabolites_idx]

# Scale loadings to scores for biplot
score_sd <- apply(scores_df[, c("p1", "p2")], 2, sd)
loading_sd <- apply(loadings_Nx[top_metabolites_idx, 1:2], 2, sd)
scaling_factor <- score_sd / loading_sd
final_scale <- min(scaling_factor) * 0.7
loadings_df$LV1 <- loadings_Nx[top_metabolites_idx, 1] * final_scale
loadings_df$LV2 <- loadings_Nx[top_metabolites_idx, 2] * final_scale

# Variance contribution for axis labels
score_var <- apply(plsda_res@scoreMN, 2, var)
lv_contrib <- score_var / sum(score_var)

# Define group labels for legend
group_labels_for_legend <- c(
  "Rapid eGFR decline" = "Rapid",
  "Stable eGFR" = "Stable"
)

library(ggplot2)
library(ggrepel)

Biplot_GFR <- ggplot(scores_df, aes(x = p1, y = p2, color = Group)) +
  geom_point(size = 2) +
  stat_ellipse(aes(group = Group), linetype = 2) +
  geom_segment(data = loadings_df,
               aes(x = 0, y = 0, xend = LV1, yend = LV2),
               arrow = arrow(length = unit(0.2, "cm")), color = "red") +
  geom_text_repel(
    data = loadings_df,
    aes(x = LV1, y = LV2, label = Metabolite),
    color = "red", size = 4,
    max.overlaps = Inf,
    force = 0.5,
    box.padding = 0.2,
    point.padding = 0.4,
    nudge_x = 0.8 * sign(loadings_df$LV1),
    nudge_y = 0.8 * sign(loadings_df$LV2)
  ) +
  labs(
    x = paste0("PLS-DA LV1 (", round(lv_contrib[1] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)"),
    y = paste0("PLS-DA LV2 (", round(lv_contrib[2] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)")
  ) +
  theme_minimal() +
  scale_color_discrete(name = NULL, labels = group_labels_for_legend) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12)
  )

Biplot_GFR

Biplot_GFR <- ggplot(scores_df, aes(x = p1, y = p2, color = Group)) +
  geom_point(size = 2) +
  stat_ellipse(aes(group = Group), linetype = 2) +
  # Add sample ID labels to each point
  geom_text_repel(
    aes(label = Sample),  # This labels each data point with its SampleID
    size = 3,
    max.overlaps = Inf
  ) +
  geom_segment(data = loadings_df,
               aes(x = 0, y = 0, xend = LV1, yend = LV2),
               arrow = arrow(length = unit(0.2, "cm")), color = "red") +
  geom_text_repel(
    data = loadings_df,
    aes(x = LV1, y = LV2, label = Metabolite),
    color = "red", size = 4,
    max.overlaps = Inf,
    force = 0.5,
    box.padding = 0.2,
    point.padding = 0.4,
    nudge_x = 0.8 * sign(loadings_df$LV1),
    nudge_y = 0.8 * sign(loadings_df$LV2)
  ) +
  labs(
    x = paste0("PLS-DA LV1 (", round(lv_contrib[1] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)"),
    y = paste0("PLS-DA LV2 (", round(lv_contrib[2] * plsda_res@summaryDF$`R2X(cum)` * 100, 1), "%)")
  ) +
  theme_minimal() +
  scale_color_discrete(name = NULL, labels = group_labels_for_legend) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12)
  )

Biplot_GFR

####

# Analysis of combined metadata to check what causes differences
meta_df <- preserve_met_wide[, c("Sex","GFR","Age","Treatment")]
adonis2(metabolite_matrix ~ Sex + GFR + Age + Treatment, data = meta_df, method = "euclidean")

rda_res <- rda(metabolite_matrix ~ Sex + GFR + Age + Treatment, data = meta_df)
summary(rda_res)
anova(rda_res)  

rda_full <- rda(metabolite_matrix ~ Sex + GFR + Age + Treatment, data = meta_df)
rda_null <- rda(metabolite_matrix ~ 1, data = meta_df)

step_rda <- ordiR2step(rda_null, scope = formula(rda_full), direction = "both")
step_rda  # shows which variables are selected

