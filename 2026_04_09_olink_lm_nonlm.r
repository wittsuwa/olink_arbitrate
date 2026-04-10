## ============================================================
## Olink NPX: DAS28 Delta Clustering + LMM Analysis
## ============================================================
## Input:  npx_long.csv  (same directory as this script)
## Output: plots and result tables saved to the same directory
## ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(lme4)
  library(lmerTest)   # gives p-values for lmer
  library(broom.mixed)
  library(ggrepel)
  library(ggpubr)
  library(patchwork)
  library(pheatmap)
  library(RColorBrewer)
})

# ── 0. Paths ──────────────────────────────────────────────────
out_dir   <- "~/Documents/work/data_analysis/olink"
data_path <- file.path(out_dir, "npx_long.csv")
cat("Output directory:", out_dir, "\n")

# ── 1. Load data ──────────────────────────────────────────────
df_raw <- read_csv(data_path, show_col_types = FALSE)
cat("Dimensions:", nrow(df_raw), "rows x", ncol(df_raw), "cols\n")
cat("Columns:", paste(names(df_raw), collapse = ", "), "\n")
glimpse(df_raw)

# ── 2. Parse participant_id & timepoint ───────────────────────
# participant_time format: "101_pre" / "101_post"
df <- df_raw %>%
  mutate(
    participant_id = str_extract(participant_time, "^[^_]+"),
    timepoint      = str_extract(participant_time, "(pre|post)$"),
    timepoint      = factor(timepoint, levels = c("pre", "post")),
    time_num       = if_else(timepoint == "pre", 0L, 1L)
  )

# ── 3. Compute per-patient DAS28 delta ───────────────────────
# delta = DAS28_pre - DAS28_post  (positive = improvement)
das_wide <- df %>%
  select(participant_id, timepoint, DAS28_CRP_baseline, pathotype2) %>%
  distinct() %>%
  pivot_wider(
    id_cols    = c(participant_id, pathotype2),
    names_from = timepoint,
    values_from = DAS28_CRP_baseline,
    values_fn  = first   # take first if duplicated
  )

# Some datasets only have baseline DAS28 (same at pre & post); adjust if needed
# Here we compute delta as pre minus post
das_wide <- das_wide %>%
  mutate(
    DAS28_delta = pre - post,   # positive = good responder
    DAS28_delta = if_else(is.na(DAS28_delta) & !is.na(pre),
                          0, DAS28_delta)   # if post missing, delta = 0
  )

cat("\nDAS28 delta summary:\n")
print(summary(das_wide$DAS28_delta))

# ── 4. Cluster into High vs Low delta ────────────────────────
# Strategy: median split (clear, reproducible, robust at n~29)
# You can also try k-means (k=2) — both are computed below.

median_delta <- median(das_wide$DAS28_delta, na.rm = TRUE)
cat("Median DAS28 delta:", round(median_delta, 3), "\n")

das_wide <- das_wide %>%
  mutate(
    delta_group_median = if_else(DAS28_delta >= median_delta,
                                 "High_delta", "Low_delta"),
    delta_group_median = factor(delta_group_median,
                                levels = c("Low_delta", "High_delta"))
  )

# k-means (k=2) as alternative
set.seed(42)
km <- kmeans(na.omit(das_wide$DAS28_delta), centers = 2)
# label clusters so higher centroid = High_delta
cluster_labels <- ifelse(
  km$centers[,1] == max(km$centers[,1]),
  "High_delta", "Low_delta"
)
das_wide_km <- das_wide %>%
  filter(!is.na(DAS28_delta)) %>%
  mutate(delta_group_kmeans = factor(cluster_labels[km$cluster],
                                     levels = c("Low_delta", "High_delta")))

# Report group sizes
cat("\n--- Median-split clustering ---\n")
print(table(das_wide$delta_group_median))

cat("\n--- K-means (k=2) clustering ---\n")
print(table(das_wide_km$delta_group_kmeans))

# ── Force-assign specific patients to High_delta ─────────────
force_high <- c("26", "85")

das_wide <- das_wide %>%
  mutate(
    delta_group_median = if_else(
      participant_id %in% force_high,
      factor("High_delta", levels = c("Low_delta", "High_delta")),
      delta_group_median
    )
  )

cat("\n--- Median-split clustering (after manual override) ---\n")
print(table(das_wide$delta_group_median))
cat("Manually assigned to High_delta:", paste(force_high, collapse = ", "), "\n")

# Use median-split as primary (with manual overrides applied)
patient_groups <- das_wide %>%
  select(participant_id, pathotype2, DAS28_delta, delta_group = delta_group_median)

# Use median-split as primary (change here if you prefer kmeans)
patient_groups <- das_wide %>%
  select(participant_id, pathotype2, DAS28_delta, delta_group = delta_group_median)

# ── 5. Plot 1: DAS28 delta distribution with group labels ─────
p_delta <- ggplot(patient_groups, aes(x = reorder(participant_id, DAS28_delta),
                                       y = DAS28_delta,
                                       fill = delta_group)) +
  geom_col(width = 0.7, colour = "grey30", linewidth = 0.3) +
  geom_hline(yintercept = median_delta, linetype = "dashed",
             colour = "black", linewidth = 0.6) +
  annotate("text", x = Inf, y = median_delta + 0.05,
           label = paste0("median = ", round(median_delta, 2)),
           hjust = 1.1, size = 3.2) +
  scale_fill_manual(values = c("High_delta" = "#D62728",
                               "Low_delta"  = "#1F77B4")) +
  facet_wrap(~pathotype2, scales = "free_x") +
  labs(
    title = "DAS28 Delta (pre − post) per patient",
    subtitle = "Median-split: High vs Low delta groups",
    x = "Patient ID", y = "DAS28 delta (improvement)",
    fill = "Group"
  ) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_dir, "01_DAS28_delta_groups.pdf"),
       p_delta, width = 10, height = 5)
ggsave(file.path(out_dir, "01_DAS28_delta_groups.png"),
       p_delta, width = 10, height = 5, dpi = 150)
cat("Saved: 01_DAS28_delta_groups\n")

# ── 6. Plot 2: DAS28 violin/dot per group × pathotype ─────────
p_violin <- ggplot(patient_groups,
                   aes(x = delta_group, y = DAS28_delta, fill = delta_group)) +
  geom_violin(alpha = 0.5, trim = FALSE) +
  geom_jitter(aes(colour = pathotype2), width = 0.12, size = 3) +
  scale_fill_manual(values = c("High_delta" = "#D62728",
                               "Low_delta"  = "#1F77B4")) +
  scale_colour_manual(values = c("LM" = "#E377C2", "nonLM" = "#2CA02C")) +
  labs(title = "DAS28 delta by response group",
       x = NULL, y = "DAS28 delta", fill = "Group", colour = "Pathotype") +
  theme_bw(base_size = 11)

ggsave(file.path(out_dir, "02_DAS28_delta_violin.pdf"),
       p_violin, width = 6, height = 5)
cat("Saved: 02_DAS28_delta_violin\n")

# ── 7. Merge group labels back into long data ─────────────────
df_lmm <- df %>%
  left_join(patient_groups %>% select(participant_id, delta_group, DAS28_delta),
            by = "participant_id") %>%
  filter(!is.na(delta_group))

cat("\nPatients retained for LMM:", n_distinct(df_lmm$participant_id), "\n")
cat("Proteins (Assay):", n_distinct(df_lmm$Assay), "\n")

# ── 8. LMM per protein: NPX ~ time * delta_group + (1|participant_id)
#       Key coefficient: time_num:delta_groupHigh_delta
#       = do High_delta patients change MORE from pre to post?
# ─────────────────────────────────────────────────────────────

proteins <- unique(df_lmm$Assay)
cat("Running LMM on", length(proteins), "proteins...\n")

run_lmm <- function(prot) {
  d <- df_lmm %>% filter(Assay == prot)
  # need at least 2 patients per group and both timepoints
  if (n_distinct(d$participant_id) < 4) return(NULL)
  tryCatch({
    m <- lmer(NPX ~ time_num * delta_group + (1 | participant_id),
              data = d, REML = FALSE)
    tidy(m, effects = "fixed") %>%
      mutate(Assay = prot)
  }, error = function(e) NULL)
}

lmm_results <- map_dfr(proteins, run_lmm)

# Extract the interaction term
interaction_results <- lmm_results %>%
  filter(str_detect(term, "time_num:delta_group")) %>%
  select(Assay, estimate, std.error, statistic, p.value) %>%
  mutate(
    FDR      = p.adjust(p.value, method = "BH"),
    neg_log10_FDR = -log10(FDR),
    sig      = case_when(
      FDR < 0.01 ~ "FDR<0.01",
      FDR < 0.05 ~ "FDR<0.05",
      FDR < 0.20 ~ "FDR<0.20",
      TRUE       ~ "ns"
    ),
    sig = factor(sig, levels = c("FDR<0.01", "FDR<0.05", "FDR<0.20", "ns"))
  ) %>%
  arrange(FDR)

# Also extract main time effect (change pre→post ignoring group)
time_results <- lmm_results %>%
  filter(term == "time_num") %>%
  select(Assay, estimate, std.error, statistic, p.value) %>%
  mutate(FDR = p.adjust(p.value, method = "BH")) %>%
  arrange(FDR)

# Save tables
write_csv(interaction_results,
          file.path(out_dir, "LMM_interaction_time_x_deltaGroup.csv"))
write_csv(time_results,
          file.path(out_dir, "LMM_main_effect_time.csv"))
cat("Saved LMM result tables\n")

# ── 9. Plot 3: Volcano — interaction term ────────────────────
top_label <- interaction_results %>%
  filter(FDR < 0.20) %>%
  slice_max(abs(estimate), n = 30)

# If nothing reaches FDR<0.20, label top 20 by p-value
if (nrow(top_label) == 0) {
  top_label <- interaction_results %>% slice_min(p.value, n = 20)
}

p_volcano <- ggplot(interaction_results,
                    aes(x = estimate, y = neg_log10_FDR,
                        colour = sig, size = sig)) +
  geom_point(alpha = 0.7) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed",
             colour = "grey40") +
  geom_hline(yintercept = -log10(0.20), linetype = "dotted",
             colour = "grey60") +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_text_repel(data = top_label,
                  aes(label = Assay),
                  size = 2.8, max.overlaps = 30,
                  segment.colour = "grey50") +
  scale_colour_manual(values = c("FDR<0.01" = "#D62728",
                                  "FDR<0.05" = "#FF7F0E",
                                  "FDR<0.20" = "#BCBD22",
                                  "ns"        = "grey70")) +
  scale_size_manual(values = c("FDR<0.01" = 3.5,
                                "FDR<0.05" = 2.8,
                                "FDR<0.20" = 2.2,
                                "ns"        = 1.5)) +
  labs(
    title = "LMM: Interaction (time × delta group)",
    subtitle = "Positive estimate = High_delta rises MORE over time",
    x     = "Interaction β (High_delta × time)",
    y     = "-log10(FDR)",
    colour = "Significance", size = "Significance"
  ) +
  theme_bw(base_size = 11)

ggsave(file.path(out_dir, "03_volcano_interaction.pdf"),
       p_volcano, width = 8, height = 6)
ggsave(file.path(out_dir, "03_volcano_interaction.png"),
       p_volcano, width = 8, height = 6, dpi = 150)
cat("Saved: 03_volcano_interaction\n")

# ── 10. Plot 4: Spaghetti plots for top proteins ───────────────
top_proteins <- interaction_results %>%
  slice_min(FDR, n = 12) %>%
  pull(Assay)

df_top <- df_lmm %>% filter(Assay %in% top_proteins)

# summary means per group × time
df_top_summ <- df_top %>%
  group_by(Assay, delta_group, timepoint) %>%
  summarise(mean_NPX = mean(NPX, na.rm = TRUE), .groups = "drop")

p_spag <- ggplot(df_top, aes(x = timepoint, y = NPX,
                               group = participant_id,
                               colour = delta_group)) +
  geom_line(alpha = 0.4, linewidth = 0.5) +
  geom_point(alpha = 0.5, size = 1.2) +
  geom_line(data = df_top_summ,
            aes(x = timepoint, y = mean_NPX,
                group = delta_group, colour = delta_group),
            linewidth = 1.4, inherit.aes = FALSE) +
  geom_point(data = df_top_summ,
             aes(x = timepoint, y = mean_NPX, colour = delta_group),
             size = 3, shape = 18, inherit.aes = FALSE) +
  facet_wrap(~Assay, scales = "free_y", ncol = 4) +
  scale_colour_manual(values = c("High_delta" = "#D62728",
                                  "Low_delta"  = "#1F77B4")) +
  labs(title = "Top proteins: NPX over time by delta group",
       x = NULL, y = "NPX", colour = "Group") +
  theme_bw(base_size = 10) +
  theme(strip.text = element_text(face = "bold"))

ggsave(file.path(out_dir, "04_spaghetti_top_proteins.pdf"),
       p_spag, width = 13, height = 10)
ggsave(file.path(out_dir, "04_spaghetti_top_proteins.png"),
       p_spag, width = 13, height = 10, dpi = 150)
cat("Saved: 04_spaghetti_top_proteins\n")

# ── 11. Plot 5: Heatmap — delta NPX for significant proteins ──
# Compute per-patient delta NPX (post - pre) for each protein
npx_wide <- df_lmm %>%
  select(participant_id, delta_group, pathotype2, Assay, timepoint, NPX) %>%
  pivot_wider(names_from = timepoint, values_from = NPX,
              values_fn = mean) %>%
  mutate(delta_NPX = post - pre) %>%
  filter(!is.na(delta_NPX))

# Focus on proteins with FDR < 0.20 (or top 40 if fewer)
sig_proteins <- interaction_results %>%
  filter(FDR < 0.20) %>%
  pull(Assay)
if (length(sig_proteins) < 5) {
  sig_proteins <- interaction_results %>% slice_min(FDR, n = 40) %>% pull(Assay)
}

heatmap_mat <- npx_wide %>%
  filter(Assay %in% sig_proteins) %>%
  select(participant_id, Assay, delta_NPX) %>%
  pivot_wider(names_from = Assay, values_from = delta_NPX) %>%
  column_to_rownames("participant_id") %>%
  as.matrix()

# Annotation
annot_row <- patient_groups %>%
  filter(participant_id %in% rownames(heatmap_mat)) %>%
  select(participant_id, delta_group) %>%
  column_to_rownames("participant_id")

annot_colors <- list(
  delta_group = c("High_delta" = "#D62728", "Low_delta" = "#1F77B4")
)

# Clamp extreme values for colour scale
mat_clamped <- pmin(pmax(heatmap_mat, -3), 3)

pdf(file.path(out_dir, "05_heatmap_delta_NPX.pdf"), width = 14, height = 8)
pheatmap(
  t(mat_clamped),
  annotation_col    = annot_row,
  annotation_colors = annot_colors,
  clustering_method = "ward.D2",
  color             = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks            = seq(-3, 3, length.out = 101),
  fontsize_row      = 7,
  fontsize_col      = 8,
  main              = "Δ NPX (post − pre) for top proteins",
  show_colnames     = TRUE
)
dev.off()
cat("Saved: 05_heatmap_delta_NPX\n")

# ── 12. Plot 6: Grouped bar — patient counts per group × pathotype
p_bar <- patient_groups %>%
  count(delta_group, pathotype2) %>%
  ggplot(aes(x = delta_group, y = n, fill = pathotype2)) +
  geom_col(position = "dodge", colour = "grey30") +
  geom_text(aes(label = n), position = position_dodge(0.9),
            vjust = -0.4, size = 4) +
  scale_fill_manual(values = c("LM" = "#E377C2", "nonLM" = "#2CA02C")) +
  labs(title = "Patient counts per delta group × pathotype",
       x = NULL, y = "n patients", fill = "Pathotype") +
  theme_bw(base_size = 11)

ggsave(file.path(out_dir, "06_group_counts.pdf"),
       p_bar, width = 5, height = 4)
cat("Saved: 06_group_counts\n")

# ── 13. Summary print ─────────────────────────────────────────
cat("\n========== SUMMARY ==========\n")
cat("Total patients:", n_distinct(df_lmm$participant_id), "\n")
cat("\nGroup sizes (median split):\n")
print(table(patient_groups$delta_group))
cat("\nPathotype × group cross-tab:\n")
print(table(patient_groups$pathotype2, patient_groups$delta_group))
cat("\nProteins tested:", nrow(interaction_results), "\n")
cat("FDR < 0.05 (interaction):", sum(interaction_results$FDR < 0.05), "\n")
cat("FDR < 0.20 (interaction):", sum(interaction_results$FDR < 0.20), "\n")
cat("\nTop 10 proteins (interaction term, sorted by FDR):\n")
print(head(interaction_results %>%
             select(Assay, estimate, p.value, FDR), 10))

cat("\nAll outputs saved to:", out_dir, "\n")
cat("Done.\n")



# add more graph
# ── Plot 3: Volcano — nominal p-value ─────────────────────────
interaction_results <- interaction_results %>%
  mutate(
    neg_log10_P = -log10(p.value),
    sig = case_when(
      p.value < 0.001 ~ "p<0.001",
      p.value < 0.01  ~ "p<0.01",
      p.value < 0.05  ~ "p<0.05",
      TRUE            ~ "ns"
    ),
    sig = factor(sig, levels = c("p<0.001", "p<0.01", "p<0.05", "ns"))
  )

top_label <- interaction_results %>%
  filter(p.value < 0.05) %>%
  slice_max(abs(estimate), n = 30)

if (nrow(top_label) == 0) {
  top_label <- interaction_results %>% slice_min(p.value, n = 20)
}

p_volcano <- ggplot(interaction_results,
                    aes(x = estimate, y = neg_log10_P,
                        colour = sig, size = sig)) +
  geom_point(alpha = 0.7) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed",
             colour = "grey40") +
  geom_hline(yintercept = -log10(0.01), linetype = "dotted",
             colour = "grey60") +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_text_repel(data = top_label,
                  aes(label = Assay),
                  size = 2.8, max.overlaps = 40,
                  segment.colour = "grey50") +
  scale_colour_manual(values = c("p<0.001" = "#D62728",
                                 "p<0.01"  = "#FF7F0E",
                                 "p<0.05"  = "#BCBD22",
                                 "ns"       = "grey70")) +
  scale_size_manual(values = c("p<0.001" = 3.5,
                               "p<0.01"  = 2.8,
                               "p<0.05"  = 2.2,
                               "ns"       = 1.5)) +
  labs(
    title    = "LMM: Interaction (time × delta group)",
    subtitle = "Negative β = protein falls more in High_delta (good responders)\nPositive β = protein rises more in High_delta",
    x        = "Interaction β (High_delta × time)",
    y        = "-log10(nominal p-value)",
    colour   = NULL, size = NULL
  ) +
  theme_bw(base_size = 11)

ggsave(file.path(out_dir, "03_volcano_interaction.pdf"),
       p_volcano, width = 8, height = 6)
ggsave(file.path(out_dir, "03_volcano_interaction.png"),
       p_volcano, width = 8, height = 6, dpi = 150)



## more
# ── Immune/inflammation genes to always label ─────────────────
immune_inflam_genes <- c(
  # Interleukins & receptors
  "IL5", "IL6", "IL7", "IL10", "IL11", "IL11RA", "IL5RA", "IL18R1",
  "IL17D", "IL17RE", "IL2RA", "IL10RB",
  # TNF superfamily
  "TNFRSF1A", "TNFRSF1B", "TNFRSF19", "TNFSF13", "TNFAIP6",
  # Interferons
  "IFIH1", "IFNL1", "IFNL4",
  # Complement
  "C4BPB", "C4B", "C1RL", "C1S", "CFB", "CFHR2", "CFHR4", "FCN1", "FCN2",
  # Myeloid / macrophage
  "MRC1", "VSIG4", "CSF1", "LILRA2", "LILRA5", "LILRA6", "PILRB", "PILRA",
  "MCEMP1", "CLEC6A", "SIGLEC10", "SIGLEC5", "OSCAR", "FOLR2",
  # T cell
  "CD2", "CD8A", "IL2RA", "BATF", "GIMAP2",
  # B cell / plasma
  "MS4A1", "FCRL6",
  # MMPs & tissue remodelling
  "MMP1", "MMP3", "MMP9", "MMP10", "ADAMTS1", "ADAMTSL2", "ADAMTS8",
  # Cytokines / growth factors
  "CSF2", "HGF", "VEGFA", "FGF2", "GRN", "GAS6", "LRG1",
  # Acute phase / inflammation
  "LBP", "APCS", "ORM1", "LCP1", "SPN",
  # Checkpoint / immune regulation  
  "CD274", "CTSL", "BST2", "CD300A", "ACP5",
  # Other notable inflammation
  "CASP4", "CXCL1", "PLA2G2A", "TYMP", "FURIN", "LGMN",
  "MICA_MICB", "CST7", "GAS6", "SELE", "PLAUR", "IRF2BP2",
  "MAFB", "UBASH3A", "FCN1"
)

# Label: immune/inflam genes + top hits by p-value regardless
top_by_p     <- interaction_results %>% slice_min(p.value, n = 25)
immune_hits  <- interaction_results %>% filter(Assay %in% immune_inflam_genes)
top_label    <- bind_rows(top_by_p, immune_hits) %>% distinct(Assay, .keep_all = TRUE)

p_volcano <- ggplot(interaction_results,
                    aes(x = estimate, y = neg_log10_P,
                        colour = sig, size = sig)) +
  geom_point(alpha = 0.7) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -log10(0.01), linetype = "dotted", colour = "grey60") +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_text_repel(
    data           = top_label,
    aes(label      = Assay),
    size           = 2.5,
    max.overlaps   = 80,
    segment.colour = "grey50",
    segment.size   = 0.3,
    box.padding    = 0.5,
    point.padding  = 0.4,      # <-- pushes label away from the dot itself
    force          = 3,
    force_pull     = 0.5,      # <-- reduces attraction back to point
    min.segment.length = 0.2   # <-- draws connector line even for short distances
  )+
  scale_colour_manual(values = c("p<0.001" = "#D62728",
                                 "p<0.01"  = "#FF7F0E",
                                 "p<0.05"  = "#BCBD22",
                                 "ns"       = "grey70")) +
  scale_size_manual(values = c("p<0.001" = 3.5,
                               "p<0.01"  = 2.8,
                               "p<0.05"  = 2.2,
                               "ns"       = 1.5)) +
  labs(
    title    = "LMM: Interaction (time × delta group)",
    subtitle = "Negative β = protein falls more in High_delta (good responders) | Positive β = rises more",
    x        = "Interaction β (High_delta × time)",
    y        = "-log10(nominal p-value)",
    colour   = NULL, size = NULL
  ) +
  theme_bw(base_size = 11)
ggsave(file.path(out_dir, "04_volcano_interaction.pdf"),
       p_volcano, width = 8, height = 6)
ggsave(file.path(out_dir, "04_volcano_interaction.png"),
       p_volcano, width = 8, height = 6, dpi = 150)


### more and more
# 1. Add direction column
interaction_results <- interaction_results %>%
  mutate(
    neg_log10_P = -log10(p.value),
    direction = case_when(
      estimate < 0 & p.value < 0.05 ~ "Decrease in good responders",
      estimate > 0 & p.value < 0.05 ~ "Increase in good responders",
      TRUE                           ~ "ns"
    ),
    direction = factor(direction, levels = c("Decrease in good responders",
                                             "Increase in good responders", "ns"))
  )

# 2. Immune/inflammation genes to always label
immune_inflam_genes <- c(
  # Interleukins & receptors
  "IL5", "IL6", "IL7", "IL10", "IL11", "IL11RA", "IL5RA", "IL18R1",
  "IL17D", "IL17RE", "IL2RA", "IL10RB",
  # TNF superfamily
  "TNFRSF1A", "TNFRSF1B", "TNFRSF19", "TNFSF13", "TNFAIP6",
  # Interferons
  "IFIH1", "IFNL1", "IFNL4",
  # Complement
  "C4BPB", "C4B", "C1RL", "C1S", "CFB", "CFHR2", "CFHR4", "FCN1", "FCN2",
  # Myeloid / macrophage
  "MRC1", "VSIG4", "CSF1", "LILRA2", "LILRA5", "LILRA6", "PILRB", "PILRA",
  "MCEMP1", "CLEC6A", "SIGLEC10", "SIGLEC5", "OSCAR", "FOLR2",
  # T cell
  "CD2", "CD8A", "IL2RA", "BATF", "GIMAP2",
  # B cell / plasma
  "MS4A1", "FCRL6",
  # MMPs & tissue remodelling
  "MMP1", "MMP3", "MMP9", "MMP10", "ADAMTS1", "ADAMTSL2", "ADAMTS8",
  # Cytokines / growth factors
  "CSF2", "HGF", "VEGFA", "FGF2", "GRN", "GAS6", "LRG1",
  # Acute phase / inflammation
  "LBP", "APCS", "ORM1", "LCP1", "SPN",
  # Checkpoint / immune regulation
  "CD274", "CTSL", "BST2", "CD300A", "ACP5",
  # Other notable inflammation
  "CASP4", "CXCL1", "PLA2G2A", "TYMP", "FURIN", "LGMN",
  "MICA_MICB", "CST7", "SELE", "PLAUR", "IRF2BP2", "MAFB", "UBASH3A",
  # Positive-direction immune/RA-relevant hits
  "CSF2", "FGF2", "CD2", "MCEMP1", "ADAMTS8", "TNFRSF19",
  "IL17D", "BGLAP", "ITGA6", "ITGA11", "COL1A1", "FAP",
  "S100A13", "TMED10", "PARM1", "KRT17", "DTL", "BCL7A", "BCL7B"
)

# 3. Build label set
top_by_p      <- interaction_results %>% slice_min(p.value, n = 15)
immune_hits   <- interaction_results %>% filter(Assay %in% immune_inflam_genes)
positive_hits <- interaction_results %>%
  filter(estimate > 0, p.value < 0.05, Assay %in% immune_inflam_genes)

top_label_dir <- bind_rows(top_by_p, immune_hits, positive_hits) %>%
  distinct(Assay, .keep_all = TRUE) %>%
  filter(p.value < 0.05)

# 4. Plot
p_volcano2 <- ggplot(interaction_results,
                     aes(x = estimate, y = neg_log10_P,
                         colour = direction, size = direction)) +
  geom_point(alpha = 0.7) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -log10(0.01), linetype = "dotted", colour = "grey60") +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_text_repel(
    data               = top_label_dir,
    aes(label          = Assay, colour = direction, size = NULL),
    size               = 2.5,
    max.overlaps       = 100,
    segment.size       = 0.3,
    box.padding        = 0.5,
    point.padding      = 0.4,
    force              = 3,
    force_pull         = 0.5,
    min.segment.length = 0.2
  ) +
  scale_colour_manual(values = c(
    "Decrease in good responders" = "#1F77B4",
    "Increase in good responders" = "#D62728",
    "ns"                          = "grey80"
  )) +
  scale_size_manual(values = c(
    "Decrease in good responders" = 2.5,
    "Increase in good responders" = 2.5,
    "ns"                          = 1.2
  )) +
  labs(
    title    = "LMM: Interaction (time × delta group)",
    subtitle = "Coloured by direction in good responders (p<0.05 only labelled)",
    x        = "Interaction β (High_delta × time)",
    y        = "-log10(nominal p-value)",
    colour   = NULL, size = NULL
  ) +
  theme_bw(base_size = 11)

# 5. Save
ggsave(file.path(out_dir, "04b_volcano_direction.pdf"),
       p_volcano2, width = 10, height = 6)
ggsave(file.path(out_dir, "04b_volcano_direction.png"),
       p_volcano2, width = 10, height = 6, dpi = 150)
cat("Saved: 04b_volcano_direction\n")



# make spahgetti plot
# ── Spaghetti plots: one per significant gene, exported to subfolder ───────────

# 1. Create output subfolder
spag_dir <- file.path(out_dir, "spaghetti_plots")
dir.create(spag_dir, showWarnings = FALSE)

# 2. Genes to plot — all p<0.05 from interaction results
sig_genes <- interaction_results %>%
  filter(p.value < 0.05) %>%
  arrange(p.value) %>%
  pull(Assay)

cat("Generating spaghetti plots for", length(sig_genes), "genes...\n")

# 3. Summary means per gene × group × timepoint (precompute once)
df_summ_all <- df_lmm %>%
  filter(Assay %in% sig_genes) %>%
  group_by(Assay, delta_group, timepoint) %>%
  summarise(mean_NPX = mean(NPX, na.rm = TRUE), .groups = "drop")

# 4. Loop and save one PDF per gene
for (gene in sig_genes) {
  
  df_gene   <- df_lmm  %>% filter(Assay == gene)
  df_summ_g <- df_summ_all %>% filter(Assay == gene)
  
  # pull stats for subtitle
  stats <- interaction_results %>% filter(Assay == gene)
  subtitle_txt <- sprintf(
    "Interaction β = %.3f  |  p = %.4f  |  FDR = %.4f",
    stats$estimate, stats$p.value, stats$FDR
  )
  
  p <- ggplot(df_gene, aes(x = timepoint, y = NPX,
                           group = participant_id,
                           colour = delta_group)) +
    # individual lines
    geom_line(alpha = 0.4, linewidth = 0.6) +
    geom_point(alpha = 0.5, size = 1.8) +
    # group mean lines (bold)
    geom_line(data  = df_summ_g,
              aes(x = timepoint, y = mean_NPX,
                  group = delta_group, colour = delta_group),
              linewidth = 1.6, inherit.aes = FALSE) +
    geom_point(data  = df_summ_g,
               aes(x = timepoint, y = mean_NPX, colour = delta_group),
               size = 4, shape = 18, inherit.aes = FALSE) +
    scale_colour_manual(
      values = c("High_delta" = "#D62728", "Low_delta" = "#1F77B4"),
      labels = c("High_delta" = "Good responders", "Low_delta" = "Poor responders")
    ) +
    scale_x_discrete(expand = c(0.2, 0.2)) +
    labs(
      title    = gene,
      subtitle = subtitle_txt,
      x        = NULL,
      y        = "NPX (log2)",
      colour   = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title    = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 9, colour = "grey40"),
      legend.position = "bottom"
    )
  
  ggsave(
    filename = file.path(spag_dir, paste0(gene, ".pdf")),
    plot     = p,
    width    = 5,
    height   = 4.5
  )
}

cat("Done. Plots saved to:", spag_dir, "\n")
cat("Total PDFs:", length(sig_genes), "\n")

### Let's focus on bad responders
# ══════════════════════════════════════════════════════════════
# BAD RESPONDERS ANALYSIS
# Main time effect = pre→post change in Low_delta (poor responders)
# ══════════════════════════════════════════════════════════════

# ── 1. Extract main time effect (= poor responder trajectory) ─
time_results <- lmm_results %>%
  filter(term == "time_num") %>%
  select(Assay, estimate, std.error, statistic, p.value) %>%
  mutate(
    FDR         = p.adjust(p.value, method = "BH"),
    neg_log10_P = -log10(p.value),
    sig = case_when(
      p.value < 0.001 ~ "p<0.001",
      p.value < 0.01  ~ "p<0.01",
      p.value < 0.05  ~ "p<0.05",
      TRUE            ~ "ns"
    ),
    sig = factor(sig, levels = c("p<0.001", "p<0.01", "p<0.05", "ns")),
    direction = case_when(
      estimate < 0 & p.value < 0.05 ~ "Decrease in poor responders",
      estimate > 0 & p.value < 0.05 ~ "Increase in poor responders",
      TRUE                           ~ "ns"
    ),
    direction = factor(direction, levels = c("Decrease in poor responders",
                                             "Increase in poor responders", "ns"))
  ) %>%
  arrange(p.value)

write_csv(time_results, file.path(out_dir, "LMM_main_effect_time_poorResponders.csv"))
cat("Saved: LMM_main_effect_time_poorResponders.csv\n")

# ── 2. Label set ───────────────────────────────────────────────
top_by_p_bad      <- time_results %>% slice_min(p.value, n = 15)
immune_hits_bad   <- time_results %>% filter(Assay %in% immune_inflam_genes)
positive_hits_bad <- time_results %>%
  filter(estimate > 0, p.value < 0.05, Assay %in% immune_inflam_genes)

top_label_bad <- bind_rows(top_by_p_bad, immune_hits_bad, positive_hits_bad) %>%
  distinct(Assay, .keep_all = TRUE) %>%
  filter(p.value < 0.05)

# ── 3. Volcano — p-value colour (same style as good responder v1) ─
p_volcano_bad <- ggplot(time_results,
                        aes(x = estimate, y = neg_log10_P,
                            colour = sig, size = sig)) +
  geom_point(alpha = 0.7) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -log10(0.01), linetype = "dotted", colour = "grey60") +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_text_repel(
    data               = top_label_bad,
    aes(label          = Assay),
    size               = 2.5,
    max.overlaps       = 80,
    segment.colour     = "grey50",
    segment.size       = 0.3,
    box.padding        = 0.5,
    point.padding      = 0.4,
    force              = 3,
    force_pull         = 0.5,
    min.segment.length = 0.2
  ) +
  scale_colour_manual(values = c("p<0.001" = "#D62728",
                                 "p<0.01"  = "#FF7F0E",
                                 "p<0.05"  = "#BCBD22",
                                 "ns"       = "grey70")) +
  scale_size_manual(values = c("p<0.001" = 3.5,
                               "p<0.01"  = 2.8,
                               "p<0.05"  = 2.2,
                               "ns"       = 1.5)) +
  labs(
    title    = "LMM: Main time effect (poor responders)",
    subtitle = "Negative β = protein falls pre→post in poor responders | Positive β = rises",
    x        = "Time β (pre→post in Low_delta)",
    y        = "-log10(nominal p-value)",
    colour   = NULL, size = NULL
  ) +
  theme_bw(base_size = 11)

ggsave(file.path(out_dir, "05_volcano_bad_responders_pval.pdf"),
       p_volcano_bad, width = 8, height = 6)
ggsave(file.path(out_dir, "05_volcano_bad_responders_pval.png"),
       p_volcano_bad, width = 8, height = 6, dpi = 150)
cat("Saved: 05_volcano_bad_responders_pval\n")

# ── 4. Volcano — direction colour (same style as good responder v2) ─
p_volcano_bad2 <- ggplot(time_results,
                         aes(x = estimate, y = neg_log10_P,
                             colour = direction, size = direction)) +
  geom_point(alpha = 0.7) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -log10(0.01), linetype = "dotted", colour = "grey60") +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_text_repel(
    data               = top_label_bad,
    aes(label          = Assay, colour = direction, size = NULL),
    size               = 2.5,
    max.overlaps       = 100,
    segment.size       = 0.3,
    box.padding        = 0.5,
    point.padding      = 0.4,
    force              = 3,
    force_pull         = 0.5,
    min.segment.length = 0.2
  ) +
  scale_colour_manual(values = c(
    "Decrease in poor responders" = "#1F77B4",
    "Increase in poor responders" = "#D62728",
    "ns"                          = "grey80"
  )) +
  scale_size_manual(values = c(
    "Decrease in poor responders" = 2.5,
    "Increase in poor responders" = 2.5,
    "ns"                          = 1.2
  )) +
  labs(
    title    = "LMM: Main time effect (poor responders)",
    subtitle = "Coloured by direction in poor responders (p<0.05 only labelled)",
    x        = "Time β (pre→post in Low_delta)",
    y        = "-log10(nominal p-value)",
    colour   = NULL, size = NULL
  ) +
  theme_bw(base_size = 11)

ggsave(file.path(out_dir, "05b_volcano_bad_responders_direction.pdf"),
       p_volcano_bad2, width = 10, height = 6)
ggsave(file.path(out_dir, "05b_volcano_bad_responders_direction.png"),
       p_volcano_bad2, width = 10, height = 6, dpi = 150)
cat("Saved: 05b_volcano_bad_responders_direction\n")

# ── 5. Spaghetti plots for top bad-responder proteins ─────────
spag_bad_dir <- file.path(out_dir, "spaghetti_plots_bad_responders")
dir.create(spag_bad_dir, showWarnings = FALSE)

sig_genes_bad <- time_results %>%
  filter(p.value < 0.05) %>%
  arrange(p.value) %>%
  pull(Assay)

cat("Generating spaghetti plots for", length(sig_genes_bad), "bad-responder genes...\n")

df_summ_bad <- df_lmm %>%
  filter(Assay %in% sig_genes_bad) %>%
  group_by(Assay, delta_group, timepoint) %>%
  summarise(mean_NPX = mean(NPX, na.rm = TRUE), .groups = "drop")

for (gene in sig_genes_bad) {
  
  df_gene   <- df_lmm       %>% filter(Assay == gene)
  df_summ_g <- df_summ_bad  %>% filter(Assay == gene)
  
  stats <- time_results %>% filter(Assay == gene)
  subtitle_txt <- sprintf(
    "Time β (poor responders) = %.3f  |  p = %.4f  |  FDR = %.4f",
    stats$estimate, stats$p.value, stats$FDR
  )
  
  p <- ggplot(df_gene, aes(x = timepoint, y = NPX,
                           group = participant_id,
                           colour = delta_group)) +
    geom_line(alpha = 0.4, linewidth = 0.6) +
    geom_point(alpha = 0.5, size = 1.8) +
    geom_line(data  = df_summ_g,
              aes(x = timepoint, y = mean_NPX,
                  group = delta_group, colour = delta_group),
              linewidth = 1.6, inherit.aes = FALSE) +
    geom_point(data  = df_summ_g,
               aes(x = timepoint, y = mean_NPX, colour = delta_group),
               size = 4, shape = 18, inherit.aes = FALSE) +
    scale_colour_manual(
      values = c("High_delta" = "#D62728", "Low_delta" = "#1F77B4"),
      labels = c("High_delta" = "Good responders", "Low_delta" = "Poor responders")
    ) +
    scale_x_discrete(expand = c(0.2, 0.2)) +
    labs(
      title    = gene,
      subtitle = subtitle_txt,
      x        = NULL,
      y        = "NPX (log2)",
      colour   = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title      = element_text(face = "bold", size = 14),
      plot.subtitle   = element_text(size = 9, colour = "grey40"),
      legend.position = "bottom"
    )
  
  ggsave(
    filename = file.path(spag_bad_dir, paste0(gene, ".pdf")),
    plot     = p,
    width    = 5,
    height   = 4.5
  )
}

cat("Done. Bad responder spaghetti plots saved to:", spag_bad_dir, "\n")
cat("Total PDFs:", length(sig_genes_bad), "\n")

# ── 6. Summary ────────────────────────────────────────────────
cat("\n========== BAD RESPONDER SUMMARY ==========\n")
cat("Proteins tested:", nrow(time_results), "\n")
cat("p<0.05 (time effect):", sum(time_results$p.value < 0.05), "\n")
cat("  Decrease in poor responders:", sum(time_results$direction == "Decrease in poor responders"), "\n")
cat("  Increase in poor responders:", sum(time_results$direction == "Increase in poor responders"), "\n")
cat("\nTop 10 proteins (poor responders, sorted by p-value):\n")
print(head(time_results %>% select(Assay, estimate, p.value, FDR, direction), 10))



##### let's separate LM and nonLM
# ══════════════════════════════════════════════════════════════
# PATHOTYPE-STRATIFIED LMM + VENN DIAGRAMS
# ══════════════════════════════════════════════════════════════

library(ggVennDiagram)  # install.packages("ggVennDiagram") if needed

# ── 1. Split data by pathotype ────────────────────────────────
df_LM    <- df_lmm %>% filter(pathotype2 == "LM")
df_nonLM <- df_lmm %>% filter(pathotype2 == "nonLM")

cat("LM patients:   ", n_distinct(df_LM$participant_id), "\n")
cat("nonLM patients:", n_distinct(df_nonLM$participant_id), "\n")

# ── 2. LMM function (reuse same model) ───────────────────────
run_lmm_strat <- function(df) {
  proteins <- unique(df$Assay)
  map_dfr(proteins, function(prot) {
    d <- df %>% filter(Assay == prot)
    if (n_distinct(d$participant_id) < 4) return(NULL)
    tryCatch({
      m <- lmer(NPX ~ time_num * delta_group + (1 | participant_id),
                data = d, REML = FALSE)
      tidy(m, effects = "fixed") %>% mutate(Assay = prot)
    }, error = function(e) NULL)
  })
}

cat("Running LMM for LM...\n")
lmm_LM    <- run_lmm_strat(df_LM)

cat("Running LMM for nonLM...\n")
lmm_nonLM <- run_lmm_strat(df_nonLM)

# ── 3. Extract interaction term per pathotype ─────────────────
extract_interaction <- function(lmm_res, label) {
  lmm_res %>%
    filter(str_detect(term, "time_num:delta_group")) %>%
    select(Assay, estimate, std.error, statistic, p.value) %>%
    mutate(
      FDR       = p.adjust(p.value, method = "BH"),
      pathotype = label,
      neg_log10_P = -log10(p.value),
      direction = case_when(
        estimate < 0 & p.value < 0.05 ~ "Decrease in good responders",
        estimate > 0 & p.value < 0.05 ~ "Increase in good responders",
        estimate < 0 & p.value >= 0.05 ~ "ns_negative",
        estimate > 0 & p.value >= 0.05 ~ "ns_positive",
        TRUE ~ "ns"
      )
    ) %>%
    arrange(p.value)
}

int_LM    <- extract_interaction(lmm_LM,    "LM")
int_nonLM <- extract_interaction(lmm_nonLM, "nonLM")

# Save tables
write_csv(int_LM,    file.path(out_dir, "LMM_interaction_LM.csv"))
write_csv(int_nonLM, file.path(out_dir, "LMM_interaction_nonLM.csv"))
cat("Saved stratified LMM tables\n")

# ── 4. Volcano plots per pathotype ────────────────────────────
make_volcano_strat <- function(int_res, pathotype_label, colour_title) {
  
  int_res <- int_res %>%
    mutate(direction_plot = case_when(
      estimate < 0 & p.value < 0.05 ~ "Decrease in good responders",
      estimate > 0 & p.value < 0.05 ~ "Increase in good responders",
      TRUE                           ~ "ns"
    ),
    direction_plot = factor(direction_plot,
                            levels = c("Decrease in good responders",
                                       "Increase in good responders", "ns")))
  
  top_by_p      <- int_res %>% slice_min(p.value, n = 15)
  immune_hits   <- int_res %>% filter(Assay %in% immune_inflam_genes)
  positive_hits <- int_res %>%
    filter(estimate > 0, p.value < 0.05, Assay %in% immune_inflam_genes)
  top_lab <- bind_rows(top_by_p, immune_hits, positive_hits) %>%
    distinct(Assay, .keep_all = TRUE) %>%
    filter(p.value < 0.05)
  
  ggplot(int_res, aes(x = estimate, y = neg_log10_P,
                      colour = direction_plot, size = direction_plot)) +
    geom_point(alpha = 0.7) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(0.01), linetype = "dotted", colour = "grey60") +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_text_repel(
      data               = top_lab,
      aes(label          = Assay, colour = direction_plot, size = NULL),
      size               = 2.5,
      max.overlaps       = 100,
      segment.size       = 0.3,
      box.padding        = 0.5,
      point.padding      = 0.4,
      force              = 3,
      force_pull         = 0.5,
      min.segment.length = 0.2
    ) +
    scale_colour_manual(values = c(
      "Decrease in good responders" = "#1F77B4",
      "Increase in good responders" = "#D62728",
      "ns"                          = "grey80"
    )) +
    scale_size_manual(values = c(
      "Decrease in good responders" = 2.5,
      "Increase in good responders" = 2.5,
      "ns"                          = 1.2
    )) +
    labs(
      title    = paste0("LMM Interaction — ", pathotype_label, " only"),
      subtitle = "Coloured by direction in good responders (p<0.05 only labelled)",
      x        = "Interaction β (High_delta × time)",
      y        = "-log10(nominal p-value)",
      colour   = NULL, size = NULL
    ) +
    theme_bw(base_size = 11)
}

p_volc_LM    <- make_volcano_strat(int_LM,    "LM",    "LM")
p_volc_nonLM <- make_volcano_strat(int_nonLM, "nonLM", "nonLM")

ggsave(file.path(out_dir, "05_volcano_LM.pdf"),
       p_volc_LM,    width = 10, height = 6)
ggsave(file.path(out_dir, "05_volcano_LM.png"),
       p_volc_LM,    width = 10, height = 6, dpi = 150)
ggsave(file.path(out_dir, "06_volcano_nonLM.pdf"),
       p_volc_nonLM, width = 10, height = 6)
ggsave(file.path(out_dir, "06_volcano_nonLM.png"),
       p_volc_nonLM, width = 10, height = 6, dpi = 150)
cat("Saved stratified volcano plots\n")

# ── 5. Define gene sets for Venn ──────────────────────────────
# From COMBINED analysis (all patients)
all_decrease_good <- interaction_results %>%
  filter(estimate < 0, p.value < 0.05) %>% pull(Assay)
all_increase_good <- interaction_results %>%
  filter(estimate > 0, p.value < 0.05) %>% pull(Assay)

# From LM only
LM_decrease_good  <- int_LM %>%
  filter(estimate < 0, p.value < 0.05) %>% pull(Assay)
LM_increase_good  <- int_LM %>%
  filter(estimate > 0, p.value < 0.05) %>% pull(Assay)

# From nonLM only
nonLM_decrease_good <- int_nonLM %>%
  filter(estimate < 0, p.value < 0.05) %>% pull(Assay)
nonLM_increase_good <- int_nonLM %>%
  filter(estimate > 0, p.value < 0.05) %>% pull(Assay)

# Bad responders = low delta: flip the sign interpretation
# For low delta group, the reference in the model is Low_delta
# so main effect of time = trajectory in Low_delta (poor responders)
extract_time_main <- function(lmm_res, label) {
  lmm_res %>%
    filter(term == "time_num") %>%
    select(Assay, estimate, p.value) %>%
    mutate(pathotype = label)
}

time_LM    <- extract_time_main(lmm_LM,    "LM")
time_nonLM <- extract_time_main(lmm_nonLM, "nonLM")
time_all   <- extract_time_main(lmm_results, "all")

# Bad responders (low delta): main time effect = their pre→post change
LM_decrease_bad  <- time_LM    %>% filter(estimate < 0, p.value < 0.05) %>% pull(Assay)
LM_increase_bad  <- time_LM    %>% filter(estimate > 0, p.value < 0.05) %>% pull(Assay)
nonLM_decrease_bad <- time_nonLM %>% filter(estimate < 0, p.value < 0.05) %>% pull(Assay)
nonLM_increase_bad <- time_nonLM %>% filter(estimate > 0, p.value < 0.05) %>% pull(Assay)

# ── 6. Venn diagrams ──────────────────────────────────────────
make_venn <- function(gene_list, title, colours, filename) {
  # remove empty sets
  gene_list <- gene_list[sapply(gene_list, length) > 0]
  p <- ggVennDiagram(
    gene_list,
    label_alpha = 0,
    label       = "count"
  ) +
    scale_fill_gradient(low = "white", high = colours[1]) +
    scale_colour_manual(values = rep(colours[2], length(gene_list))) +
    labs(title = title) +
    theme(
      plot.title   = element_text(face = "bold", hjust = 0.5, size = 13),
      legend.position = "none"
    )
  ggsave(file.path(out_dir, filename), p, width = 8, height = 7)
  cat("Saved:", filename, "\n")
  p
}

# Venn 1: Decrease in good responders — LM vs nonLM vs All
make_venn(
  list("All patients" = all_decrease_good,
       "LM"           = LM_decrease_good,
       "nonLM"        = nonLM_decrease_good),
  title    = "Proteins: Decrease in good responders",
  colours  = c("#1F77B4", "#1F77B4"),
  filename = "07_venn_decrease_good_responders.pdf"
)

# Venn 2: Increase in good responders — LM vs nonLM vs All
make_venn(
  list("All patients" = all_increase_good,
       "LM"           = LM_increase_good,
       "nonLM"        = nonLM_increase_good),
  title    = "Proteins: Increase in good responders",
  colours  = c("#D62728", "#D62728"),
  filename = "08_venn_increase_good_responders.pdf"
)

# Venn 3: LM — decrease good vs increase good vs decrease bad vs increase bad
make_venn(
  list("Decrease\ngood" = LM_decrease_good,
       "Increase\ngood" = LM_increase_good,
       "Decrease\nbad"  = LM_decrease_bad,
       "Increase\nbad"  = LM_increase_bad),
  title    = "LM: All directional protein sets",
  colours  = c("#E377C2", "#E377C2"),
  filename = "09_venn_LM_all_directions.pdf"
)

# Venn 4: nonLM — decrease good vs increase good vs decrease bad vs increase bad
make_venn(
  list("Decrease\ngood" = nonLM_decrease_good,
       "Increase\ngood" = nonLM_increase_good,
       "Decrease\nbad"  = nonLM_decrease_bad,
       "Increase\nbad"  = nonLM_increase_bad),
  title    = "nonLM: All directional protein sets",
  colours  = c("#2CA02C", "#2CA02C"),
  filename = "10_venn_nonLM_all_directions.pdf"
)

# ── 7. Print overlap summaries ────────────────────────────────
cat("\n========== OVERLAP SUMMARIES ==========\n")

cat("\nDecrease in good responders — shared LM & nonLM:\n")
print(intersect(LM_decrease_good, nonLM_decrease_good))

cat("\nIncrease in good responders — shared LM & nonLM:\n")
print(intersect(LM_increase_good, nonLM_increase_good))

cat("\nDecrease good responders — LM unique:\n")
print(setdiff(LM_decrease_good, nonLM_decrease_good))

cat("\nDecrease good responders — nonLM unique:\n")
print(setdiff(nonLM_decrease_good, LM_decrease_good))

# Save full overlap table
overlap_summary <- bind_rows(
  int_LM    %>% select(Assay, estimate, p.value, FDR) %>% mutate(group = "LM"),
  int_nonLM %>% select(Assay, estimate, p.value, FDR) %>% mutate(group = "nonLM")
) %>%
  pivot_wider(names_from = group,
              values_from = c(estimate, p.value, FDR),
              names_sep   = "_") %>%
  mutate(
    sig_LM    = p.value_LM    < 0.05,
    sig_nonLM = p.value_nonLM < 0.05,
    shared    = sig_LM & sig_nonLM,
    direction_LM    = case_when(
      estimate_LM < 0 & sig_LM    ~ "decrease_good",
      estimate_LM > 0 & sig_LM    ~ "increase_good",
      TRUE ~ "ns"),
    direction_nonLM = case_when(
      estimate_nonLM < 0 & sig_nonLM ~ "decrease_good",
      estimate_nonLM > 0 & sig_nonLM ~ "increase_good",
      TRUE ~ "ns")
  ) %>%
  arrange(p.value_LM)

write_csv(overlap_summary, file.path(out_dir, "LMM_LM_vs_nonLM_overlap.csv"))
cat("\nSaved: LMM_LM_vs_nonLM_overlap.csv\n")
cat("Done.\n")


## poor responders for both LM and nonLM
# ══════════════════════════════════════════════════════════════
# PATHOTYPE-STRATIFIED LMM + VENN DIAGRAMS
# Good responders (interaction term) + Poor responders (time main effect)
# ══════════════════════════════════════════════════════════════
library(ggVennDiagram)

# ── 1. Split data by pathotype ────────────────────────────────
df_LM    <- df_lmm %>% filter(pathotype2 == "LM")
df_nonLM <- df_lmm %>% filter(pathotype2 == "nonLM")

cat("LM patients:   ", n_distinct(df_LM$participant_id), "\n")
cat("nonLM patients:", n_distinct(df_nonLM$participant_id), "\n")

# ── 2. LMM per pathotype ──────────────────────────────────────
run_lmm_strat <- function(df) {
  proteins <- unique(df$Assay)
  map_dfr(proteins, function(prot) {
    d <- df %>% filter(Assay == prot)
    if (n_distinct(d$participant_id) < 4) return(NULL)
    tryCatch({
      m <- lmer(NPX ~ time_num * delta_group + (1 | participant_id),
                data = d, REML = FALSE)
      tidy(m, effects = "fixed") %>% mutate(Assay = prot)
    }, error = function(e) NULL)
  })
}

cat("Running LMM for LM...\n")
lmm_LM    <- run_lmm_strat(df_LM)
cat("Running LMM for nonLM...\n")
lmm_nonLM <- run_lmm_strat(df_nonLM)

# ── 3a. Extract interaction term — good responders ────────────
extract_interaction <- function(lmm_res, label) {
  lmm_res %>%
    filter(str_detect(term, "time_num:delta_group")) %>%
    select(Assay, estimate, std.error, statistic, p.value) %>%
    mutate(
      FDR         = p.adjust(p.value, method = "BH"),
      pathotype   = label,
      neg_log10_P = -log10(p.value),
      direction   = case_when(
        estimate < 0 & p.value < 0.05 ~ "Decrease in good responders",
        estimate > 0 & p.value < 0.05 ~ "Increase in good responders",
        TRUE                           ~ "ns"
      ),
      direction = factor(direction, levels = c("Decrease in good responders",
                                               "Increase in good responders", "ns"))
    ) %>%
    arrange(p.value)
}

int_LM    <- extract_interaction(lmm_LM,    "LM")
int_nonLM <- extract_interaction(lmm_nonLM, "nonLM")

write_csv(int_LM,    file.path(out_dir, "LMM_interaction_LM.csv"))
write_csv(int_nonLM, file.path(out_dir, "LMM_interaction_nonLM.csv"))

# ── 3b. Extract time main effect — poor responders ────────────
extract_time_main <- function(lmm_res, label) {
  lmm_res %>%
    filter(term == "time_num") %>%
    select(Assay, estimate, std.error, statistic, p.value) %>%
    mutate(
      FDR         = p.adjust(p.value, method = "BH"),
      pathotype   = label,
      neg_log10_P = -log10(p.value),
      direction   = case_when(
        estimate < 0 & p.value < 0.05 ~ "Decrease in poor responders",
        estimate > 0 & p.value < 0.05 ~ "Increase in poor responders",
        TRUE                           ~ "ns"
      ),
      direction = factor(direction, levels = c("Decrease in poor responders",
                                               "Increase in poor responders", "ns"))
    ) %>%
    arrange(p.value)
}

time_LM    <- extract_time_main(lmm_LM,    "LM")
time_nonLM <- extract_time_main(lmm_nonLM, "nonLM")
time_all   <- extract_time_main(lmm_results, "all")

write_csv(time_LM,    file.path(out_dir, "LMM_time_poorResponders_LM.csv"))
write_csv(time_nonLM, file.path(out_dir, "LMM_time_poorResponders_nonLM.csv"))
cat("Saved stratified LMM tables\n")

# ── 4. Volcano function (works for both good and poor) ────────
make_volcano_strat <- function(int_res, title, subtitle,
                               x_label, col_values, size_values) {
  top_by_p      <- int_res %>% slice_min(p.value, n = 15)
  immune_hits   <- int_res %>% filter(Assay %in% immune_inflam_genes)
  positive_hits <- int_res %>%
    filter(estimate > 0, p.value < 0.05, Assay %in% immune_inflam_genes)
  top_lab <- bind_rows(top_by_p, immune_hits, positive_hits) %>%
    distinct(Assay, .keep_all = TRUE) %>%
    filter(p.value < 0.05)
  
  ggplot(int_res, aes(x = estimate, y = neg_log10_P,
                      colour = direction, size = direction)) +
    geom_point(alpha = 0.7) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(0.01), linetype = "dotted", colour = "grey60") +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_text_repel(
      data               = top_lab,
      aes(label          = Assay, colour = direction, size = NULL),
      size               = 2.5,
      max.overlaps       = 100,
      segment.size       = 0.3,
      box.padding        = 0.5,
      point.padding      = 0.4,
      force              = 3,
      force_pull         = 0.5,
      min.segment.length = 0.2
    ) +
    scale_colour_manual(values = col_values) +
    scale_size_manual(values = size_values) +
    labs(title    = title,
         subtitle = subtitle,
         x        = x_label,
         y        = "-log10(nominal p-value)",
         colour   = NULL, size = NULL) +
    theme_bw(base_size = 11)
}

# Good responder colours
good_cols  <- c("Decrease in good responders" = "#1F77B4",
                "Increase in good responders" = "#D62728",
                "ns"                          = "grey80")
good_sizes <- c("Decrease in good responders" = 2.5,
                "Increase in good responders" = 2.5,
                "ns"                          = 1.2)

# Poor responder colours
poor_cols  <- c("Decrease in poor responders" = "#2CA02C",
                "Increase in poor responders" = "#FF7F0E",
                "ns"                          = "grey80")
poor_sizes <- c("Decrease in poor responders" = 2.5,
                "Increase in poor responders" = 2.5,
                "ns"                          = 1.2)

# Good responder volcanos — LM and nonLM
p_volc_LM_good <- make_volcano_strat(
  int_LM,
  title    = "LMM Interaction — LM only (good responders)",
  subtitle = "Coloured by direction in good responders (p<0.05 only labelled)",
  x_label  = "Interaction β (High_delta × time)",
  col_values = good_cols, size_values = good_sizes
)
p_volc_nonLM_good <- make_volcano_strat(
  int_nonLM,
  title    = "LMM Interaction — nonLM only (good responders)",
  subtitle = "Coloured by direction in good responders (p<0.05 only labelled)",
  x_label  = "Interaction β (High_delta × time)",
  col_values = good_cols, size_values = good_sizes
)

# Poor responder volcanos — LM and nonLM
p_volc_LM_poor <- make_volcano_strat(
  time_LM,
  title    = "LMM Time effect — LM only (poor responders)",
  subtitle = "Coloured by direction in poor responders (p<0.05 only labelled)",
  x_label  = "Time β (pre→post in Low_delta)",
  col_values = poor_cols, size_values = poor_sizes
)
p_volc_nonLM_poor <- make_volcano_strat(
  time_nonLM,
  title    = "LMM Time effect — nonLM only (poor responders)",
  subtitle = "Coloured by direction in poor responders (p<0.05 only labelled)",
  x_label  = "Time β (pre→post in Low_delta)",
  col_values = poor_cols, size_values = poor_sizes
)

ggsave(file.path(out_dir, "05_volcano_LM_good.pdf"),
       p_volc_LM_good,    width = 10, height = 6)
ggsave(file.path(out_dir, "05_volcano_LM_good.png"),
       p_volc_LM_good,    width = 10, height = 6, dpi = 150)
ggsave(file.path(out_dir, "06_volcano_nonLM_good.pdf"),
       p_volc_nonLM_good, width = 10, height = 6)
ggsave(file.path(out_dir, "06_volcano_nonLM_good.png"),
       p_volc_nonLM_good, width = 10, height = 6, dpi = 150)
ggsave(file.path(out_dir, "07_volcano_LM_poor.pdf"),
       p_volc_LM_poor,    width = 10, height = 6)
ggsave(file.path(out_dir, "07_volcano_LM_poor.png"),
       p_volc_LM_poor,    width = 10, height = 6, dpi = 150)
ggsave(file.path(out_dir, "08_volcano_nonLM_poor.pdf"),
       p_volc_nonLM_poor, width = 10, height = 6)
ggsave(file.path(out_dir, "08_volcano_nonLM_poor.png"),
       p_volc_nonLM_poor, width = 10, height = 6, dpi = 150)
cat("Saved stratified volcano plots\n")

# ── 5. Define all gene sets ───────────────────────────────────
# Good responders
all_decrease_good   <- interaction_results %>% filter(estimate < 0, p.value < 0.05) %>% pull(Assay)
all_increase_good   <- interaction_results %>% filter(estimate > 0, p.value < 0.05) %>% pull(Assay)
LM_decrease_good    <- int_LM    %>% filter(estimate < 0, p.value < 0.05) %>% pull(Assay)
LM_increase_good    <- int_LM    %>% filter(estimate > 0, p.value < 0.05) %>% pull(Assay)
nonLM_decrease_good <- int_nonLM %>% filter(estimate < 0, p.value < 0.05) %>% pull(Assay)
nonLM_increase_good <- int_nonLM %>% filter(estimate > 0, p.value < 0.05) %>% pull(Assay)

# Poor responders
all_decrease_poor   <- time_all    %>% filter(estimate < 0, p.value < 0.05) %>% pull(Assay)
all_increase_poor   <- time_all    %>% filter(estimate > 0, p.value < 0.05) %>% pull(Assay)
LM_decrease_poor    <- time_LM    %>% filter(estimate < 0, p.value < 0.05) %>% pull(Assay)
LM_increase_poor    <- time_LM    %>% filter(estimate > 0, p.value < 0.05) %>% pull(Assay)
nonLM_decrease_poor <- time_nonLM %>% filter(estimate < 0, p.value < 0.05) %>% pull(Assay)
nonLM_increase_poor <- time_nonLM %>% filter(estimate > 0, p.value < 0.05) %>% pull(Assay)

# ── 6. Venn diagrams ──────────────────────────────────────────
make_venn <- function(gene_list, title, fill_colour, filename) {
  gene_list <- gene_list[sapply(gene_list, length) > 0]
  p <- ggVennDiagram(gene_list, label_alpha = 0, label = "count") +
    scale_fill_gradient(low = "white", high = fill_colour) +
    scale_colour_manual(values = rep(fill_colour, length(gene_list))) +
    labs(title = title) +
    theme(plot.title      = element_text(face = "bold", hjust = 0.5, size = 13),
          legend.position = "none")
  ggsave(file.path(out_dir, filename), p, width = 8, height = 7)
  cat("Saved:", filename, "\n")
  p
}

# Good responders: LM vs nonLM vs All
make_venn(
  list("All" = all_decrease_good, "LM" = LM_decrease_good, "nonLM" = nonLM_decrease_good),
  title = "Decrease in good responders: All vs LM vs nonLM",
  fill_colour = "#1F77B4",
  filename = "09_venn_decrease_good.pdf"
)
make_venn(
  list("All" = all_increase_good, "LM" = LM_increase_good, "nonLM" = nonLM_increase_good),
  title = "Increase in good responders: All vs LM vs nonLM",
  fill_colour = "#D62728",
  filename = "10_venn_increase_good.pdf"
)

# Poor responders: LM vs nonLM vs All
make_venn(
  list("All" = all_decrease_poor, "LM" = LM_decrease_poor, "nonLM" = nonLM_decrease_poor),
  title = "Decrease in poor responders: All vs LM vs nonLM",
  fill_colour = "#2CA02C",
  filename = "11_venn_decrease_poor.pdf"
)
make_venn(
  list("All" = all_increase_poor, "LM" = LM_increase_poor, "nonLM" = nonLM_increase_poor),
  title = "Increase in poor responders: All vs LM vs nonLM",
  fill_colour = "#FF7F0E",
  filename = "12_venn_increase_poor.pdf"
)

# LM: all 4 directions
make_venn(
  list("Dec good" = LM_decrease_good, "Inc good" = LM_increase_good,
       "Dec poor" = LM_decrease_poor, "Inc poor" = LM_increase_poor),
  title = "LM: all directional protein sets",
  fill_colour = "#E377C2",
  filename = "13_venn_LM_all_directions.pdf"
)

# nonLM: all 4 directions
make_venn(
  list("Dec good" = nonLM_decrease_good, "Inc good" = nonLM_increase_good,
       "Dec poor" = nonLM_decrease_poor, "Inc poor" = nonLM_increase_poor),
  title = "nonLM: all directional protein sets",
  fill_colour = "#2CA02C",
  filename = "14_venn_nonLM_all_directions.pdf"
)

# ── 7. Overlap summaries ──────────────────────────────────────
cat("\n========== OVERLAP SUMMARIES ==========\n")

cat("\n-- GOOD RESPONDERS --\n")
cat("Decrease — shared LM & nonLM:\n")
print(intersect(LM_decrease_good, nonLM_decrease_good))
cat("Increase — shared LM & nonLM:\n")
print(intersect(LM_increase_good, nonLM_increase_good))

cat("\n-- POOR RESPONDERS --\n")
cat("Decrease — shared LM & nonLM:\n")
print(intersect(LM_decrease_poor, nonLM_decrease_poor))
cat("Increase — shared LM & nonLM:\n")
print(intersect(LM_increase_poor, nonLM_increase_poor))

cat("\n-- CROSS: same protein sig in both good AND poor responders --\n")
cat("Decrease in both good and poor (LM):\n")
print(intersect(LM_decrease_good, LM_decrease_poor))
cat("Decrease in both good and poor (nonLM):\n")
print(intersect(nonLM_decrease_good, nonLM_decrease_poor))

# ── 8. Save full overlap table ────────────────────────────────
overlap_summary <- bind_rows(
  int_LM    %>% select(Assay, estimate, p.value, FDR) %>% mutate(group = "LM_good"),
  int_nonLM %>% select(Assay, estimate, p.value, FDR) %>% mutate(group = "nonLM_good"),
  time_LM    %>% select(Assay, estimate, p.value, FDR) %>% mutate(group = "LM_poor"),
  time_nonLM %>% select(Assay, estimate, p.value, FDR) %>% mutate(group = "nonLM_poor")
) %>%
  pivot_wider(names_from  = group,
              values_from = c(estimate, p.value, FDR),
              names_sep   = "_") %>%
  mutate(
    sig_LM_good    = p.value_LM_good    < 0.05,
    sig_nonLM_good = p.value_nonLM_good < 0.05,
    sig_LM_poor    = p.value_LM_poor    < 0.05,
    sig_nonLM_poor = p.value_nonLM_poor < 0.05
  ) %>%
  arrange(p.value_LM_good)

write_csv(overlap_summary, file.path(out_dir, "LMM_all_stratified_overlap.csv"))
cat("\nSaved: LMM_all_stratified_overlap.csv\n")
cat("Done.\n")







############### Let's do a proper test for LM and nonLM
# ══════════════════════════════════════════════════════════════
# COMPARING LM vs nonLM WITHIN GOOD AND POOR RESPONDERS
# ══════════════════════════════════════════════════════════════

# ── APPROACH 1: Visual comparison of β estimates ──────────────
# Scatter plot: LM β vs nonLM β, coloured by concordance

# Good responders
good_compare <- inner_join(
  int_LM    %>% select(Assay, estimate_LM    = estimate, p_LM    = p.value),
  int_nonLM %>% select(Assay, estimate_nonLM = estimate, p_nonLM = p.value),
  by = "Assay"
) %>%
  mutate(
    sig_LM    = p_LM    < 0.05,
    sig_nonLM = p_nonLM < 0.05,
    concordance = case_when(
      sig_LM & sig_nonLM & sign(estimate_LM) == sign(estimate_nonLM) ~ "Shared same direction",
      sig_LM & sig_nonLM & sign(estimate_LM) != sign(estimate_nonLM) ~ "Shared opposite direction",
      sig_LM    & !sig_nonLM ~ "LM only",
      !sig_LM   & sig_nonLM  ~ "nonLM only",
      TRUE                   ~ "Neither"
    ),
    concordance = factor(concordance, levels = c(
      "Shared same direction", "Shared opposite direction",
      "LM only", "nonLM only", "Neither"
    ))
  )

# Poor responders
poor_compare <- inner_join(
  time_LM    %>% select(Assay, estimate_LM    = estimate, p_LM    = p.value),
  time_nonLM %>% select(Assay, estimate_nonLM = estimate, p_nonLM = p.value),
  by = "Assay"
) %>%
  mutate(
    sig_LM    = p_LM    < 0.05,
    sig_nonLM = p_nonLM < 0.05,
    concordance = case_when(
      sig_LM & sig_nonLM & sign(estimate_LM) == sign(estimate_nonLM) ~ "Shared same direction",
      sig_LM & sig_nonLM & sign(estimate_LM) != sign(estimate_nonLM) ~ "Shared opposite direction",
      sig_LM    & !sig_nonLM ~ "LM only",
      !sig_LM   & sig_nonLM  ~ "nonLM only",
      TRUE                   ~ "Neither"
    ),
    concordance = factor(concordance, levels = c(
      "Shared same direction", "Shared opposite direction",
      "LM only", "nonLM only", "Neither"
    ))
  )

concordance_cols <- c(
  "Shared same direction"      = "#2CA02C",
  "Shared opposite direction"  = "#9467BD",
  "LM only"                    = "#E377C2",
  "nonLM only"                 = "#17BECF",
  "Neither"                    = "grey85"
)

# Label: immune genes + top discordant hits
make_scatter_labels <- function(df) {
  immune  <- df %>% filter(Assay %in% immune_inflam_genes, concordance != "Neither")
  lm_only <- df %>% filter(concordance == "LM only")    %>% slice_min(p_LM,    n = 10)
  nl_only <- df %>% filter(concordance == "nonLM only") %>% slice_min(p_nonLM, n = 10)
  shared  <- df %>% filter(str_detect(concordance, "Shared")) %>%
    mutate(min_p = pmin(p_LM, p_nonLM)) %>% slice_min(min_p, n = 10)
  bind_rows(immune, lm_only, nl_only, shared) %>%
    distinct(Assay, .keep_all = TRUE)
}

make_scatter_plot <- function(df, title) {
  lim <- max(abs(c(df$estimate_LM, df$estimate_nonLM)), na.rm = TRUE) * 1.1
  lab <- make_scatter_labels(df)
  
  ggplot(df, aes(x = estimate_LM, y = estimate_nonLM, colour = concordance)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
    geom_hline(yintercept = 0, colour = "grey80") +
    geom_vline(xintercept = 0, colour = "grey80") +
    geom_point(aes(size = concordance), alpha = 0.7) +
    geom_text_repel(
      data               = lab,
      aes(label          = Assay),
      size               = 2.5,
      max.overlaps       = 80,
      segment.size       = 0.3,
      box.padding        = 0.5,
      point.padding      = 0.4,
      force              = 3,
      min.segment.length = 0.2
    ) +
    scale_colour_manual(values = concordance_cols) +
    scale_size_manual(values = c(
      "Shared same direction"     = 2.8,
      "Shared opposite direction" = 2.8,
      "LM only"                   = 2.5,
      "nonLM only"                = 2.5,
      "Neither"                   = 1.2
    )) +
    xlim(-lim, lim) + ylim(-lim, lim) +
    labs(
      title    = title,
      x        = "β in LM",
      y        = "β in nonLM",
      colour   = NULL, size = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "right")
}

p_scatter_good <- make_scatter_plot(
  good_compare,
  "Good responders: LM vs nonLM β (interaction term)"
)
p_scatter_poor <- make_scatter_plot(
  poor_compare,
  "Poor responders: LM vs nonLM β (time main effect)"
)

ggsave(file.path(out_dir, "15_scatter_LM_vs_nonLM_good.pdf"),
       p_scatter_good, width = 9, height = 7)
ggsave(file.path(out_dir, "15_scatter_LM_vs_nonLM_good.png"),
       p_scatter_good, width = 9, height = 7, dpi = 150)
ggsave(file.path(out_dir, "16_scatter_LM_vs_nonLM_poor.pdf"),
       p_scatter_poor, width = 9, height = 7)
ggsave(file.path(out_dir, "16_scatter_LM_vs_nonLM_poor.png"),
       p_scatter_poor, width = 9, height = 7, dpi = 150)
cat("Saved scatter plots\n")

# ── APPROACH 2: Three-way interaction model ───────────────────
# NPX ~ time_num * delta_group * pathotype2 + (1 | participant_id)
# Key terms:
#   time_num:delta_groupHigh_delta:pathotype2LM
#     = do good responders in LM change MORE than good responders in nonLM?
#   time_num:pathotype2LM
#     = do poor responders in LM change MORE than poor responders in nonLM?

cat("Running three-way interaction LMM...\n")

run_lmm_3way <- function(prot) {
  d <- df_lmm %>% filter(Assay == prot)
  if (n_distinct(d$participant_id) < 6) return(NULL)
  tryCatch({
    m <- lmer(NPX ~ time_num * delta_group * pathotype2 + (1 | participant_id),
              data = d, REML = FALSE)
    tidy(m, effects = "fixed") %>% mutate(Assay = prot)
  }, error = function(e) NULL)
}

lmm_3way <- map_dfr(unique(df_lmm$Assay), run_lmm_3way)

# Good responders: LM vs nonLM difference
# term: time_num:delta_groupHigh_delta:pathotype2LM (or nonLM depending on ref level)
good_path_diff <- lmm_3way %>%
  filter(str_detect(term, "time_num:delta_group.*pathotype|pathotype.*time_num:delta_group")) %>%
  select(Assay, term, estimate, std.error, statistic, p.value) %>%
  mutate(
    FDR         = p.adjust(p.value, method = "BH"),
    neg_log10_P = -log10(p.value)
  ) %>%
  arrange(p.value)

# Poor responders: LM vs nonLM difference
# term: time_num:pathotype2LM (or nonLM)
poor_path_diff <- lmm_3way %>%
  filter(str_detect(term, "^time_num:pathotype|^pathotype.*:time_num$")) %>%
  select(Assay, term, estimate, std.error, statistic, p.value) %>%
  mutate(
    FDR         = p.adjust(p.value, method = "BH"),
    neg_log10_P = -log10(p.value)
  ) %>%
  arrange(p.value)

write_csv(good_path_diff, file.path(out_dir, "LMM_3way_goodResponders_LMvsnonLM.csv"))
write_csv(poor_path_diff, file.path(out_dir, "LMM_3way_poorResponders_LMvsnonLM.csv"))
cat("Saved three-way interaction tables\n")

# ── Volcano: good responders LM vs nonLM (3-way term) ─────────
make_volcano_3way <- function(res, title, subtitle, x_label) {
  res <- res %>%
    mutate(
      direction = case_when(
        estimate < 0 & p.value < 0.05 ~ "Greater decrease in LM",
        estimate > 0 & p.value < 0.05 ~ "Greater decrease in nonLM",
        TRUE                           ~ "ns"
      ),
      direction = factor(direction, levels = c("Greater decrease in LM",
                                               "Greater decrease in nonLM", "ns"))
    )
  
  top_by_p    <- res %>% slice_min(p.value, n = 15)
  immune_hits <- res %>% filter(Assay %in% immune_inflam_genes, p.value < 0.05)
  top_lab     <- bind_rows(top_by_p, immune_hits) %>%
    distinct(Assay, .keep_all = TRUE) %>%
    filter(p.value < 0.05)
  
  ggplot(res, aes(x = estimate, y = neg_log10_P,
                  colour = direction, size = direction)) +
    geom_point(alpha = 0.7) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(0.01), linetype = "dotted", colour = "grey60") +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_text_repel(
      data               = top_lab,
      aes(label          = Assay, colour = direction, size = NULL),
      size               = 2.5,
      max.overlaps       = 100,
      segment.size       = 0.3,
      box.padding        = 0.5,
      point.padding      = 0.4,
      force              = 3,
      force_pull         = 0.5,
      min.segment.length = 0.2
    ) +
    scale_colour_manual(values = c(
      "Greater decrease in LM"    = "#E377C2",
      "Greater decrease in nonLM" = "#2CA02C",
      "ns"                        = "grey80"
    )) +
    scale_size_manual(values = c(
      "Greater decrease in LM"    = 2.5,
      "Greater decrease in nonLM" = 2.5,
      "ns"                        = 1.2
    )) +
    labs(title    = title,
         subtitle = subtitle,
         x        = x_label,
         y        = "-log10(nominal p-value)",
         colour   = NULL, size = NULL) +
    theme_bw(base_size = 11)
}

p_volc_good_path <- make_volcano_3way(
  good_path_diff,
  title    = "Good responders: LM vs nonLM difference",
  subtitle = "Negative β = greater change in LM | Positive β = greater change in nonLM",
  x_label  = "3-way interaction β (time × High_delta × pathotype)"
)
p_volc_poor_path <- make_volcano_3way(
  poor_path_diff,
  title    = "Poor responders: LM vs nonLM difference",
  subtitle = "Negative β = greater change in LM | Positive β = greater change in nonLM",
  x_label  = "Interaction β (time × pathotype)"
)

ggsave(file.path(out_dir, "17_volcano_good_LMvsnonLM.pdf"),
       p_volc_good_path, width = 10, height = 6)
ggsave(file.path(out_dir, "17_volcano_good_LMvsnonLM.png"),
       p_volc_good_path, width = 10, height = 6, dpi = 150)
ggsave(file.path(out_dir, "18_volcano_poor_LMvsnonLM.pdf"),
       p_volc_poor_path, width = 10, height = 6)
ggsave(file.path(out_dir, "18_volcano_poor_LMvsnonLM.png"),
       p_volc_poor_path, width = 10, height = 6, dpi = 150)
cat("Saved LM vs nonLM volcano plots\n")

# ── Summary ───────────────────────────────────────────────────
cat("\n========== LM vs nonLM SUMMARY ==========\n")

cat("\nGood responders — concordance breakdown:\n")
print(table(good_compare$concordance))

cat("\nPoor responders — concordance breakdown:\n")
print(table(poor_compare$concordance))

cat("\nGood responders — top LM-specific proteins (p<0.05):\n")
print(good_compare %>% filter(concordance == "LM only") %>%
        arrange(p_LM) %>% select(Assay, estimate_LM, p_LM) %>% head(10))

cat("\nGood responders — top nonLM-specific proteins (p<0.05):\n")
print(good_compare %>% filter(concordance == "nonLM only") %>%
        arrange(p_nonLM) %>% select(Assay, estimate_nonLM, p_nonLM) %>% head(10))

cat("\nGood responders — proteins sig different between LM and nonLM (3-way, p<0.05):\n")
print(good_path_diff %>% filter(p.value < 0.05) %>%
        select(Assay, estimate, p.value, FDR) %>% head(20))

cat("\nPoor responders — proteins sig different between LM and nonLM (p<0.05):\n")
print(poor_path_diff %>% filter(p.value < 0.05) %>%
        select(Assay, estimate, p.value, FDR) %>% head(20))
                       
                       
                       
                       
                       
