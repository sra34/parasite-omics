## Code for processing metabolites of host-parasite interactions 
# Updated 11/26/2026
# Sean R. Anderson

# Load in R packages
library(tidyverse)
library(vegan)
library(phyloseq)
library(limma)

# Upload the feature list for curation
list_4401 <- read.csv("4401_feature_list.csv", header = T, row.names = NULL, check.names = F,fileEncoding = "UTF-8-BOM") # 4401 refers to parasite strain
list_4401[is.na(list_4401)] <- 0 # Convert NA to 0 in the data frame

# Filter out the pooled columns for now
list_4401 = list_4401 [,c(1:58)]

# Take the average intensities of f/2 culture media columns at each time point and subtract from other treatments
average_T0 <- rowMeans(list_4401[c("Media_T0_A", "Media_T0_C")]) # Take the average of selected media columns, starting with T0
list_4401$`4401_T0_A` <- list_4401$`4401_T0_A` - average_T0 # Subtract that average from other treatments at same time point
list_4401$`4401_T0_B` <- list_4401$`4401_T0_B` - average_T0 # Subtract from spore-only
list_4401$`4401_T0_C` <- list_4401$`4401_T0_C` - average_T0

list_4401$`Host_T0_A` <- list_4401$`Host_T0_A` - average_T0 # Subtract from host-only
list_4401$`Host_T0_B` <- list_4401$`Host_T0_B` - average_T0
list_4401$`Host_T0_C` <- list_4401$`Host_T0_C` - average_T0

average_T1 <- rowMeans(list_4401[c("Media_T1_A","Media_T1_B","Media_T1_C")]) # Now move on to media T1 
list_4401$`4401_T1_A_v2` <- list_4401$`4401_T1_A_v2` - average_T1 # Subtract from spore-only
list_4401$`4401_T1_A` <- list_4401$`4401_T1_A` - average_T1
list_4401$`4401_T1_C` <- list_4401$`4401_T1_C` - average_T1

list_4401$`Host_T1_A` <- list_4401$`Host_T1_A` - average_T1 # Subtract from host-only
list_4401$`Host_T1_B` <- list_4401$`Host_T1_B` - average_T1
list_4401$`Host_T1_B_v2` <- list_4401$`Host_T1_B_v2` - average_T1
list_4401$`Host_T1_C` <- list_4401$`Host_T1_C` - average_T1

list_4401$`Infected_T1_A` <- list_4401$`Infected_T1_A` - average_T1 # Subtract from infected
list_4401$`Infected_T1_B` <- list_4401$`Infected_T1_B` - average_T1
list_4401$`Infected_T1_C` <- list_4401$`Infected_T1_C` - average_T1

average_T2 <- rowMeans(list_4401[c("Media_T2_A","Media_T2_B","Media_T2_C")]) # Now move on to media T2
list_4401$`4401_T2_A` <- list_4401$`4401_T2_A` - average_T2 
list_4401$`4401_T2_B` <- list_4401$`4401_T2_B` - average_T2
list_4401$`4401_T2_C` <- list_4401$`4401_T2_C` - average_T2

list_4401$`Host_T2_A` <- list_4401$`Host_T2_A` - average_T2
list_4401$`Host_T2_B` <- list_4401$`Host_T2_B` - average_T2
list_4401$`Host_T2_C` <- list_4401$`Host_T2_C` - average_T2

list_4401$`Infected_T2_A` <- list_4401$`Infected_T2_A` - average_T2
list_4401$`Infected_T2_B` <- list_4401$`Infected_T2_B` - average_T2
list_4401$`Infected_T2_C` <- list_4401$`Infected_T2_C` - average_T2

average_T3 <- rowMeans(list_4401[c("Media_T3_A","Media_T3_B")]) # Now move on to media T3
list_4401$`4401_T3_A` <- list_4401$`4401_T3_A` - average_T3 
list_4401$`4401_T3_B` <- list_4401$`4401_T3_B` - average_T3

list_4401$`Host_T3_A` <- list_4401$`Host_T3_A` - average_T3
list_4401$`Host_T3_B` <- list_4401$`Host_T3_B` - average_T3

list_4401$`Infected_T3_A` <- list_4401$`Infected_T3_A` - average_T3
list_4401$`Infected_T3_B` <- list_4401$`Infected_T3_B` - average_T3

average_T4 <- rowMeans(list_4401[c("Media_T4_A","Media_T4_B","Media_T4_C")]) # Now move on to media T4
list_4401$`4401_T4_A` <- list_4401$`4401_T4_A` - average_T4 
list_4401$`4401_T4_B` <- list_4401$`4401_T4_B` - average_T4
list_4401$`4401_T4_C` <- list_4401$`4401_T4_C` - average_T4

list_4401$`Host_T4_A` <- list_4401$`Host_T4_A` - average_T4
list_4401$`Host_T4_B` <- list_4401$`Host_T4_B` - average_T4
list_4401$`Host_T4_C` <- list_4401$`Host_T4_C` - average_T4

list_4401$`Infected_T4_A` <- list_4401$`Infected_T4_A` - average_T4 # Infected had multiple re-runs at T4; we will filter out poor runs later
list_4401$`Infected_T4_A_v2` <- list_4401$`Infected_T4_A_v2` - average_T4
list_4401$`Infected_T4_B` <- list_4401$`Infected_T4_B` - average_T4
list_4401$`Infected_T4_C` <- list_4401$`Infected_T4_C` - average_T4
list_4401$`Infected_T4_C_v2` <- list_4401$`Infected_T4_C_v2` - average_T4

# Convert all negative values to zero in the data frame after subtracting media
list_4401[ list_4401 < 0] <- 0

# Remove f/2 media samples after time-specific background subtraction
media_samples <- grep("^Media_", colnames(list_4401), value = TRUE)
df_new <- list_4401[, !colnames(list_4401) %in% media_samples]

# Remove poor LC-MS analytical runs, retaining the preferred re-runs
runs_to_remove <- c("Infected_T4_A", "Infected_T4_C", "Host_T1_B")
df_new <- df_new[, !colnames(df_new) %in% runs_to_remove]

# Columns that we have left across samples
data.frame(column = seq_along(colnames(df_new)), name = colnames(df_new))

# Define groups for filtering explicitly
rep_groups <- list(Spore_T0 = c("4401_T0_A", "4401_T0_B", "4401_T0_C"),
  Host_T0 = c("Host_T0_A", "Host_T0_B", "Host_T0_C"),
  
  Spore_T1 = c("4401_T1_A", "4401_T1_A_v2", "4401_T1_C"),
  Host_T1 = c("Host_T1_A", "Host_T1_B_v2", "Host_T1_C"),
  Infected_T1 = c("Infected_T1_A", "Infected_T1_B", "Infected_T1_C"),
  
  Spore_T2 = c("4401_T2_A", "4401_T2_B", "4401_T2_C"),
  Host_T2 = c("Host_T2_A", "Host_T2_B", "Host_T2_C"),
  Infected_T2 = c("Infected_T2_A", "Infected_T2_B", "Infected_T2_C"),
  
  Spore_T3 = c("4401_T3_A", "4401_T3_B"),
  Host_T3 = c("Host_T3_A", "Host_T3_B"),
  Infected_T3 = c("Infected_T3_A", "Infected_T3_B"),
  
  Spore_T4 = c("4401_T4_A", "4401_T4_B", "4401_T4_C"),
  Host_T4 = c("Host_T4_A", "Host_T4_B", "Host_T4_C"),
  Infected_T4 = c("Infected_T4_A_v2", "Infected_T4_B", "Infected_T4_C_v2"))

# Set a feature to zero if not present in 2/3 or 1/2 replicates for a given treatment - function that uses prior defined groups
filter_replicates <- function(df, samples) {
  n_rep <- length(samples)
  zero_count <- rowSums(df[, samples, drop = FALSE] == 0)
  if (n_rep == 3) {
    # Zero feature if absent from 2 or more of 3 replicates
    zero_rows <- zero_count > 1
  }
  if (n_rep == 2) {
    # Zero feature only if absent from both replicates
    zero_rows <- zero_count > 1
  }
  
  df[zero_rows, samples] <- 0
  
  return(df)
}

for (grp in rep_groups) {
  df_new <- filter_replicates(df_new, grp)
}

# Keep Feature ID and sample intensity columns
sample_names <- unlist(rep_groups, use.names = FALSE)
metab_list2 <- df_new[, c("Feature", sample_names)]
rownames(metab_list2) <- metab_list2$Feature
metab_list2 <- metab_list2[, -1, drop = FALSE] # Remove first column that is a duplicate

# Remove a feature if it is not found in any samples
metab_list2 [metab_list2  == 0] <- NA # Convert 0 to NA in the df
metab_list3 = metab_list2[rowSums(is.na(metab_list2)) != ncol(metab_list2), ] # Remove features that have NA in all samples
metab_list3[is.na(metab_list3)] <- 0 # Convert NA back to 0 

# Flip the orientation of the data frame
metab_list4 = data.frame(t(metab_list3))

# Read in volume filtered table with matching headers; normalize feature intensities to volume filtered
vol <- read.csv("4401_volume.csv", header = T, row.names = NULL, check.names = F, fileEncoding = "UTF-8-BOM")
rownames(vol) <- vol$Treatment # Make treatment header also row names
vol_2 <- vol[ -c(1) ] # Remove duplicate first column
rownames(vol_2)[rownames(vol_2) == "Host_T1_B"] <- "Host_T1_B_v2" # Change sample name to match the feature table
vol_2 <- vol_2[rownames(metab_list4), , drop = FALSE] # Match samples

# Normalize by volume filter (dividing feature intensities by volume filtered)
neg.swfilt <- sweep(metab_list4, MARGIN = 1, STATS = vol_2[,1], FUN = "/") # Divide intensities by volume
neg.swfilt = as.data.frame(neg.swfilt, check.names = FALSE) # Convert new table to df

# Combine normalized feature table and metadata into phyloseq for ordination
meta_new <- read.csv("4401_metadata.csv", header = T, row.names = NULL, check.names = F, fileEncoding = "UTF-8-BOM") # Upload metadata file associated with samples
rownames(meta_new) <- meta_new$Sample # Set row names
meta_new <- meta_new[ -c(1) ] # Remove duplicate first column
rownames(meta_new)[rownames(meta_new) == "Host_T1_B"] <- "Host_T1_B_v2" # Match sample names again
meta_new <- meta_new[rownames(neg.swfilt), , drop = FALSE] # Match samples in metadata and feature table

# Remove zero-variance features
feature_sd <- apply(neg.swfilt, 2, sd, na.rm = TRUE)
keep_features <- feature_sd > 0 & !is.na(feature_sd)
metab_filt <- neg.swfilt[, keep_features, drop = FALSE]

# Center and scale feature intensities
metab_log <- log10(metab_filt + 1)
metab_scaled <- scale(metab_log, center = TRUE, scale = TRUE) # Center and scale data
metab_scaled = as.data.frame(metab_scaled, check.names = FALSE) # Convert to df

# Merge scaled and centered df with metadata into a phyloseq object
ps <- phyloseq(otu_table(metab_scaled, taxa_are_rows = F), sample_data(meta_new))

# PCoA ordination to observe exometabolome
euc = phyloseq::distance(ps, method = "euclidean") # Estimate euclidean distances
ordu = ordinate(ps, "PCoA", distance = euc) # Run ordination
ordu$vectors[,2] <- -1 * ordu$vectors[,2] # Flip PCoA axis 2 for better visual plotting
p = plot_ordination(ps, ordu, color = "Treatment") # Plot ordination based on infection treatment
p + theme_bw() + geom_point(aes(fill = Treatment), size = 5, shape = 21, colour = "black") + 
  scale_fill_manual(values = c("#E58606", "#5D69B1", "#52BCA3")) + theme(text = element_text(size = 14))
#ggsave(filename = "PCoA_4401_mzmine_new.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 4.5, height = 3, dpi = 300)

# Same plot but now colored by time over infection cycle
p = plot_ordination(ps, ordu, color = "Time") 
p$data$Time <- as.factor(p$data$Time) 
p + theme_bw() + geom_point(aes(fill = Time), size = 5, shape = 21, colour = "black") + 
  scale_fill_manual(values = c("#FEF0D9", "#FDCC8A", "#FC8D59", "#E34A33", "#B30000")) + theme(text = element_text(size = 14))
#ggsave(filename = "PCoA_4401_time_new.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 4, height = 3, dpi = 300)

# PERMANOVA based on treatment and time
metadata <- as(sample_data(ps), "data.frame") # Subset metadata
metadata$Treatment = as.factor(metadata$Treatment) # Convert to factor
metadata$Time = as.factor(metadata$Time) # Convert to factor
metadata$Replicate <- factor(metadata$Replicate) # Convert to factor

# Unique ID for each repeatedly sampled culture/bottle
metadata$CultureID <- interaction(metadata$Treatment, metadata$Replicate, drop = TRUE)

# Extract scaled metabolite abundance matrix
metab_mat <- as(otu_table(ps), "matrix")

# Ensure samples are rows
if (taxa_are_rows(ps)) {
  metab_mat <- t(metab_mat)
}

# Match sample order to metadata
metab_mat <- metab_mat[rownames(metadata), ]

# Euclidean distances among samples
euc <- dist(metab_mat, method = "euclidean")

# PERMANOVA - time effect
set.seed(123)
perm_time <- adonis2(euc ~ Time, data = metadata, permutations = 9999, strata = metadata$CultureID)
perm_time

# PERMANOVA - time x treatment
set.seed(123)
perm_interaction <- adonis2(euc ~ Treatment * Time, data = metadata, permutations = 9999, strata = metadata$CultureID, by = "margin")
perm_interaction

# Cell concentrations of host-only and infected hosts
# Subset metadata to host count samples; keep only host + infected rows and use infected_host column, which contains host concentrations
host_df <- meta_new %>%
  filter(Treatment %in% c("Host", "Infected")) %>%
  filter(!is.na(Infected_host)) %>%
  mutate(Time = as.numeric(as.character(Time)),
    Treatment = factor(Treatment, levels = c("Host", "Infected")))

# Estimate treatment means through time; means are used to draw trend lines, with raw replicate points shown
host_summary <- host_df %>%
  group_by(Time, Treatment) %>%
  summarise(mean_host = mean(Infected_host, na.rm = TRUE), .groups = "drop")

# Plot host dynamics over time
p <- ggplot() + geom_point(data = host_df, aes(x = Time, y = Infected_host, fill = Treatment), shape = 21, color = "black", size = 5,
    alpha = 1, position = position_jitter(width = 0.02, height = 0)) +
  geom_line(data = host_summary, aes(x = Time, y = mean_host, color = Treatment, linetype = Treatment), linewidth = 1) +
  scale_fill_manual(values = c("Host" = "#E58606", "Infected" = "#5D69B1"), labels = c("Host-only", "Infected host")) +
  scale_color_manual(values = c("Host" = "#E58606", "Infected" = "#5D69B1"), labels = c("Host-only", "Infected host")) +
  scale_linetype_manual(values = c("Host" = "dashed", "Infected" = "dashed"), labels = c("Host-only", "Infected host")) +
  scale_y_continuous(limits = c(0, 10000), breaks = seq(0, 10000, by = 2000), expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(breaks = sort(unique(host_df$Time))) +
  labs(x = "Time (d)", y = "Host concentration (cells/ml)") + theme_bw()
p
#ggsave(filename = "host_dynamics_new.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 5, height = 3, dpi = 300)

# Concentrations of spore-only and spores in infected cultures
# Subset metadata to spore count samples; use infected_spores column, which contains spore concentrations
spore_df <- meta_new %>%
  filter(Treatment %in% c("Spore", "Infected")) %>%
  filter(!is.na(Infected_spores)) %>%
  mutate(Time = as.numeric(as.character(Time)),
    Treatment = factor(Treatment, levels = c("Spore", "Infected")))

# Estimate treatment means through time; means used to draw trend lines, with raw replicate points shown
spore_summary <- spore_df %>%
  group_by(Time, Treatment) %>%
  summarise(mean_spores = mean(Infected_spores, na.rm = TRUE), .groups = "drop")

# Spore dynamics in cultures
p_spore <- ggplot() + geom_point(data = spore_df, aes(x = Time, y = Infected_spores, fill = Treatment), shape = 21,
    color = "black", size = 5, alpha = 1, position = position_jitter(width = 0.02, height = 0)) +
  geom_line(data = spore_summary, aes(x = Time, y = mean_spores, color = Treatment, linetype = Treatment), linewidth = 1) +
  scale_fill_manual(values = c("Spore" = "#52BCA3", "Infected" = "#5D69B1"), labels = c("Spore-only", "Infected spores")) +
  scale_color_manual(values = c("Spore" = "#52BCA3", "Infected" = "#5D69B1"), labels = c("Spore-only", "Infected spores")) +
  scale_linetype_manual(values = c("Spore" = "dashed", "Infected" = "dashed"), labels = c("Spore-only", "Infected spores")) +
  scale_y_continuous(limits = c(0, 30000), breaks = seq(0, 30000, by = 5000), expand = expansion(mult = c(0.03, 0.05))) +
  scale_x_continuous(breaks = sort(unique(spore_df$Time))) + labs(x = "Time (d)", y = "Spore concentration (cells/ml)") +
  coord_cartesian(ylim = c(0, 30000), clip = "off") + theme_bw()
p_spore
#ggsave(filename = "spore_dynamics_new.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 5, height = 3, dpi = 300)

# Percent of hosts infected over time
subset4 <- meta_new[, c( "Treatment","Time", "Percent_infected")]
subset5 <- subset4 %>% drop_na(Percent_infected) # Retain rows where there is data and is not NA
subset5$Time = as.factor(subset5$Time) # Change to factor

# Plot percent hosts infected
p <- ggplot(subset5, aes(x = Time, y = Percent_infected, fill = Treatment))
p + geom_point(aes(fill = Treatment), size = 5, shape = 21, colour = "black", position = position_jitterdodge(0.1)) +  
  theme_bw() + scale_fill_manual(values = c("#882255")) + labs(x = "Time (d)", y = "Percent infected (%)") +
  theme(text = element_text(size = 14)) + ylim(0, 50)
#ggsave(filename = "Percent_inf.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 6, height = 4, dpi = 300)

## Differential analysis and quadrant plot using limma
# Remove T0 so all treatments are compared over the same time period
keep_samples <- as.character(meta_new$Time) != "0"
meta_diff <- meta_new[keep_samples, , drop = FALSE]
metab_diff <- metab_filt[rownames(meta_diff), , drop = FALSE]

# Make sure metadata and metabolite table are aligned
stopifnot(identical(rownames(meta_diff), rownames(metab_diff)))

# Set factor levels
meta_diff$Treatment <- factor(meta_diff$Treatment,levels = c("Host", "Infected", "Spore"))
meta_diff$Time <- factor(meta_diff$Time)
meta_diff$Replicate <- factor(meta_diff$Replicate)

# Identify repeatedly sampled cultures
meta_diff$CultureID <- interaction(meta_diff$Treatment, meta_diff$Replicate, drop = TRUE)

# Check design
table(meta_diff$Treatment, meta_diff$Time)
table(meta_diff$CultureID, meta_diff$Time)

# Log2-transform volume-normalized LC-MS feature intensities
metab_log <- log10(metab_diff + 1)

# limma expects features in rows and samples in columns
metab_limma <- t(as.matrix(metab_log))

# Confirm sample order matches metadata
stopifnot(identical(colnames(metab_limma), rownames(meta_diff)))

# Build linear model
design <- model.matrix(~ 0 + Treatment + Time, data = meta_diff) # Treatment effect while controlling for time
colnames(design) # Double check column names

# Estimate correlation among repeated measurements
corfit <- duplicateCorrelation(metab_limma, design, block = meta_diff$CultureID)
corfit$consensus

# Fit the model
fit <- lmFit(metab_limma, design, block = meta_diff$CultureID, correlation = corfit$consensus)

# Biological contrasts
contrast_matrix <- makeContrasts(Inf_vs_Host =TreatmentInfected - TreatmentHost,
  Inf_vs_Spore = TreatmentInfected - TreatmentSpore, levels = design)

fit2 <- contrasts.fit(fit, contrast_matrix) # Apply defined contrasts (Infected vs. Host, Infected vs. Spore) to the fitted model
fit2 <- eBayes(fit2) # Empirical Bayes moderation of standard errors — improves power for small sample sizes

# Extract results
res_inf_host <- topTable(fit2, coef = "Inf_vs_Host", number = Inf, adjust.method = "BH", sort.by = "none")
res_inf_spore <- topTable(fit2, coef = "Inf_vs_Spore", number = Inf, adjust.method = "BH", sort.by = "none")

# Merge together in df
df_combined <- tibble(feature = rownames(res_inf_host), log2FC_inf_host = res_inf_host$logFC,
  log2FC_inf_spore = res_inf_spore[rownames(res_inf_host), "logFC"], pvalue_inf_host = res_inf_host$P.Value,
  padj_inf_host = res_inf_host$adj.P.Val, pvalue_inf_spore = res_inf_spore[rownames(res_inf_host), "P.Value"],
  padj_inf_spore = res_inf_spore[rownames(res_inf_host), "adj.P.Val"])

# Significance threshold
padj_cutoff <- 0.05

# Assign strict quadrant classes
df_combined <- df_combined %>%
  mutate(significant_both =
      !is.na(padj_inf_host) &
      !is.na(padj_inf_spore) &
      padj_inf_host < padj_cutoff &
      padj_inf_spore < padj_cutoff,
    quadrant = case_when(significant_both &
        log2FC_inf_host > 0 &
        log2FC_inf_spore > 0 ~
        "Infection-enriched",
      
      significant_both &
        log2FC_inf_host < 0 &
        log2FC_inf_spore < 0 ~
        "Infection-depleted",
      
      significant_both &
        log2FC_inf_host < 0 &
        log2FC_inf_spore > 0 ~
        "Host-enriched",
      
      significant_both &
        log2FC_inf_host > 0 &
        log2FC_inf_spore < 0 ~
        "Spore-enriched",
      
      TRUE ~
        "Not significant / NA"
    ))

quadrant_levels <- c("Infection-enriched", "Infection-depleted", "Host-enriched", "Spore-enriched", "Not significant / NA") # Define quadrant labels

df_combined <- df_combined %>%
  mutate(quadrant = factor(quadrant, levels = quadrant_levels))

# Check counts in each quadrant
df_combined %>%
  count(quadrant, .drop = FALSE)

# Define color palette for quadrant figure
quadrant_colors <- c("Infection-enriched"  = "#5D69B1", "Infection-depleted" = "#919AC7", "Host-enriched"  = "#E58606",
                     "Spore-enriched" = "#52BCA3", "Not significant / NA" = "grey80")

df_plot <- df_combined %>%
  filter(!is.na(log2FC_inf_host), !is.na(log2FC_inf_spore))

# Quadrant plot for metabolites
p_quad <- ggplot(df_plot, aes(x = log2FC_inf_host, y = log2FC_inf_spore)) +
  geom_point(data = df_plot %>%filter(quadrant == "Not significant / NA"), shape = 21,fill = "grey80", color = "black", alpha = 0.5, size = 3) + # NA points are smaller
  geom_point(data = df_plot %>%filter(quadrant != "Not significant / NA"), aes(fill = quadrant),shape = 21, color = "black", alpha = 1, size = 4) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.5) + geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5) +
  scale_fill_manual(values = quadrant_colors,drop = FALSE) + 
  labs(x = expression(log[2]~"fold change (Infected vs. Host)"), y = expression(log[2]~"fold change (Infected vs. Spore)"), fill = "Feature classification") +
  theme_bw() + theme(text = element_text(size = 14), legend.position = "right", panel.grid.minor = element_blank())
p_quad
#ggsave(filename = "log2fold_all_4401.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 7, height = 4, dpi = 300)

# Subset to infection-enriched metabolites
infection_enriched <- df_combined %>%
  filter(quadrant == "Infection-enriched") %>%
  arrange(desc(pmin(log2FC_inf_host, log2FC_inf_spore)))

# Read in the SIRIUS/CANOPUS data to characterize significant metabolites
canopus <- read.csv("canopus_structure_summary.csv", check.names = FALSE) # File with chemical annotations
canopus <- canopus %>%
  mutate(feature = paste0("Metab", SIRIUS_mappingFeatureId)) # Add metabolite feature column

# Merge with limma results
infected_up_canopus <- infection_enriched %>%
  left_join(canopus, by = "feature")

# Focus on the subclass level
infected_up_canopus_filt <- infected_up_canopus %>% # Has to have probability > or equal to 0.5
  filter(`SIRIUS_ClassyFire#subclass Probability` >= 0.5, 
    !is.na(`SIRIUS_ClassyFire#subclass`))

# Basic plot at subclass level
class_counts <- infected_up_canopus_filt %>%
  filter(!is.na(`SIRIUS_ClassyFire#subclass`)) %>%
  count(`SIRIUS_ClassyFire#subclass`, sort = TRUE)

ggplot(class_counts, aes(x = reorder(`SIRIUS_ClassyFire#subclass`, n), y = n)) +
  geom_col() + coord_flip() + theme_bw() +
  labs(x = "CANOPUS ClassyFire subclass", y = "Number of infected-enriched features") +
  theme(text = element_text(size = 14))

# Zoom in on top 10 subclass assignments
class_counts_top <- infected_up_canopus_filt %>%
  filter(!is.na(`SIRIUS_ClassyFire#subclass`)) %>%
  count(`SIRIUS_ClassyFire#subclass`, sort = TRUE) %>%
  slice_head(n = 10)

# Plot top 10 for infection-enriched
ggplot(class_counts_top, aes(x = reorder(`SIRIUS_ClassyFire#subclass`, n), y = n)) +
  geom_col(fill = "#5D69B1", color = "black", linewidth = 0.25) + scale_y_continuous(limits = c(0, 20), expand = expansion(mult = c(0, 0))) +
  coord_flip() + theme_bw() + labs(x = "CANOPUS ClassyFire subclass", y = "Number of infected-enriched features") +
  theme(text = element_text(size = 14)) 
#ggsave(filename = "CANOPUS_bar_enriched.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 7, height = 4, dpi = 300)

# Build the annotation table for all treatments
quad_canopus <- df_combined %>%
  filter(quadrant %in% c("Infection-enriched", "Infection-depleted", "Host-enriched", "Spore-enriched")) %>%
  left_join(canopus, by = "feature") %>%
  filter(!is.na(`SIRIUS_ClassyFire#subclass`),`SIRIUS_ClassyFire#subclass` != "", !is.na(`SIRIUS_ClassyFire#subclass Probability`), `SIRIUS_ClassyFire#subclass Probability` >= 0.5) %>%
  mutate(quadrant = factor(quadrant, levels = c("Infection-enriched", "Infection-depleted", "Host-enriched", "Spore-enriched")))

# Check how many features received an assignment
quad_canopus %>%
  count(quadrant, name = "annotated_features")

# Export this table with assignments/results from the limma analysis
#write.csv(quad_canopus, "annotated_DEfeatures_CANOPUS.csv", row.names = FALSE)

# R Session information
sessionInfo()
