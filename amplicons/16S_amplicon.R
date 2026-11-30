## Code to process 16S rRNA data of bacteria exposed to labile DOM
# Updated 11/30/2026
# Sean R. Anderson

# Load packages
library(tidyverse)
library(vegan)
library(lmerTest)
library(qiime2R)
library(phyloseq)
library(emmeans)

# Load 16S taxonomy file and curate
taxonomy <- read_qza(file = "asv_taxa_144.qza")
tax_tab_16S <- taxonomy$data %>% # Convert to data frame, tab separate and rename taxa levels, and remove row with confidence values
  as.data.frame() %>%
  separate(Taxon, sep = ";", c("Domain","Kingdom", "Phylum", "Class", "Order", "Family", "Genus")) %>% 
  column_to_rownames("Feature.ID") %>%
  dplyr::select(-Confidence)
tax_tab_16S$Domain <- gsub("^.{0,3}", "", tax_tab_16S$Domain) # Clean up the taxonomy names for each level
tax_tab_16S$Kingdom <- gsub("^.{0,4}", "", tax_tab_16S$Kingdom)
tax_tab_16S$Phylum <- gsub("^.{0,4}", "", tax_tab_16S$Phylum)
tax_tab_16S$Class <- gsub("^.{0,4}", "", tax_tab_16S$Class)
tax_tab_16S$Order <- gsub("^.{0,4}", "", tax_tab_16S$Order)
tax_tab_16S$Family <- gsub("^.{0,4}", "", tax_tab_16S$Family)
tax_tab_16S$Genus <- gsub("^.{0,4}", "", tax_tab_16S$Genus)

# Load ASV count table
table <- read_qza(file = "table-16S.qza")
count_tab <- table$data %>%
  as.data.frame() # Convert to data frame

# Load in metadata file
metadata <- read.table("Sampleinfo_16S.txt", header = TRUE, row.names = 1, check.names = F, sep = "\t") 

# Merge into phyloseq object
ps <- phyloseq(tax_table(as.matrix(tax_tab_16S)), otu_table(count_tab, taxa_are_rows = T), sample_data(metadata))
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps))) # Rename ASVs to be sequential
ps_new = subset_taxa(ps, Order != "Chloroplast" | is.na(Order)) # The following are groups we want to filter out
ps_new = subset_taxa(ps_new, Family != "Mitochondria" | is.na(Family))
ps_new <- subset_taxa(ps_new, Phylum != "Unassigned")

# Remove the controls for now - extraction blank and NTC sample
ps_sub <- subset_samples(ps_new, Treatment != "Blank") # Remove controls

# Remove singleton ASVs from the dataset
ps_filt = filter_taxa(ps_sub, function(x) {sum(x) > 1}, prune = TRUE) # ASVs with total count of 1 across all samples removed

# Rarefy to even sampling depth - minimum number
ps_rare <- rarefy_even_depth(ps_filt, sample.size = min(sample_sums(ps_filt)), rngseed = 714, replace = TRUE, trimOTUs = TRUE, verbose = TRUE)

# Find the top 10 groups over all samples at the order level
order_16S <- tax_glom(ps_rare, taxrank = "Order")
order_16S <- transform_sample_counts(order_16S, function(x)100* x / sum(x)) # Transform to relative abundance
OTU <- otu_table(order_16S)
TAX <- tax_table(order_16S)[,"Order"]
Average <- as.data.frame(rowMeans(OTU)) # Estimate average abundance at the order level
names(Average) <- c("Mean") # Rename to mean
Table <- merge(TAX, Average, by = 0, all = TRUE) # View abundances at order level; inspect top groups to focus on for bar plot
Table$Row.names = NULL # Drop redundant row name column

# Plot relative abundance at the order level
barplot <- ps_rare %>%
  tax_glom(taxrank = "Order", NArm = FALSE) %>% # Agglomerate to order level
  transform_sample_counts(function(OTU) 100* OTU/sum(OTU)) %>% # Transform to relative abundance
  psmelt() %>% # Melt data
  group_by(Treatment, Time, Order) %>% # Group by treatment and time
  summarise(Abundance = mean(Abundance)) # Summarize at the mean

focus <- c("Cellulomonadales", "Burkholderiales", "Methylophilales", "Candidatus_Puniceispirillales", "Pseudomonadales", "Alteromonadales", "Cytophagales", "Candidatus_Pelagibacterales", "Rhodobacterales", "Flavobacteriales") # Focus on top 10 groups
barplot$Order <- ifelse(barplot$Order %in% focus, barplot$Order, "Others") # Others category for plotting
barplot_16S = barplot # Rename for clarity
barplot_16S$Order <- as.character(barplot_16S$Order) # Convert to character
barplot_16S$Time <- as.factor(barplot_16S$Time) # Convert to factor

p <- ggplot(data = barplot_16S, aes(x = Time, y = Abundance, fill = Order))
p$data$Order <- factor(p$data$Order, levels = c("Others", "Cellulomonadales", "Burkholderiales", "Methylophilales", "Candidatus_Puniceispirillales", "Pseudomonadales", "Alteromonadales", "Cytophagales", "Candidatus_Pelagibacterales", "Rhodobacterales", "Flavobacteriales")) # Set order of groups in the plot
p$data$Treatment <- factor(p$data$Treatment, levels = c("Natural", "Media", "Host", "Infected")) # Set order of treatments
p + geom_bar(aes(), stat = "identity", position = "fill", width = 0.9) +
  scale_y_continuous(expand = c(0, 0)) + geom_hline(yintercept = 0) + theme_bw() + 
  scale_fill_manual(values = rev(c("#0072B2", "#D55E00", "#009E73", "#E69F00", "#56B4E9", "#CC79A7", "#A5CFCC", "#F7CDA4", "#F0E442", "#332288", "#757575"))) +
  theme(axis.text.x=element_text(angle= 45,vjust = 1, hjust = 1)) + 
  theme(legend.position = "right") +  theme(text = element_text(size = 12)) + guides(fill=guide_legend(nrow = 14, ncol = 1)) + 
  facet_grid(~Treatment, scales = "free_x", space = "free_x") + labs(y = "Relative abundance (%)")
#ggsave(filename = "16S_barplot_new.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 10, height = 5, dpi = 150)

# Estimate alpha diversity
rich_16S <- estimate_richness(ps_rare, measures = c("Observed", "Shannon")) 
time = sample_data(ps_rare)$Time # Subset out time
treatment = sample_data(ps_rare)$Treatment # Subset out treatment
replicate = sample_data(ps_rare)$Replicate # Subset out replicate
rich_all <- data.frame(rich_16S, time, treatment, replicate) # Combine
rich_all$time<- as.factor(rich_all$time) # Convert to factor

# Plot Shannon diversity
p <- ggplot(rich_all, aes(x = time, y = Shannon, fill = treatment)) # Can repeat with observed richness
p$data$treatment <- factor(p$data$treatment, levels = c("Natural", "Media","Host", "Infected")) # Set order of treatments
p + geom_boxplot(outlier.shape = NA) + theme_bw() + 
  theme(text = element_text(size = 14)) + ylab("Shannon diversity") + theme(legend.position = "right") +
  scale_fill_manual(values = c("#A95AA1", "#85C0F9", "#E58606", "#5D69B1"))+
  geom_point(aes(fill = treatment), size =5, shape = 21, colour = "black", position = position_jitterdodge(0.4)) +
  theme(axis.text.x = element_text(angle = 45, hjust=1, color = "black")) +
  theme(axis.title.x = element_blank()) + facet_grid(~treatment, scales = "free_x", space = "free_x")
#ggsave(filename = "16S_shannon_new.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 10, height = 5, dpi = 150)

# Plot PCoA
ps_ord <- subset_samples(ps_rare, Treatment != "Media") # Remove the f/2 media control for now

ordu = ordinate(ps_ord, "PCoA", distance = "bray") # PCoA ordination based on Bray-Curtis
p = plot_ordination(ps_ord, ordu, color = "Treatment", shape = "Time")
p$data$Treatment <- factor(p$data$Treatment, levels = c("Natural", "Host", "Infected")) # Set order of treatments
p$data$Time <- as.factor(p$data$Time)
p$data$Treatment <- as.factor(p$data$Treatment)
p + theme_bw() + scale_colour_manual(values = c("#A95AA1", "#E58606", "#5D69B1")) + 
  scale_shape_manual(values = c(15:18)) + geom_point(size = 6)  + theme(text = element_text(size = 14)) 
#ggsave(filename = "16S_pca_new.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 5, height = 3, dpi = 150)

# Repeated measures PERMANOVA
ps_dom <- subset_samples(ps_rare, Treatment %in% c("Media", "Host", "Infected")) # Remove the natural community for now
metadata <- as(sample_data(ps_dom), "data.frame") # Subset metadata
metadata$Treatment = as.factor(metadata$Treatment) # Convert to factor
metadata$Time = as.factor(metadata$Time) # Convert to factor
metadata$Replicate = as.factor(metadata$Replicate) # Convert to factor

# Calculate Bray-Curtis dissimilarity among bacterial communities
bray_dom <- phyloseq::distance(ps_dom, method = "bray")

# Each replicate bottle was repeatedly sampled through time; creates a unique ID for each bottle
metadata$BottleID <- interaction(metadata$Treatment, metadata$Replicate, drop = TRUE)

# Test whether bacterial communities changed through time; permutations are restricted within each bottle so repeated samples from the same bottle are not treated as independent
set.seed(123)
perm_time <- adonis2(bray_dom ~ Time, data = metadata, permutations = 9999, strata = metadata$BottleID)
perm_time

# Test whether temporal changes differed among DOM treatments (treatment x time)
set.seed(123)
perm_interaction <- adonis2(bray_dom ~ Treatment * Time, data = metadata, permutations = 9999, strata = metadata$BottleID, by = "margin")
perm_interaction

# Significance of alpha diversity - linear mixed effects model
rich_all <- rich_all %>% # Set factor levels for plotting/model interpretation
  mutate(time = factor(time, levels = c("0", "6", "24", "48")), treatment = factor(treatment, levels = c("Natural", "Media", "Host", "Infected")))

# Exclude initial natural community from formal statistical tests (only sampled at T0)
rich_test <- rich_all %>%
  filter(treatment %in% c("Media", "Host", "Infected")) %>%
  droplevels()

# Create a unique ID for each repeatedly sampled bottle
rich_test$BottleID <- interaction(rich_test$treatment, rich_test$replicate, drop = TRUE)

# Linear mixed-effects models - Shannon diversity first
mod_shannon <- lmer(Shannon ~ treatment * time + (1 | BottleID), data = rich_test) # Random intercept for bottle accounts for repeated sampling of the same culture over time
anova(mod_shannon)

# Observed richness next
mod_observed <- lmer(Observed ~ treatment * time + (1 | BottleID), data = rich_test)
anova(mod_observed)

# Post hoc pairwise comparisons using estimated marginal means; Tukey adjustment controls for multiple pairwise comparisons
emm_shannon_time <- emmeans(mod_shannon, ~ time | treatment) # Changes through time within each treatment
pairs(emm_shannon_time, adjust = "tukey")

emm_obs_time <- emmeans(mod_observed, ~ time | treatment) # Same but for richness
pairs(emm_obs_time, adjust = "tukey")

# Treatment differences at each time point
emm_shannon_treat <- emmeans(mod_shannon, ~ treatment | time)
pairs(emm_shannon_treat, adjust = "tukey")

emm_obs_treat <- emmeans(mod_observed, ~ treatment | time)
pairs(emm_obs_treat, adjust = "tukey")

# Bulk bacteria concentrations over time via flow cytometry
fcm_bact <- read.csv("bacterial_fcm_data.csv", header = T, row.names = NULL, check.names = F, fileEncoding = "UTF-8-BOM") # Upload cell concentrations
rownames(fcm_bact) <- fcm_bact$Sample # Set row names
fcm_bact <- fcm_bact[ -c(1) ] # Remove duplicate first column

# Estimate sample means
bact_summary <- fcm_bact %>%
  group_by(Time, Treatment) %>%
  summarise(mean = mean(Cell_concentration_hbact, na.rm = TRUE), .groups = "drop")

# Plot bacterial dynamics over time for each treatment
p <- ggplot() + geom_point(data = fcm_bact, aes(x = Time, y = Cell_concentration_hbact, fill = Treatment), shape = 21, color = "black", size = 5,
  alpha = 1, position = position_jitter(width = 0.02, height = 0)) +
  geom_line(data = bact_summary, aes(x = Time, y = mean, color = Treatment, linetype = Treatment), linewidth = 1) +
  scale_fill_manual(values = c("Host" = "#E58606", "Infected" = "#5D69B1","Media" = "#85C0F9","Natural" = "#A95AA1"), labels = c("Host", "Infected", "Media", "Natural")) +
  scale_color_manual(values = c("Host" = "#E58606", "Infected" = "#5D69B1","Media" = "#85C0F9","Natural" = "#A95AA1"), labels = c("Host", "Infected", "Media", "Natural")) +
  scale_linetype_manual(values = c("Host" = "dashed", "Infected" = "dashed","Media" = "dashed", "Natural" = "dashed"), labels = c("Host", "Infected", "Media", "Natural")) +
  scale_y_continuous(limits = c(0, 2500000), breaks = seq(0, 2500000, by = 500000), expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(breaks = sort(unique(fcm_bact$Time))) +
  labs(x = "Time (d)", y = "Heterotrophic bacteria (cells/ml)") + theme_bw()
p
#ggsave(filename = "Hbact_dynamics.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 5, height = 3, dpi = 300)

# R Session information
sessionInfo()
