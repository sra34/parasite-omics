## Code for RNA-seq of bacteria exposed to labile DOM
# Updated 11/26/2026
# Author: Sean R. Anderson

# Load in R packages
library(tximport); library(readr)
library(DESeq2); library(tidyverse); library(purrr)
library(phyloseq); library(stringr); library(RColorBrewer)
library(fantaxtic); library(ggrastr); library(speedyseq); library(pheatmap)

# Set base data directory (update this path before running)
data_dir <- "/Users/seananderson/Documents/C-CoMP/Manuscript/github/rna"

# Define samples
samples <- c("T48_Host_A", "T48_Host_B", "T48_Host_C", "T48_Infected_A", 
             "T48_Infected_B", "T48_Infected_C", "T48_f2_A", "T48_f2_B")

sample_info <- tibble(Sample = samples, Treatment = c("Host", "Host", "Host", "Infected", "Infected", "Infected", "Media", "Media")) # Create df
sample_info$Treatment <- factor(sample_info$Treatment, levels = c("Media", "Host", "Infected")) # Convert to factor

# Import transcript abundances from Salmon
# NOTE: Salmon quantification files (quant.sf) and all other large data files required to run this script are archived on Zenodo: https://doi.org/10.5281/zenodo.24591770
# Download and extract to a local directory, then update data_dir at the top of this script
files <- file.path(data_dir, samples, "quant.sf") # Will search for these sample folders in the directory
names(files) <- samples # Name them

files # Sanity check to make sure these are the right files
txi <- tximport(files, type = "salmon", txOut = TRUE) # Import files
count_mat <- round(txi$counts) # Estimated counts for DESeq2/PCA
tpm_mat <- txi$abundance # TPM for transcript abundance/taxa plots

# Import taxonomy table from Kaiju and format
kaiju <- read_tsv(file.path(data_dir, "kaiju_full_named.tsv"), col_names = TRUE) # File on Zenodo
colnames(kaiju) <- c("status", "contig_id", "taxID", "score", "taxonomy") # Label column names
kaiju_new = kaiju %>% separate(taxonomy, sep = ";", c("Superkingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"))
kaiju_new$Superkingdom <- sub(".*\\s+", "", kaiju_new$Superkingdom) # Remove extra junk from the Superkingdom column
kaiju_sub = kaiju_new[,c(2,5:11)] # Subset the taxa table to just contig ID (for matching) and the lineages
tax_cols <- c("Superkingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species") # Subset out the column headers

# Clean up taxa table to remove cases where species were annotated but parent was not
kaiju_sub <- kaiju_sub %>%
  mutate(across(all_of(tax_cols), ~ na_if(str_trim(.x), ""))) %>%
  mutate(across(all_of(tax_cols), ~ na_if(.x, "NA"))) # If a parent rank is NA, set all finer ranks to NA; prevents cases where e.g. Species is annotated but Genus is not

for(i in seq_len(length(tax_cols)-1)){
  parent <- tax_cols[i]
  children <- tax_cols[(i+1):length(tax_cols)]
  missing_parent <- is.na(kaiju_sub[[parent]])
  kaiju_sub[missing_parent, children] <- NA
}

# Create a TPM table merged with taxonomy
tpm_df = as.data.frame(tpm_mat)
salmon_tpm <- tpm_df %>%
  rownames_to_column("contig_id") %>%
  mutate(contig_num = str_extract(contig_id, "(?<=k127_)\\d+")) # Extract numeric contig ID

merged_tpm <- salmon_tpm %>% # Merge based on contig ID
  left_join(kaiju_sub, by = "contig_id")

# PCA plot with VST counts
keep_samples <- sample_info %>% # Use only host and infected without media controls; can re-plot with media
  filter(Treatment %in% c("Host", "Infected")) %>%
  pull(Sample)

# Subset raw count matrix to those samples (host/infected)
count_hi <- count_mat[, keep_samples]

# Subset sample metadata to the same samples
sample_hi <- sample_info %>%
  filter(Sample %in% keep_samples) %>%
  column_to_rownames("Sample")

# Drop unused treatment levels
sample_hi$Treatment <- droplevels(sample_hi$Treatment)

# Create DESeq2 object
dds_pca <- DESeqDataSetFromMatrix(countData = count_hi, colData = sample_hi, design = ~ Treatment)

# Filter out very low contigs
dds_pca <- dds_pca[rowSums(counts(dds_pca)) >= 10, ] # Remove contigs with fewer than 10 total counts across samples

# Variance-stabilizing transformation
vsd <- vst(dds_pca, blind = TRUE)

# PCA of VST-transformed RNA data
pca_df <- plotPCA(vsd, intgroup = "Treatment", returnData = TRUE)
percentVar <- round(100 * attr(pca_df, "percentVar"), 1) # Estimate for % variance of axes
p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, fill = Treatment)) +
  geom_point(shape = 21, size = 5, color = "black") +
  scale_fill_manual(values = c("Host" = "#E58606", "Infected" = "#5D69B1")) +
  theme_bw() + labs(x = paste0("PC1 (", percentVar[1], "%)"), y = paste0("PC2 (", percentVar[2], "%)"), fill = NULL) +
  theme(text = element_text(size = 14),panel.grid.minor = element_blank())
p_pca
#ggsave(filename = "VST_pcoa.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 5, height = 3, dpi = 150)

# Stacked taxonomy bar plot at the order level
count_tab <- merged_tpm[, c(1:9)] # Subset TPM from the merged TPM table
rownames(count_tab) <- count_tab$contig_id # Makes the feature header be row names
count_tab <- count_tab[ -c(1) ] # Remove first column (duplicate)

tax_tab <- merged_tpm[, c(1, 11:17)] # Subset taxa columns from the TPM table
rownames(tax_tab) <- tax_tab$contig_id # Makes the feature header be row names
tax_tab <- tax_tab[ -c(1) ] # Remove first column (duplicate)

# Add metadata file that corresponds to samples
sample_info <- read.csv(file.path(data_dir, "metadata.csv"), header = T, row.names = NULL, check.names = F, fileEncoding = "UTF-8-BOM")
row.names(sample_info) <- sample_info[,1]
sample_info <- sample_info[,-1]

# Merge everything together into phyloseq object - similar thought process as with 16S data
ps <- phyloseq(tax_table(as.matrix(tax_tab)), otu_table(count_tab, taxa_are_rows = T), sample_data(sample_info)) 
ps_new <- subset_taxa(ps, Superkingdom !="Unassigned") # Remove any unassigned contigs
ps_new = name_na_taxa(ps_new) # Add an "unassigned" label to lowest annotation

# Find the top 10 order-level groups in the transcripts over all samples
order_16S <- tax_glom(ps_new, taxrank = "Order")
order_16S <- transform_sample_counts(order_16S, function(x)100* x / sum(x)) # Transform to relative abundance
OTU <- otu_table(order_16S)
TAX <- tax_table(order_16S)[,"Order"]
Average <- as.data.frame(rowMeans(OTU)) # Estimate average abundance at the order level
names(Average) <- c("Mean") # Rename to mean
Table <- merge(TAX, Average, by = 0, all = TRUE) # View abundances at order level; inspect top groups to focus on for bar plot
Table$Row.names = NULL # Drop redundant row name column

# Stacked bar plot at transcript order level
barplot <- ps_new %>%
  tax_glom(taxrank = "Order", NArm = FALSE) %>% # Agglomerate to order level
  transform_sample_counts(function(OTU) 100* OTU/sum(OTU)) %>% # Transform to relative abundance
  speedyseq::psmelt() %>% # Melt data
  group_by(Order, Sample, Treatment) %>% # Group by treatment
  summarise(Abundance = mean(Abundance)) # Summarize at the mean

focus <- c("Cytophagales", "Alteromonadales", "Rhodobacterales", "Flavobacteriales", "Oceanospirillales", "Burkholderiales", "Candidatus Pelagibacterales", "Unknown Gammaproteobacteria (Class)", "Unknown Alphaproteobacteria (Class)", "Cellvibrionales") # Focus on top 10 groups
barplot$Order <- trimws(barplot$Order) 
barplot$Order <- ifelse(barplot$Order %in% focus, barplot$Order, "Others") # Others category
barplot_16S = barplot # Rename data frame
barplot_16S$Order <- as.character(barplot_16S$Order) # Convert to character

p <- ggplot(data = barplot_16S, aes(x = Sample, y = Abundance, fill = Order))
p$data$Order <- factor(p$data$Order, levels = c("Others", "Unknown Gammaproteobacteria (Class)", "Unknown Alphaproteobacteria (Class)", "Cellvibrionales", "Burkholderiales", "Oceanospirillales", "Alteromonadales", "Cytophagales", "Candidatus Pelagibacterales", "Rhodobacterales", "Flavobacteriales")) # Set order of groups in the plot
p$data$Treatment <- factor(p$data$Treatment, levels = c("Media","Host", "Infected")) # Set order of treatments
p + geom_bar(aes(), stat="identity", position = "fill", width = 0.9)+
  scale_y_continuous(expand = c(0, 0))+  geom_hline(yintercept = 0) + theme_bw() + 
  scale_fill_manual(values = rev(c("#0072B2", "#D55E00", "#009E73","#E69F00", "#56B4E9", "#CC79A7", "#F0E442", "#F7CDA4", "#A5CFCC", "#332288" ,"#757575"))) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) + theme(legend.position = "right") + theme(text = element_text(size = 12)) +
  guides(fill = guide_legend(nrow = 14, ncol = 1)) + labs(y = "Relative abundance (%)") + facet_grid(~Treatment,scales = "free_x",space = "free_x") 
#ggsave(filename = "16S_metaT_barplot_new.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 10, height = 5, dpi = 150)

# Import eggnog annotation table with functional assignments
eggnog <- read.table(file.path(data_dir, "eggnog_clean.tsv"), sep = "\t", header = TRUE, quote = "", fill = TRUE, comment.char = "") # File on Zenodo
colnames(eggnog)[1] <- "contig_id" # Rename first column as contig ID to match other dfs
eggnog <- eggnog %>%
  mutate(contig_id = sub("^(k[0-9]+_[0-9]+).*", "\\1", contig_id)) # Format contig column

# Keep best eggnog hit per contig
egg_best <- eggnog %>%
  group_by(contig_id) %>%
  slice_max(order_by = score, n = 1, with_ties = FALSE) %>%
  ungroup()

eggnog_sub = egg_best[,c(1, 7:9, 21)] # Subset to the columns of interest

# Build large table that has counts, TPM, taxa, and function
count_df <- as.data.frame(count_mat) %>% # Raw counts table
  rownames_to_column("contig_id") %>%
  mutate(contig_num = str_extract(contig_id, "(?<=k127_)\\d+"))

# TPM table with renamed TPM columns
tpm_df_named <- as.data.frame(tpm_mat) %>%
  rownames_to_column("contig_id") %>%
  rename_with(~ paste0(.x, "_tpm"), all_of(samples))

# Merge them all 
merged_final <- count_df %>%
  left_join(kaiju_sub, by = "contig_id") %>% # left_join keeps all quantified contigs rather than only EggNOG-annotated contigs
  left_join(eggnog_sub, by = "contig_id") %>%
  left_join(tpm_df_named, by = "contig_id")

# Prepare to run DESeq2 on infected vs. host
count_cols <- c("T48_Host_A", "T48_Host_B", "T48_Host_C", "T48_Infected_A", "T48_Infected_B", "T48_Infected_C") # Focus on the host/infected treatments 

# Build DESeq count matrix
count_matrix <- merged_final %>%
  select(contig_id, all_of(count_cols)) %>%
  column_to_rownames("contig_id") %>%
  as.matrix() %>%
  round()

# Metadata must match count matrix columns
metadata <- data.frame(row.names = count_cols, Treatment = factor(c("Host", "Host", "Host", "Infected", "Infected", "Infected"), levels = c("Host", "Infected")))

# Build DESeq object
dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = metadata, design = ~ Treatment)

# Remove very low-count contigs
dds <- dds[rowSums(counts(dds)) >= 10, ]

# Run DESeq2
dds <- DESeq(dds)

# Raw DESeq2 results for padj/statistical significance
res <- results(dds, contrast = c("Treatment", "Infected", "Host"), alpha = 0.001) # Set the p-value; Benjamini-Hochberg adjustment by default

# Shrunken log2 fold changes for plotting/effect sizes
res_shrunk <- lfcShrink(dds, coef = "Treatment_Infected_vs_Host", type = "normal")

# Merge DESeq results with annotation table
res_raw_df <- as.data.frame(res) %>% # Raw result data frame
  rownames_to_column("contig_id") %>%
  rename(log2FoldChange_raw = log2FoldChange, lfcSE_raw = lfcSE, stat_raw = stat, pvalue_raw = pvalue, padj_raw = padj)

res_shrunk_df <- as.data.frame(res_shrunk) %>% # Shrunken LFC data frame
  rownames_to_column("contig_id") %>%
  select(contig_id, log2FoldChange_shrunk = log2FoldChange, lfcSE_shrunk = lfcSE)

# Final DESeq annotation table
res_annot <- res_raw_df %>%
  left_join(res_shrunk_df, by = "contig_id") %>%
  left_join(merged_final %>%
      select(contig_id, Superkingdom, Phylum, Class, Order, Family, Genus, Species,
      COG_category, Description, Preferred_name, PFAMs, ends_with("_tpm")) %>%
      distinct(), by = "contig_id") %>% # Removes duplicate contig rows that can arise from multiple EggNOG hits
      mutate(DE_direction = case_when(is.na(padj_raw) ~ "Not tested", 
      padj_raw < 0.001 & log2FoldChange_raw > 0 ~ "Higher in infected",
      padj_raw < 0.001 & log2FoldChange_raw < 0 ~ "Higher in host",
      TRUE ~ "Not significant")) # Label based on higher in infected/host filtrate or not significant

# Check DESeq summary
res_annot %>%
  count(DE_direction)

# Function to add in the broad COG categories to the DESeq table
assign_cog_broad <- function(x) {
  
  if(is.na(x) || x == "" || x == "-") return(NA_character_)
  
  letters <- strsplit(x, "")[[1]]
  
  broad_hits <- case_when(
    letters %in% c("J","A","K","L","B") ~ "INFORMATION STORAGE AND PROCESSING",
    letters %in% c("D","Y","V","T","M","N","Z","W","U","O") ~ "CELLULAR PROCESSES AND SIGNALING",
    letters %in% c("C","G","E","F","H","I","P","Q") ~ "METABOLISM",
    letters %in% c("R","S") ~ "POORLY CHARACTERIZED",
    TRUE ~ NA_character_
  )
  
  broad_hits <- unique(na.omit(broad_hits))
  
  if(length(broad_hits) == 1) {
    return(broad_hits)
  } else if(length(broad_hits) > 1) {
    return("MIXED COG CATEGORY")
  } else {
    return(NA_character_)
  }
}

# Add COG categories to the results table
res_annot <- res_annot %>%
  mutate(COG_category_clean = ifelse(is.na(COG_category) | COG_category == "" | COG_category == "-", NA, COG_category),
    COG_broad = sapply(COG_category_clean, assign_cog_broad))

# Identify the 10 bacterial orders contributing the largest number of significant differentially expressed contigs across both directions
top10_orders <- res_annot %>%
  filter(!is.na(Order), !is.na(padj_raw), padj_raw < 0.001) %>%
  count(Order, sort = TRUE) %>% # Count significant DE contigs per order
  slice_head(n = 10) # Retain the 10 orders with the most DE contigs

# MA plot with points filled based on the top 10 taxa groups at the order level
focus_orders <- top10_orders %>% # Define focal orders to color
  pull(Order)

# Color code for these 10 major taxa - used for all relevant downstream figures
order_colors <- c("Leptospirales" = "#332288", "Cytophagales" = "#E69F00", "Oceanospirillales" = "#CC79A7", "Balneolales" =  "#A5CFCC", "Pseudomonadales" = "#F7CDA4",
                  "Rhodobacterales" = "#D55E00", "Alteromonadales" = "#56B4E9", "Candidatus Pelagibacterales" = "#009E73", "Flavobacteriales" = "#0072B2",
                  "Nevskiales" = "#F0E442", "Unassigned" = "#BDBDBD", "Not significant" = "grey80", "Other significant" = "#757575", "Other" = "#757575")

# Prepare MA data frame colored by Order
ma_taxa_df <- res_annot %>% 
  filter(!is.na(baseMean),!is.na(log2FoldChange_shrunk)) %>%
  mutate(sig_status = case_when(!is.na(padj_raw) & padj_raw < 0.001 & abs(log2FoldChange_shrunk) > 1 ~ "Significant",TRUE ~ "Not significant"),
    Order_plot = case_when(sig_status == "Significant" & Order %in% focus_orders ~ Order,sig_status == "Significant" ~ "Other significant",
      TRUE ~ "Not significant"))

# Plot Order-colored MA plot
p_ma_taxa <- ggplot(ma_taxa_df, aes(x = baseMean, y = log2FoldChange_shrunk)) +
  geom_point(data = filter(ma_taxa_df, Order_plot == "Not significant"), aes(fill = Order_plot), shape = 21, color = "grey60", stroke = 0.1, alpha = 0.5, size = 3) + # Note: wrap each geom_point() in ggrastr::rasterise(..., dpi = 300) to reduce PDF file size if needed
  geom_point(data = filter(ma_taxa_df, Order_plot != "Not significant"), aes(fill = Order_plot), shape = 21, color = "black", alpha = 0.7, size = 4) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.5) +
  scale_x_log10() + coord_cartesian(ylim = c(-7, 10)) +
  scale_fill_manual(values = order_colors, drop = FALSE) +
  theme_bw() + labs(x = "Mean normalized counts", y = expression(shrunken~log[2]~fold~change), fill = "Order") +
  theme(text = element_text(size = 12), panel.grid.minor = element_blank(), panel.grid.major = element_line(color = "grey95"), legend.position = "right")
p_ma_taxa
#ggsave(filename = "MA_plot_new.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width =9, height = 5, dpi = 150)

# Define COG broad categories to keep
keep_cog <- c("METABOLISM", "CELLULAR PROCESSES AND SIGNALING", "INFORMATION STORAGE AND PROCESSING", "POORLY CHARACTERIZED")

# Count total tested contigs assigned to each focal Order
order_totals <- res_annot %>%
  filter(!is.na(Order), # Keep contigs with Order annotation
    !is.na(padj_raw), # Keep contigs tested by DESeq2
    Order %in% focus_orders) %>% # Focus on selected orders
    count(Order, name = "Total_tested_contigs")

# Count significantly infected-up contigs assigned to each focal Order
infected_up <- res_annot %>%
  filter(!is.na(Order), # Keep contigs with Order annotation
    !is.na(padj_raw), # Keep contigs tested by DESeq2
    Order %in% focus_orders, # Focus on selected Orders
    padj_raw < 0.001, # Significant DE
    log2FoldChange_raw > 0) %>% # Positive LFC = higher in infected
    count(Order, name = "Infected_up")

# Combine totals and infected-up counts
dumbbell_df <- order_totals %>%
  left_join(infected_up, by = "Order") %>%
  mutate(Infected_up = ifelse(is.na(Infected_up), 0, Infected_up),
  Percent_infected_up = 100 * Infected_up / Total_tested_contigs) %>%
  mutate(Order = factor(Order, levels = rev(focus_orders)))

# Inspect table
dumbbell_df %>%
  arrange(desc(Percent_infected_up))

# Order the groups for the plot
dumbbell_df <- dumbbell_df %>%
  arrange(Infected_up) %>%
  mutate(Order = factor(Order, levels = Order))

# Make dumbbell plot
p_dumbbell <- ggplot(dumbbell_df, aes(y = Order)) + 
  geom_segment(aes(x = Infected_up + 1, xend = Total_tested_contigs + 1, yend = Order), color = "grey70",
  linewidth = 0.8) + geom_point(aes(x = Total_tested_contigs + 1), size = 4, color = "grey40") +
  geom_point(aes(x = Infected_up + 1), size = 4, color = "#5D69B1") + scale_x_log10() + theme_bw() +
  labs(x = "Number of tested contigs, log10 scale", y = NULL) +
  theme(text = element_text(size = 12), panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
p_dumbbell
#ggsave(filename = "dumbbell_plot.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 5, height = 5, dpi = 150)

# Repeat same dumbbell plot but for host filtrate
host_up <- res_annot %>%
    filter(!is.na(Order), 
    !is.na(padj_raw), 
    Order %in% focus_orders, 
    padj_raw < 0.001, 
    log2FoldChange_raw < 0) %>% # Negative LFC = higher in host filtrate
    count(Order, name = "Host_up")

# Combine totals and host-up counts
dumbbell_df_host <- order_totals %>%
  left_join(host_up, by = "Order") %>%
  mutate(Host_up = ifelse(is.na(Host_up), 0, Host_up),
  Percent_host_up = 100 * Host_up / Total_tested_contigs) %>%
  mutate(Order = factor(Order, levels = rev(focus_orders)))

# Inspect table
dumbbell_df_host %>%
  arrange(desc(Percent_host_up))

# Order the groups for the plot
dumbbell_df_host <- dumbbell_df_host %>%
  arrange(Host_up) %>%
  mutate(Order = factor(Order, levels = Order))

# Make host dumbbell plot
p_dumbbell_host <- ggplot(dumbbell_df_host, aes(y = Order)) + geom_segment(
  aes(x = Host_up + 1, xend = Total_tested_contigs + 1, yend = Order), color = "grey70", linewidth = 0.8) +
  geom_point(aes(x = Total_tested_contigs + 1), size = 4, color = "grey40") +
  geom_point(aes(x = Host_up + 1), size = 4, color = "#E58606") +
  scale_x_log10() + theme_bw() + labs(x = "Number of tested contigs, log10 scale", y = NULL) +
  theme(text = element_text(size = 12), panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
p_dumbbell_host
#ggsave(filename = "dumbbell_plot_host.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 5, height = 5, dpi = 150)

# Taxonomic breakdown of host- and infection-derived filtrate via donut plots
donut_df <- res_annot  %>% # Build taxonomic composition table for DE contigs only
  filter(DE_direction %in% c("Higher in infected", "Higher in host"), !is.na(Order)) %>%
  mutate(DE_group = dplyr::recode(DE_direction,"Higher in infected" = "Infection-enriched", "Higher in host" = "Host-enriched")) # Change label names

# Collapse less abundant groups into "Other" category and calculate percentages
donut_summary <- donut_df %>%
  mutate(Order_plot = dplyr::if_else(Order %in% focus_orders, Order, "Other"), DE_group = factor(DE_group, levels = c("Host-enriched", "Infection-enriched"))) %>%
  count(DE_group, Order_plot, name = "n") %>%
  group_by(DE_group) %>%
  mutate(Percent = 100 * n / sum(n), label = paste0(round(Percent, 1), "%")) %>%
  ungroup() %>%
  mutate(Order_plot = factor(Order_plot,,levels = c("Other", "Nevskiales", "Balneolales", "Pseudomonadales", "Alteromonadales",
        "Oceanospirillales", "Leptospirales", "Cytophagales", "Candidatus Pelagibacterales", "Rhodobacterales", "Flavobacteriales")))

# Check table
donut_summary %>%
  arrange(DE_group, desc(n))

# Plot taxa breakdown via donut plots
p_donut <- ggplot(donut_summary, aes(x = 2, y = Percent, fill = Order_plot)) +
  geom_col(color = "black", linewidth = 0.15, width = 1) +
  coord_polar(theta = "y") + xlim(0.5, 2.5) + facet_wrap(~ DE_group, nrow = 1) +
  scale_fill_manual(values = order_colors, drop = FALSE) + labs(fill = "Order") + theme_void() +
  theme(strip.text = element_text(size = 12, face = "bold"), legend.position = "right", legend.title = element_text(size = 10),
  legend.text = element_text(size = 9), plot.margin = margin(2, 2, 2, 2))
p_donut
#ggsave(filename = "donut_plots.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 5, height = 5, dpi = 150)

# Detailed COG descriptions and single letter codes sourced from COG database: https://www.ncbi.nlm.nih.gov/research/cog
cog_map <- c("J" = "Translation, ribosomal structure and biogenesis",
             "A" = "RNA processing and modification",
             "K" = "Transcription",
             "L" = "Replication, recombination and repair",
             "B" = "Chromatin structure and dynamics",
             "D" = "Cell cycle control, cell division, chromosome partitioning",
             "Y" = "Nuclear structure",
             "V" = "Defense mechanisms",
             "T" = "Signal transduction mechanisms",
             "M" = "Cell wall/membrane/envelope biogenesis",
             "N" = "Cell motility",
             "Z" = "Cytoskeleton",
             "W" = "Extracellular structures",
             "U" = "Intracellular trafficking, secretion, and vesicular transport",
             "O" = "Posttranslational modification, protein turnover, chaperones",
             "C" = "Energy production and conversion",
             "G" = "Carbohydrate transport and metabolism",
             "E" = "Amino acid transport and metabolism",
             "F" = "Nucleotide transport and metabolism",
             "H" = "Coenzyme transport and metabolism",
             "I" = "Lipid transport and metabolism",
             "P" = "Inorganic ion transport and metabolism",
             "Q" = "Secondary metabolites biosynthesis, transport and catabolism",
             "R" = "General function prediction only",
             "S" = "Function unknown")

# Broad COG bins
broad_map <- list("INFORMATION STORAGE AND PROCESSING" =
                    c("J", "A", "K", "L", "B"),"CELLULAR PROCESSES AND SIGNALING" =
                    c("D", "Y", "V", "T", "M", "N", "Z", "W", "U", "O"),"METABOLISM" =
                    c("C", "G", "E", "F", "H", "I", "P", "Q"),"POORLY CHARACTERIZED" =
                    c("R", "S"))

# Convert the two maps into one look-up table
cog_key <- tibble(COG_letter = names(cog_map), COG_description = unname(cog_map)) %>% 
  mutate(COG_broad = map_chr(COG_letter,
            function(letter) {
            matched_group <- names(broad_map)[map_lgl(broad_map, ~ letter %in% .x)]
                                  if (length(matched_group) == 1) {
                                    matched_group
                                  } else {
                                    NA_character_}}))
cog_key

# Check the key to make sure it looks good
cog_key %>%
  count(COG_broad)

# Start fresh from the DE results data frame and add this COG key information
res_new <- res_annot %>%
  filter(!is.na(padj_raw), padj_raw < 0.001, !is.na(log2FoldChange_shrunk), log2FoldChange_shrunk != 0) %>%
  transmute(contig_id, padj_raw, log2FoldChange_shrunk, COG_category, Order, Preferred_name,
            direction = case_when(log2FoldChange_shrunk > 0 ~ "Higher in infected", log2FoldChange_shrunk < 0 ~ "Higher in host"))

# Confirm same DE totals as before
res_new %>%
  count(direction)

# Clean and classify the COG assignments
valid_cog_letters <- names(cog_map) # Pull recognized single-letter COG codes from cog_map
cog_assignments <- res_new %>%
  mutate(COG_clean = COG_category %>% # Standardize COG strings - fill blanks, uppercase, strip non-letter characters (numbers, dashes, spaces)
      replace_na("") %>%
      str_to_upper() %>%
      str_replace_all("[^A-Z]", ""),
    
# Extract only recognized COG letters
COG_letters = str_extract_all(COG_clean, paste0("[", paste0(valid_cog_letters, collapse = ""), "]")),
    
# Remove duplicated letters if a string somehow repeats one
    COG_letters = map(COG_letters,unique), n_COG = lengths(COG_letters),
    COG_assignment_type = case_when(n_COG == 0 ~ "Unassigned", n_COG == 1 ~ "Single", n_COG > 1  ~ "Multiple"))

# Check the filtering - should have less now that only considering single letters
cog_assignments %>%
  count(direction, COG_assignment_type)

# Retain single-letter COG assignments and join the key
cog_single <- cog_assignments %>%
  filter(COG_assignment_type == "Single") %>%
  mutate(COG_letter = map_chr(COG_letters, ~ .x[[1]])) %>%
  left_join(cog_key, by = "COG_letter")

# Verify the join worked
names(cog_single)
cog_single %>% # This should return no zeros
  filter(is.na(COG_description) | is.na(COG_broad)) %>%
  count(COG_letter)

# Check that each letter maps to one detailed and broad category
cog_single %>%
  distinct(COG_letter, COG_description, COG_broad) %>%
  arrange(COG_broad, COG_letter)

cog_single = as.data.frame(cog_single) # Convert to data frame
df_flat <- data.frame(lapply(cog_single, as.character), stringsAsFactors = FALSE) # Export for Table S6
#write.csv(df_flat, "COG_sig.csv", row.names = FALSE)

# Exclude poorly characterized categories from the main figure
cog_informative <- cog_single %>%
  filter(!COG_letter %in% c("R", "S")) # Exclude COGs R and S
cog_denominators <- cog_informative %>%
  count(direction, name = "total_informative_single_COG")
cog_denominators # This will be paired down but will be COGs that are assigned and have single letters

# Estimate counts and percentages
cog_summary <- cog_informative %>%
  count(COG_broad, COG_letter, COG_description, direction, name = "n") %>%
  complete(nesting(COG_broad, COG_letter, COG_description),
  direction = c("Higher in host", "Higher in infected"), fill = list(n = 0)) %>%
  group_by(direction) %>%
  mutate(denominator = sum(n), percent = 100 * n / denominator) %>%
  ungroup()

# Check that percent sums to 100
cog_summary %>%
  group_by(direction) %>%
  summarise(total_percent = sum(percent), .groups = "drop")

# Build faceted plot
broad_order <- c("METABOLISM", "CELLULAR PROCESSES AND SIGNALING", "INFORMATION STORAGE AND PROCESSING")

# Determine category order within each broad group
cog_order <- cog_summary %>%
  group_by(COG_broad, COG_letter, COG_description) %>%
  summarise(overall_percent = sum(percent), .groups = "drop") %>%
  arrange(factor(COG_broad, levels = broad_order), overall_percent) %>% # Sort within each broad group by abundance
  mutate(COG_label = paste0(COG_letter,": ", COG_description)) # Build combined label for axis

cog_plot_data <- cog_summary %>%
  mutate(COG_broad = factor(COG_broad, levels = broad_order),
         COG_label = paste0(COG_letter, ": ", COG_description),
         COG_label_ordered = tidytext::reorder_within(COG_label, percent, COG_broad, fun = sum ), # reorder_within sorts COG labels by percent within each facet 
         direction = factor(direction, levels = c("Higher in host", "Higher in infected")))

# Plot figure to show relative changes in major COGs between treatments
p_cog <- ggplot(cog_plot_data, aes(x = COG_label_ordered, y = percent, fill = direction)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.8, color = "black") +
  coord_flip() + facet_grid(COG_broad ~ ., scales = "free_y", space = "free_y") +
  tidytext::scale_x_reordered() +
  scale_fill_manual(values = c("Higher in host" = "#E58606", "Higher in infected" = "#5D69B1")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "COG-assigned DE transcripts (%)", fill = NULL) +
  theme_bw() + theme(legend.position = "top", panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), axis.text.y = element_text(size = 9))
p_cog
#ggsave(filename = "cog_assign_new.pdf", plot = last_plot(), device = "pdf", path = NULL, scale = 1, width = 6, height = 7, dpi = 150)

# Heatmaps of the major COG categories relatively higher in infected (COGs C, T, and M)
tpm_cols <- c("T48_Host_A_tpm", "T48_Host_B_tpm", "T48_Host_C_tpm", "T48_Infected_A_tpm", "T48_Infected_B_tpm", "T48_Infected_C_tpm")

# Join informative COG assignments back to DE results table
cog_lookup <- cog_informative %>%
  select(contig_id, COG_letter, COG_description, COG_broad)
cog_heat_source <- res_annot %>%
  left_join(cog_lookup, by = "contig_id")

# Select significant C, T, M and contigs
cog_heat_all <- cog_heat_source %>%
  filter(COG_letter %in% c("C", "T", "M"), 
         !is.na(padj_raw), padj_raw < 0.001, 
         !is.na(log2FoldChange_shrunk)) %>% # For ranking contigs by effect size within each COG
  mutate(abs_log2FC = abs(log2FoldChange_shrunk), DE_direction = case_when(log2FoldChange_shrunk > 0 ~ "Infection-enriched", log2FoldChange_shrunk < 0 ~ "Host-enriched", TRUE ~ "No change"), 
         Description_label = case_when(!is.na(Description) &
         Description != "" &
         Description != "-" ~ Description,
        !is.na(Preferred_name) &
         Preferred_name != "" &
         Preferred_name != "-" ~ Preferred_name, TRUE ~ contig_id),
         Description_label = Description_label %>% # Clean up label formatting: replace underscores with spaces and remove extra white space
           str_replace_all("_", " ") %>%
           str_squish())

# Check how many significant contigs are available
cog_heat_all %>%
  count(COG_letter, DE_direction)

# Select top 25 within each COG by their absolute log2FC
cog_top25 <- cog_heat_all %>%
  group_by(COG_letter) %>%
  arrange(desc(abs_log2FC), .by_group = TRUE) %>%
  slice_head(n = 25) %>%
  ungroup()

# Check selection
cog_top25 %>%
  count(COG_letter, DE_direction)

cog_top25 %>%
  count(COG_letter, Order, sort = TRUE) # Check order assignments

# Export label template for manual editing of short labels (for plotting)
cog_label_template <- cog_top25 %>%
  transmute(contig_id, COG_letter, COG_description, Order, DE_direction, log2FoldChange_shrunk, padj_raw,
            Description, Preferred_name, Short_label = Description_label)
#readr::write_csv(cog_label_template, "COG_CTM_top25_label_template.csv")

# Re-import edited short labels (nothing else changed)
cog_labels <- readr::read_csv(file.path(data_dir, "COG_CTM_top25_label_edited.csv"), show_col_types = FALSE) %>%
  mutate(Short_label = str_squish(Short_label))

# NOTE: COG_CTM_top25_label_edited.csv is a manually curated version of COG_CTM_top25_label_template.csv.
# short gene labels were edited by hand before reimporting here. Both files are included in the GitHub archive.

# Join edited labels back to top 25 contig table
cog_top_plot <- cog_top25 %>%
  select(-dplyr::any_of("Short_label")) %>%
  left_join(cog_labels %>%
  select(contig_id, Short_label), by = "contig_id") %>%
  mutate(Short_label = coalesce(Short_label, Description_label, contig_id),
         Order_plot = case_when(is.na(Order) |
                                  Order == "" |
                                  Order == "-" ~ "Unassigned",
                                TRUE ~ Order))

# Check that all labels came back correctly
cog_top_plot %>%
  select(contig_id, COG_letter, Short_label) %>%
  print(n = Inf)

# Build TPM matrix
mat <- cog_top_plot %>%
  select(dplyr::all_of(tpm_cols)) %>%
  as.matrix()
rownames(mat) <- cog_top_plot$contig_id

# Log-transform TPM values
mat_log <- log10(mat + 1)

# Row-wise z-score
mat_scaled <- t(scale(t(mat_log)))

# Remove any rows that cannot be scaled
keep_rows <- apply(mat_scaled, 1, function(x) all(is.finite(x)))
mat_scaled <- mat_scaled[keep_rows,, drop = FALSE]

# Keep metadata aligned with matrix
cog_top_plot <- cog_top_plot %>% 
  filter(contig_id %in% rownames(mat_scaled)) %>%
  arrange(match(contig_id, rownames(mat_scaled)))

# Cleaner sample names for heatmaps
colnames(mat_scaled) <- c("Host A", "Host B", "Host C", "Infected A", "Infected B", "Infected C")

# Treatment colors
treatment_colors <- c("Host" = "#E58606", "Infected" = "#5D69B1")

ann_colors <- list(Treatment = treatment_colors, Order = order_colors)

# Same z-score colors and breaks for all heatmaps
heat_colors <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(100)
heat_breaks <- seq(-2.5, 2.5, length.out = 101)

# Column annotation
ann_col <- data.frame(Treatment = factor(c("Host", "Host", "Host","Infected", "Infected", "Infected"),
                                         levels = c("Host", "Infected")), row.names = colnames(mat_scaled))

# Make heatmaps - focus on COGs C, T, and M - function to help build out these plots that wraps in pheatmap
make_cog_heatmap <- function(cog_letter, cog_top_plot, mat_scaled, ann_col, ann_colors,
                             heat_colors, heat_breaks, title_text) {
  meta <- cog_top_plot %>% filter(COG_letter == cog_letter)
  mat  <- mat_scaled[meta$contig_id, , drop = FALSE]
  rownames(mat) <- make.unique(meta$Short_label)
  ann_row <- data.frame(Order = meta$Order_plot, row.names = rownames(mat))
  ann_colors_sub <- ann_colors
  ann_colors_sub$Order <- ann_colors$Order[names(ann_colors$Order) %in% unique(meta$Order_plot)] # Subset annotation colors to only orders present in this heatmap
  pheatmap::pheatmap(mat, cluster_rows = TRUE, cluster_cols = FALSE,
                     color = heat_colors, breaks = heat_breaks,
                     annotation_row = ann_row, annotation_col = ann_col,
                     annotation_colors = ann_colors_sub,
                     show_rownames = TRUE, show_colnames = TRUE,
                     fontsize_row = 8, fontsize_col = 10, fontsize = 9,
                     angle_col = "45", border_color = NA,
                     treeheight_row = 30, treeheight_col = 0,
                     main = title_text)
}

# Plot each heatmap
p_C <- make_cog_heatmap("C", cog_top_plot, mat_scaled, ann_col, ann_colors, heat_colors, heat_breaks, "C (Energy production and conversion)")
p_T <- make_cog_heatmap("T", cog_top_plot, mat_scaled, ann_col, ann_colors, heat_colors, heat_breaks, "T (Signal transduction)")
p_M <- make_cog_heatmap("M", cog_top_plot, mat_scaled, ann_col, ann_colors, heat_colors, heat_breaks, "M (Cell wall/membrane biogenesis)")

# R Session information
sessionInfo()

