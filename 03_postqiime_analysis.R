#!/usr/bin/env Rscript
# =============================================================================
# 02_postqiime_analysis.R
#   read tracking | rarefaction | alpha diversity | beta diversity (4 metrics) |
#   taxonomic composition | NCBI-listed pathogen species | probiotic-type taxa |
#   targeted look-ups | classifier cross-check (SILVA, optional)
#
# Usage:  Rscript 02_postqiime_analysis.R config.R
# All study-specific settings live in config.R.
# =============================================================================
suppressPackageStartupMessages({
  library(tidyverse); library(vegan); library(phyloseq); library(ape); library(ggrepel)
})
cat("=================== 16S amplicon analysis started ================== \n")

# ---- configuration ---------------------------------------------------------
args     <- commandArgs(trailingOnly = TRUE)
cfg_file <- if (length(args) >= 1) args[1] else "config.R"
stopifnot("config file not found" = file.exists(cfg_file))
source(cfg_file)
`%||%` <- function(a, b) if (is.null(a)) b else a
resolve <- function(p) {
  if (is.null(p)) return(NULL)
  if (grepl("^(/|[A-Za-z]:|~)", p)) p else file.path(cfg$project_dir, p)
}
export_dir <- resolve(cfg$export_dir)
out_dir    <- resolve(cfg$out_dir)
dir.create(file.path(out_dir, "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
set.seed(cfg$seed)
ref_group <- cfg$reference_group

# ---- helpers ---------------------------------------------------------------
show <- function(p) if (interactive()) print(p)
# save_tab: if a file is locked (open in Excel / cloud sync) a "_NEW" copy is written instead
save_tab <- function(x, name) {
  f  <- file.path(out_dir, "tables", paste0(name, ".csv"))
  ok <- tryCatch({ write.csv(x, f, row.names = FALSE); TRUE },
                 error = function(e) FALSE, warning = function(w) FALSE)
  if (!ok) { f2 <- sub("\\.csv$", "_NEW.csv", f); write.csv(x, f2, row.names = FALSE)
  message("LOCKED: ", f, " -> saved as ", f2) }
}

# ---- publication-quality figure export -------------------------------

save_fig <- function(p, name, w = 8, h = 5) {
  
  fig_dir <- file.path(out_dir, "figures")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  
  # 1. High-resolution TIFF (600 DPI)
  ggsave(
    filename = file.path(fig_dir, paste0(name, ".tiff")),
    plot = p,
    width = w,
    height = h,
    units = "in",
    dpi = 600,
    device = "tiff",
    compression = "lzw",
    bg = "white",
    limitsize = FALSE
  )
  
  # 2. Vector PDF
  tryCatch(
    ggsave(
      filename = file.path(fig_dir, paste0(name, ".pdf")),
      plot = p,
      width = w,
      height = h,
      units = "in",
      device = cairo_pdf,
      bg = "white",
      limitsize = FALSE
    ),
    error = function(e) {
      message("PDF export failed for ", name, ": ", e$message)
    }
  )
  
  # 3. High-resolution PNG (300 DPI)
  ggsave(
    filename = file.path(fig_dir, paste0(name, ".png")),
    plot = p,
    width = w,
    height = h,
    units = "in",
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )
  
  message("Publication figures exported: ", name)
}

mat_to_df <- function(M, rn = "taxon") {
  d <- data.frame(rownames(M), M, check.names = FALSE, stringsAsFactors = FALSE)
  colnames(d)[1] <- rn; rownames(d) <- NULL; d
}
read_qiime_tsv <- function(f, ...) read.table(f, sep = "\t", header = TRUE, row.names = 1, skip = 1,
                                              comment.char = "", quote = "", check.names = FALSE, ...)

# ---- palettes (colour-blind friendly) ---------------------------------------
colors <- c("#E69F00","#56B4E9","#009E73","#F0E442","#0072B2","#D55E00","#CC79A7",
            "#332288","#117733","#44AA99","#88CCEE","#DDCC77","#CC6677","#AA4499",
            "#882255","#999933","#661100","#6699CC","#4D4D4D","#AA4466")
get_cols <- function(n) if (n <= length(colors)) colors[seq_len(n)] else colorRampPalette(colors)(n)
# GTDB-style Bacillota phyla in shades of orange so they read as one group
phylum_pal <- c(Bacillota_A = "#B35806", Bacillota_I = "#F1A340", Bacillota_C = "#FDD49E", Bacillota_B = "#7F3B08",
                Bacteroidota = "#56B4E9", Pseudomonadota = "#009E73", Actinomycetota = "#CC79A7",
                Verrucomicrobiota = "#0072B2", Methanobacteriota_A = "#332288",
                Patescibacteria = "#999999", Thermoplasmatota = "#44AA99")

# =============================================================================
## Import: feature table, taxonomy, metadata
# =============================================================================
otu <- read_qiime_tsv(file.path(export_dir, "feature-table_gg2", "feature-table.tsv"))    # GG2 closed-reference
asv <- read_qiime_tsv(file.path(export_dir, "dada2_table", "feature-table.tsv"))          # all DADA2 ASVs
taxonomy <- read.table(file.path(export_dir, "taxonomy_gg2", "taxonomy.tsv"), sep = "\t",
                       header = TRUE, row.names = 1, quote = "", comment.char = "")

metadata <- read.table(resolve(cfg$metadata_file), sep = "\t", header = TRUE, row.names = 1,
                       comment.char = "", quote = "", check.names = FALSE, stringsAsFactors = FALSE)
metadata <- metadata[!grepl("^#q2:types", rownames(metadata)), , drop = FALSE]   # drop QIIME2 type row
metadata$sample <- rownames(metadata)
grp_levels <- cfg$group_order[cfg$group_order %in% metadata[[cfg$group_col]]]
metadata$sample_group <- factor(metadata[[cfg$group_col]], levels = grp_levels)
stopifnot("sample labels in group_col must be unique (one sample per label)" = !anyDuplicated(metadata$sample_group),
          "reference_group not found in metadata" = ref_group %in% grp_levels,
          "some metadata samples are not in the feature table" = all(metadata$sample %in% colnames(otu)),
          "some samples have no group label" = !anyNA(metadata$sample_group))
metadata$days_since_start <- as.numeric(metadata[[cfg$days_col]])
metadata$run <- if (!is.null(cfg$run_col)) as.character(metadata[[cfg$run_col]]) else "Run 1"
metadata$collection_date <- if (!is.null(cfg$date_col)) as.Date(metadata[[cfg$date_col]], format = cfg$date_format) else NA
metadata <- metadata[order(metadata$sample_group), c("sample","sample_group","run","collection_date","days_since_start")]
save_tab(metadata[, colSums(!is.na(metadata)) > 0], "Table_sampling_timeline")

grp    <- setNames(as.character(metadata$sample_group), metadata$sample)   # sample id -> group label
run_of <- setNames(metadata$run, as.character(metadata$sample_group))      # group label -> sequencing run
multi_run <- length(unique(metadata$run)) > 1
others <- setdiff(grp_levels, ref_group)
pal_pool <- c("#D55E00","#E69F00","#56B4E9","#0072B2","#CC79A7","#F0E442","#332288","#882255")
group_cols <- setNames(c("#009E73", rep_len(pal_pool, length(others))), c(ref_group, others))

otu <- as.matrix(otu); storage.mode(otu) <- "numeric"; otu <- round(otu)[, metadata$sample]
asv <- as.matrix(asv); storage.mode(asv) <- "numeric"; asv <- asv[, metadata$sample]

depth <- cfg$depth %||% min(colSums(otu))
stopifnot("rarefaction depth exceeds the smallest library" = depth <= min(colSums(otu)))
cat("Rarefaction depth:", depth, "\n")

# =============================================================================
## Taxonomy: split lineage strings into ranks
# =============================================================================
tax <- taxonomy %>% select(Taxon) %>%
  separate(Taxon, c("Kingdom","Phylum","Class","Order","Family","Genus","Species"), ";\\s*",
           fill = "right", extra = "drop")
tax_raw <- data.frame(row.names = rownames(taxonomy),
                      Kingdom = str_remove(tax$Kingdom, "^d__|^k__"), Phylum = str_remove(tax$Phylum, "^p__"),
                      Class = str_remove(tax$Class, "^c__"), Order = str_remove(tax$Order, "^o__"),
                      Family = str_remove(tax$Family, "^f__"), Genus = str_remove(tax$Genus, "^g__"),
                      Species = str_remove(tax$Species, "^s__"), stringsAsFactors = FALSE)
tax_raw[is.na(tax_raw)] <- ""
stopifnot(all(rownames(otu) %in% rownames(tax_raw)))
tax_raw <- tax_raw[rownames(otu), ]

combined <- data.frame(rownames(otu), tax_raw, otu, check.names = FALSE, stringsAsFactors = FALSE)
colnames(combined) <- c("Feature", colnames(tax_raw), paste0(metadata$sample_group, "_", metadata$sample))
save_tab(combined, "Combined_feature_taxonomy_table")

# ---- Name harmonisation ------------------------------------------------------
# Greengenes2 uses GTDB names with numeric suffixes (Bacteroides_H_857956) and letter
# suffixes (Enterococcus_B). Numeric suffixes are removed. Letter suffixes are removed
# ONLY at genus/species level for figures (Enterococcus_A/B/D/H -> Enterococcus, i.e. several
# GTDB genera are merged). Original names are kept in Genus_GG2 / Species_GG2.
# Phyla keep their letters because Bacillota_A/_B/_C/_I are distinct GTDB phyla.
strip_num <- function(x) gsub("_[0-9]+(?=\\s|$)", "", x, perl = TRUE)
strip_let <- function(x) gsub("_[A-Z]{1,2}(?=\\s|$)", "", x, perl = TRUE)
tax.clean <- as.data.frame(lapply(tax_raw, strip_num), stringsAsFactors = FALSE)
rownames(tax.clean) <- rownames(tax_raw)
for (i in 2:7) {                                   # empty ranks -> "Unclassified <higher rank>"
  blank <- tax.clean[, i] == ""
  prev  <- tax.clean[blank, i - 1]
  tax.clean[blank, i] <- ifelse(grepl("^Unclassified", prev), prev, paste("Unclassified", prev))
}
tax.clean$Genus_GG2   <- tax.clean$Genus
tax.clean$Species_GG2 <- tax.clean$Species
tax.clean$Genus       <- strip_let(tax.clean$Genus)
tax.clean$Species     <- strip_let(tax.clean$Species)
tax.clean$feature     <- rownames(tax.clean)

# =============================================================================
## Tree and phyloseq object
# =============================================================================
tree <- read.tree(file.path(export_dir, "tree_gg2ref", "tree.nwk"))   # GG2 reference tree, pruned
if (!is.rooted(tree)) stop("Tree is not rooted")
common <- Reduce(intersect, list(rownames(otu), rownames(tax.clean), tree$tip.label))
cat("Features in table / taxonomy / tree / shared:", nrow(otu), nrow(tax.clean), length(tree$tip.label), length(common), "\n")
stopifnot(length(common) == nrow(otu))
tree <- keep.tip(tree, common); otu <- otu[common, ]; tax.clean <- tax.clean[common, ]
otu_t <- t(otu)                                    # samples x features
ps <- phyloseq(otu_table(otu, taxa_are_rows = TRUE), tax_table(as.matrix(tax.clean)),
               sample_data(metadata), tree)
print(ps)

# =============================================================================
## Read tracking (raw -> cutadapt -> DADA2 -> Greengenes2 mapping)
# =============================================================================
raw  <- read.delim(file.path(export_dir, "demux_raw", "per-sample-fastq-counts.tsv"), check.names = FALSE)
trim <- read.delim(file.path(export_dir, "demux_trimmed", "per-sample-fastq-counts.tsv"), check.names = FALSE)
st   <- read.delim(file.path(export_dir, "dada2_stats", "stats.tsv"), check.names = FALSE)
st   <- st[!grepl("^#", st[[1]]), ]
get_stat <- function(col) as.numeric(st[[col]][match(metadata$sample, st[[1]])])
track <- data.frame(
  sample_group = as.character(metadata$sample_group), run = metadata$run,
  raw_pairs = raw[[2]][match(metadata$sample, raw[[1]])],
  after_cutadapt = trim[[2]][match(metadata$sample, trim[[1]])],
  dada2_filtered = get_stat("filtered"), dada2_merged = get_stat("merged"),
  dada2_nonchimeric = get_stat("non-chimeric"),
  after_gg2_mapping = as.numeric(colSums(otu)[metadata$sample]), stringsAsFactors = FALSE)
track$pct_unmapped_of_nonchim <- round(100 * (1 - track$after_gg2_mapping / track$dada2_nonchimeric), 2)
track$pct_final_of_raw        <- round(100 * track$after_gg2_mapping / track$raw_pairs, 1)
print(track); save_tab(track, "Table_read_tracking")

steps <- c("raw_pairs","after_cutadapt","dada2_filtered","dada2_merged","dada2_nonchimeric","after_gg2_mapping")
p_track <- track %>% pivot_longer(all_of(steps), names_to = "step", values_to = "reads") %>%
  group_by(sample_group) %>% mutate(pct_raw = 100 * reads / reads[step == "raw_pairs"]) %>% ungroup() %>%
  mutate(step = factor(step, levels = steps), sample_group = factor(sample_group, levels = grp_levels)) %>%
  ggplot(aes(step, pct_raw, colour = sample_group, group = sample_group)) +
  geom_line() + geom_point(size = 2.5) + scale_colour_manual(values = group_cols) +
  labs(x = NULL, y = "Reads retained (% of raw pairs)", colour = NULL, title = "Read retention through the pipeline") +
  theme_classic() + theme(axis.text.x = element_text(angle = 35, hjust = 1))
show(p_track); save_fig(p_track, "FigS_read_tracking", 7, 4.5)

unclassified_pct <- function(rank) {
  u <- grepl("^Unclassified", tax.clean[[rank]])
  c(features = round(100 * mean(!u), 1), reads = round(100 * sum(otu_t[, !u]) / sum(otu_t), 1))
}
methods_numbers <- c(
  sprintf("DADA2 ASVs: %d", nrow(asv)),
  sprintf("Greengenes2 closed-reference features (97%%): %d", nrow(otu)),
  sprintf("Unmapped reads: %.2f-%.2f%% of non-chimeric reads per sample",
          min(track$pct_unmapped_of_nonchim), max(track$pct_unmapped_of_nonchim)),
  sprintf("Rarefaction depth: %d (minimum post-GG2 depth = %d)", depth, min(rowSums(otu_t))))
for (r in c("Phylum","Class","Order","Family","Genus","Species")) {
  x <- unclassified_pct(r)
  methods_numbers <- c(methods_numbers, sprintf("Classified at %s: %.1f%% of features, %.1f%% of reads", r, x[1], x[2]))
}
writeLines(methods_numbers, file.path(out_dir, "tables", "methods_numbers.txt"))
cat(paste(methods_numbers, collapse = "\n"), "\n")

# ASVs that did not map to Greengenes2 (for the supplement)
unmatched_file <- file.path(export_dir, "unmatched_table", "feature-table.tsv")
if (file.exists(unmatched_file)) {
  um <- as.matrix(read_qiime_tsv(unmatched_file))[, metadata$sample, drop = FALSE]
  um_tbl <- data.frame(ASV = rownames(um), um, total_reads = rowSums(um), check.names = FALSE)
  colnames(um_tbl)[seq_len(nrow(metadata)) + 1] <- as.character(metadata$sample_group)
  um_tbl <- um_tbl[order(-um_tbl$total_reads), ]
  save_tab(um_tbl, "TableS_unmatched_ASVs")
  cat("Unmatched ASVs:", nrow(um_tbl), "| reads per sample:", paste(colSums(um), collapse = ", "), "\n")
}

# =============================================================================
## Rarefaction curves (un-rarefied data)
# =============================================================================
rare_data <- data.frame()
for (s in rownames(otu_t)) {
  tot <- sum(otu_t[s, ])
  d1  <- sort(unique(c(seq(1000, tot, by = 2000), tot)))
  obs <- suppressWarnings(sapply(d1, function(k) as.numeric(rarefy(otu_t[s, , drop = FALSE], k))))
  d2  <- unique(round(seq(2000, tot, length.out = 15)))
  shn <- suppressWarnings(sapply(d2, function(k)
    mean(replicate(5, diversity(rrarefy(otu_t[s, , drop = FALSE], k), "shannon")))))
  rare_data <- rbind(rare_data, data.frame(sample = s, depth = d1, metric = "Observed features", value = obs),
                     data.frame(sample = s, depth = d2, metric = "Shannon", value = shn))
}
rare_data$sample_group <- factor(grp[rare_data$sample], levels = grp_levels)
p_rarefaction <- ggplot(rare_data, aes(depth, value, colour = sample_group)) +
  geom_line(linewidth = 0.8) + geom_vline(xintercept = depth, linetype = "dashed") +
  facet_wrap(~ metric, scales = "free_y") + scale_colour_manual(values = group_cols) +
  labs(x = "Reads per sample", y = NULL, colour = NULL, title = "Rarefaction curves") + theme_classic()
show(p_rarefaction); save_fig(p_rarefaction, "FigS_rarefaction_curves", 8, 4)

set.seed(cfg$seed)
ps.rarefied <- rrarefy(otu_t, sample = depth)      # one rarefied table for composition and distances

# =============================================================================
## Alpha diversity (mean of repeated rarefactions; SD reflects subsampling only)
# =============================================================================
alpha_metrics <- function(m) {
  S <- rowSums(m > 0); H <- diversity(m, "shannon")
  data.frame(sample = rownames(m), Observed = S,
             Chao1 = suppressWarnings(as.numeric(estimateR(m)["S.chao1", ])),
             Shannon = H, Simpson = diversity(m, "simpson"),   # Simpson 1-D = diversity, not evenness
             Pielou = H / log(S), Goods = 1 - rowSums(m == 1) / rowSums(m), stringsAsFactors = FALSE)
}
run_alpha <- function(d, nrep) do.call(rbind, lapply(seq_len(nrep), function(i) {
  a <- alpha_metrics(rrarefy(otu_t, sample = d)); a$rep <- i; a }))
summarise_alpha <- function(a) {
  a %>% pivot_longer(c(Observed, Chao1, Shannon, Simpson, Pielou, Goods), names_to = "metric", values_to = "value") %>%
    group_by(sample, metric) %>% summarise(mean = mean(value), sd = sd(value), .groups = "drop") %>%
    left_join(metadata, by = "sample")
}
digits <- c(Observed = 0, Chao1 = 0, Shannon = 2, Simpson = 3, Pielou = 3, Goods = 4)
make_table2 <- function(asum, d) {
  asum$txt <- mapply(function(m, mt) sprintf(paste0("%.", digits[[mt]], "f"), m), asum$mean, asum$metric)
  wide <- asum %>% select(sample_group, metric, txt) %>% pivot_wider(names_from = metric, values_from = txt) %>%
    arrange(sample_group)
  idx <- match(wide$sample_group, metadata$sample_group)
  wide$days_since_start <- metadata$days_since_start[idx]
  wide$reads_after_GG2  <- as.numeric(colSums(otu)[metadata$sample[idx]])
  wide$rarefied_depth   <- d
  wide$sample_group     <- as.character(wide$sample_group)
  wide[, c("sample_group","days_since_start","reads_after_GG2","rarefied_depth","Observed","Chao1","Shannon","Simpson","Pielou")]
}
alpha_sum <- summarise_alpha(run_alpha(depth, cfg$n_reps))
table2 <- make_table2(alpha_sum, depth)
cat("\n===== Alpha diversity (mean of", cfg$n_reps, "rarefactions) =====\n"); print(as.data.frame(table2))
cat("Max SD across rarefactions (subsampling only):\n")
print(alpha_sum %>% group_by(metric) %>% summarise(max_sd = max(sd)) %>% as.data.frame())
save_tab(table2, "Table2_alpha_diversity")
save_tab(alpha_sum %>% mutate(sample_group = as.character(sample_group)) %>% select(sample_group, metric, mean, sd),
         "Table2_alpha_diversity_numeric")
if (!is.null(cfg$sens_depth) && cfg$sens_depth < depth) {
  save_tab(make_table2(summarise_alpha(run_alpha(cfg$sens_depth, cfg$n_reps)), cfg$sens_depth),
           paste0("TableS_alpha_sensitivity_", cfg$sens_depth / 1000, "k"))
}
p_alpha <- alpha_sum %>% filter(metric %in% c("Chao1","Shannon","Simpson","Pielou")) %>%
  mutate(metric = factor(metric, levels = c("Chao1","Shannon","Simpson","Pielou"),
                         labels = c("Chao1 richness","Shannon","Simpson (1 - D)","Pielou's evenness"))) %>%
  ggplot(aes(days_since_start, mean, colour = sample_group)) +
  geom_line(data = ~ filter(.x, sample_group != ref_group), aes(group = 1), colour = "grey50") +
  geom_point(size = 3.5) +
  geom_text_repel(aes(label = sample_group), size = 3, show.legend = FALSE, min.segment.length = 0) +
  facet_wrap(~ metric, scales = "free_y", nrow = 2) +
  scale_x_continuous(expand = expansion(mult = 0.1)) + scale_y_continuous(expand = expansion(mult = 0.15)) +
  scale_colour_manual(values = group_cols) +
  labs(x = "Days since first patient sample", y = NULL, colour = NULL, title = "Alpha diversity") + theme_bw()
show(p_alpha); save_fig(p_alpha, "Fig_alpha_diversity", 9, 7)

# =============================================================================
## Beta diversity: weighted/unweighted UniFrac, Bray-Curtis, Aitchison
# =============================================================================
clr_mat <- function(m, pc = 0.5) { x <- log(m + pc); x - rowMeans(x) }    # CLR with pseudocount
get_dists <- function(m) {
  p <- phyloseq(otu_table(m, taxa_are_rows = FALSE), phy_tree(tree))
  list(wunifrac = as.matrix(UniFrac(p, weighted = TRUE, normalized = TRUE)),
       unifrac  = as.matrix(UniFrac(p, weighted = FALSE)),
       bray     = as.matrix(vegdist(m, "bray")))
}
pairs_df <- function(M, metric) {
  M <- M[metadata$sample, metadata$sample]; idx <- which(upper.tri(M), arr.ind = TRUE)
  data.frame(metric = metric, a = unname(grp[rownames(M)[idx[, 1]]]), b = unname(grp[colnames(M)[idx[, 2]]]),
             dist = M[idx], stringsAsFactors = FALSE)
}
dist_list <- get_dists(ps.rarefied)
dist_list$aitchison <- as.matrix(dist(clr_mat(otu_t)))        # Euclidean on CLR (un-rarefied counts)
metric_names  <- c(wunifrac = "Weighted UniFrac (normalised)", unifrac = "Unweighted UniFrac",
                   bray = "Bray-Curtis", aitchison = "Aitchison (CLR, pseudocount 0.5)")
metric_labels <- c(wunifrac = "Weighted UniFrac", unifrac = "Unweighted UniFrac",
                   bray = "Bray-Curtis", aitchison = "Aitchison")

# Cross-check against the (un-normalised) weighted UniFrac exported from QIIME2
qiime_wu <- file.path(export_dir, "weighted_unifrac", "distance-matrix.tsv")
if (file.exists(qiime_wu)) {
  q  <- as.matrix(read.delim(qiime_wu, row.names = 1, check.names = FALSE))[metadata$sample, metadata$sample]
  pu <- phyloseq(otu_table(ps.rarefied, taxa_are_rows = FALSE), phy_tree(tree))
  un <- as.matrix(UniFrac(pu, weighted = TRUE, normalized = FALSE))[metadata$sample, metadata$sample]
  cat("\nCorrelation QIIME2 vs R weighted UniFrac (un-normalised):", round(cor(q[upper.tri(q)], un[upper.tri(un)]), 4), "\n")
}
pairs_all <- do.call(rbind, lapply(names(dist_list), function(nm) pairs_df(dist_list[[nm]], nm)))

for (nm in names(dist_list)) {
  M <- dist_list[[nm]][metadata$sample, metadata$sample]
  dimnames(M) <- list(unname(grp[rownames(M)]), unname(grp[colnames(M)]))
  save_tab(mat_to_df(round(M, 3), "sample"), paste0("Table_distance_matrix_", nm))
}
wide_pairs <- pairs_all %>% mutate(pair = paste(a, b, sep = " vs "), metric = unname(metric_names[metric])) %>%
  select(pair, metric, dist) %>% pivot_wider(names_from = metric, values_from = dist) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))
cat("\n===== All pairwise distances =====\n"); print(as.data.frame(wide_pairs))
save_tab(wide_pairs, "TableS_pairwise_distances_all_metrics")

# Within-run vs between-run distances: a check for sequencing-run (batch) effects
if (multi_run) {
  wb <- pairs_all %>%
    mutate(pair = paste(a, b, sep = " vs "), comparison = ifelse(run_of[a] == run_of[b], "within-run", "between-run"),
           metric = unname(metric_names[metric])) %>%
    select(pair, comparison, metric, dist) %>% pivot_wider(names_from = metric, values_from = dist) %>%
    mutate(across(where(is.numeric), ~ round(.x, 3))) %>% arrange(comparison, pair)
  cat("\n===== Pairwise distances: within-run vs between-run =====\n"); print(as.data.frame(wb))
  save_tab(wb, "TableS_pairwise_distances_within_vs_between_run")
}

# Distance of each non-reference sample from the reference sample
dist_hr <- pairs_all %>% filter(a == ref_group | b == ref_group) %>%
  mutate(sample_group = ifelse(a == ref_group, b, a)) %>%
  left_join(data.frame(sample_group = as.character(metadata$sample_group), days_since_start = metadata$days_since_start),
            by = "sample_group") %>% arrange(metric, days_since_start)
cat("\n===== Distance to reference =====\n"); print(as.data.frame(dist_hr[, c("metric","sample_group","days_since_start","dist")]))
save_tab(dist_hr[, c("metric","sample_group","days_since_start","dist")], "Table_distance_to_HR")

# Stability of distances to random subsampling
stab <- do.call(rbind, lapply(seq_len(cfg$n_reps_beta), function(i) {
  dl <- get_dists(rrarefy(otu_t, sample = depth))
  do.call(rbind, lapply(names(dl), function(nm) { x <- pairs_df(dl[[nm]], nm); x$rep <- i; x }))
}))
stab_sum <- stab %>% group_by(metric, a, b) %>% summarise(mean = mean(dist), sd = sd(dist), .groups = "drop")
save_tab(stab_sum, "TableS_pairwise_distances_rarefaction_stability")
cat("Max SD of any pairwise distance across", cfg$n_reps_beta, "rarefactions:", round(max(stab_sum$sd), 4), "\n")

# Aitchison distance to reference with different pseudocounts
pat_ids <- metadata$sample[metadata$sample_group != ref_group]
ref_id  <- metadata$sample[metadata$sample_group == ref_group]
aitch_pc <- sapply(c(0.1, 0.5, 1), function(pc) as.matrix(dist(clr_mat(otu_t, pc)))[pat_ids, ref_id])
rownames(aitch_pc) <- grp[rownames(aitch_pc)]; colnames(aitch_pc) <- paste0("pseudocount_", c(0.1, 0.5, 1))
cat("\nAitchison distance to reference by pseudocount:\n"); print(round(aitch_pc, 1))
save_tab(data.frame(sample_group = rownames(aitch_pc), round(aitch_pc, 2)), "TableS_Aitchison_pseudocount_sensitivity")

# PCoA (descriptive only with a handful of samples)
pcoa_df <- data.frame()
for (nm in names(dist_list)) {
  Mx <- dist_list[[nm]][metadata$sample, metadata$sample]
  pc <- cmdscale(as.dist(Mx), k = 2, eig = TRUE)
  pct <- 100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0])
  pcoa_df <- rbind(pcoa_df, data.frame(metric = nm, sample = rownames(pc$points), PCo1 = pc$points[, 1], PCo2 = pc$points[, 2],
                                       panel = sprintf("%s\nPCo1 %.1f%%, PCo2 %.1f%%", unname(metric_labels[nm]), pct[1], pct[2]),
                                       stringsAsFactors = FALSE))
}
pcoa_df$sample_group <- factor(grp[pcoa_df$sample], levels = grp_levels)
pcoa_df$run   <- unname(run_of[as.character(pcoa_df$sample_group)])
pcoa_df$panel <- factor(pcoa_df$panel, levels = unique(pcoa_df$panel))
save_tab(pcoa_df %>% mutate(sample_group = as.character(sample_group)), "Table_PCoA_coordinates")
p_pcoa <- ggplot(pcoa_df, aes(PCo1, PCo2, colour = sample_group)) +
  geom_point(size = 3.5) + geom_text_repel(aes(label = sample_group), size = 3, show.legend = FALSE, min.segment.length = 0) +
  facet_wrap(~ panel, scales = "free") +
  scale_x_continuous(expand = expansion(mult = 0.12)) + scale_y_continuous(expand = expansion(mult = 0.15)) +
  scale_colour_manual(values = group_cols) +
  labs(colour = NULL, title = "Beta-diversity PCoA based on four distance metrics") + theme_bw()
show(p_pcoa); save_fig(p_pcoa, "Fig4_PCoA_four_metrics", 9, 7)

lv_metric <- c("wunifrac","unifrac","bray","aitchison")
hr_labels <- c(wunifrac = "Weighted UniFrac\n(normalised, 0\u20131)", unifrac = "Unweighted UniFrac\n(0\u20131)",
               bray = "Bray-Curtis\n(dissimilarity, 0\u20131)", aitchison = "Aitchison\n(Euclidean distance on CLR values)")
ait_max <- ceiling(max(dist_hr$dist[dist_hr$metric == "aitchison"]) * 1.1 / 10) * 10
blank <- data.frame(metric = factor(rep(lv_metric, each = 2), levels = lv_metric),   # invisible points fix the axes at 0
                    days_since_start = 0, dist = c(0,1, 0,1, 0,1, 0,ait_max))
p_dist_hr <- dist_hr %>% mutate(metric = factor(metric, levels = lv_metric)) %>%
  ggplot(aes(days_since_start, dist)) + geom_blank(data = blank) + geom_line(colour = "grey50") +
  geom_point(aes(colour = factor(sample_group, levels = grp_levels)), size = 3.5) +
  facet_wrap(~ metric, scales = "free_y", labeller = labeller(metric = hr_labels)) +
  scale_colour_manual(values = group_cols) +
  labs(x = "Days since first patient sample", y = "Distance from the reference sample", colour = NULL,
       title = "Distance of each patient sample from the household reference") + theme_bw()
show(p_dist_hr); save_fig(p_dist_hr, "FigS_distance_to_HR", 8, 6)

# =============================================================================
## Taxonomic composition (rarefied table)
# =============================================================================
rel_by_rank <- function(rank, m = ps.rarefied) {          # % of reads per taxon at one rank
  cn <- t(m); g <- tax.clean[[rank]][match(rownames(cn), rownames(tax.clean))]
  agg <- rowsum(cn, group = g); out <- sweep(agg, 2, colSums(agg), "/") * 100
  colnames(out) <- unname(grp[colnames(out)]); out[, grp_levels, drop = FALSE]
}
rel_list <- list(Phylum = rel_by_rank("Phylum"), Class = rel_by_rank("Class"), Order = rel_by_rank("Order"),
                 Family = rel_by_rank("Family"), Genus = rel_by_rank("Genus"), Genus_GG2 = rel_by_rank("Genus_GG2"),
                 Species = rel_by_rank("Species"))
for (nm in names(rel_list)) {
  Mx <- rel_list[[nm]]; Mx <- Mx[order(-apply(Mx, 1, max)), , drop = FALSE]
  save_tab(mat_to_df(round(Mx, 3), "taxon"), paste0("TableS_relabund_", nm))
}
top_tab <- function(rel, K) { Mx <- rel[order(-apply(rel, 1, max)), , drop = FALSE]; Mx[seq_len(min(K, nrow(Mx))), , drop = FALSE] }
save_tab(mat_to_df(round(top_tab(rel_list$Phylum, 20), 2), "Phylum"), "TableS2_phylum")
save_tab(mat_to_df(round(top_tab(rel_list$Genus, cfg$top_genus), 2), "Genus"), "TableS3_genus_top")
save_tab(mat_to_df(round(top_tab(rel_list$Species, cfg$top_species), 2), "Closest_GG2_species_label"), "TableS4_species_top")
save_tab(mat_to_df(round(top_tab(rel_list$Genus, cfg$top_heatmap), 2), "Genus"), "TableS_heatmap_top_genera")

top_taxa_long <- function(rel, K) {
  keep  <- names(sort(apply(rel, 1, max), decreasing = TRUE))[seq_len(min(K, nrow(rel)))]
  other <- colSums(rel[!rownames(rel) %in% keep, , drop = FALSE])
  mat_to_df(rbind(rel[keep, , drop = FALSE], Other = other), "taxon") %>%
    pivot_longer(-taxon, names_to = "sample_group", values_to = "rel") %>%
    mutate(taxon = factor(taxon, levels = c(keep, "Other")), sample_group = factor(sample_group, levels = grp_levels))
}
create_taxa_barplot <- function(rel, K, title, pal = NULL) {
  d <- top_taxa_long(rel, K)
  if (all(d$rel[d$taxon == "Other"] == 0)) d <- droplevels(d[d$taxon != "Other", ])
  lv <- levels(d$taxon); cols <- setNames(get_cols(length(lv)), lv)
  if (!is.null(pal)) cols[intersect(names(pal), lv)] <- pal[intersect(names(pal), lv)]
  if ("Other" %in% lv) cols["Other"] <- "grey85"
  ggplot(d, aes(sample_group, rel, fill = taxon)) + geom_col(width = 0.85, colour = "white", linewidth = 0.15) +
    scale_fill_manual(values = cols, name = NULL) + labs(x = NULL, y = "Relative abundance (%)", title = title) +
    theme_classic() + guides(fill = guide_legend(ncol = 1)) + theme(legend.text = element_text(size = 8))
}
create_taxa_heatmap <- function(rel, K, title, txt_size = 2.4) {   # every cell labelled with its exact value
  keep <- names(sort(apply(rel, 1, max), decreasing = TRUE))[seq_len(min(K, nrow(rel)))]
  d <- mat_to_df(rel[keep, , drop = FALSE], "taxon") %>% pivot_longer(-taxon, names_to = "sample_group", values_to = "rel")
  d$taxon <- factor(d$taxon, levels = rev(keep)); d$x <- factor(d$sample_group, levels = grp_levels)
  d$lab <- ifelse(d$rel == 0, "0", sprintf("%.2f", d$rel)); br <- c(0, 1, 5, 10, 20)
  ggplot(d, aes(x, taxon, fill = sqrt(rel))) + geom_tile(colour = "white") +
    geom_text(aes(label = lab, colour = rel > 5), size = txt_size) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
    scale_fill_viridis_c(name = "Relative\nabundance (%)", direction = -1, breaks = sqrt(br), labels = br) +
    labs(x = NULL, y = NULL, title = title) + theme_minimal()
}
p_phylum  <- create_taxa_barplot(rel_list$Phylum, nrow(rel_list$Phylum), "Detected phyla", pal = phylum_pal)
p_genus   <- create_taxa_barplot(rel_list$Genus, cfg$top_genus, paste("Top", cfg$top_genus, "abundant genera"))
p_species <- create_taxa_barplot(rel_list$Species, cfg$top_species, paste("Top", cfg$top_species, "abundant features by assigned species label"))
p_heat    <- create_taxa_heatmap(rel_list$Genus, cfg$top_heatmap, paste("Top", cfg$top_heatmap, "abundant genera"))
n_gen <- nrow(rel_list$Genus)
p_heat_all <- create_taxa_heatmap(rel_list$Genus, n_gen, "All detected genera", txt_size = 2)
save_fig(p_phylum, "Fig2a_phylum", 7, 5); save_fig(p_genus, "Fig2b_genus", 8, 6)
save_fig(p_heat, "Fig2c_genus_heatmap", 9, 10); save_fig(p_species, "FigS_species_closest_reference", 9, 6)
save_fig(p_heat_all, "FigS_all_genera_heatmap", 9, max(10, 0.2 * n_gen))

make_palette <- function(n) { set.seed(7); sample(colorRampPalette(colors[-19])(n)) }
create_all_taxa_barplot <- function(rel, title, per_col = 45) {
  rel <- rel[rowSums(rel) > 0, , drop = FALSE]; keep <- names(sort(apply(rel, 1, max), decreasing = TRUE))
  d <- mat_to_df(rel[keep, , drop = FALSE], "taxon") %>% pivot_longer(-taxon, names_to = "sample_group", values_to = "rel") %>%
    mutate(taxon = factor(taxon, levels = keep), x = factor(sample_group, levels = grp_levels))
  ggplot(d, aes(x, rel, fill = taxon)) + geom_col(width = 0.85, colour = NA) +
    scale_fill_manual(values = setNames(make_palette(length(keep)), keep), name = NULL) +
    scale_y_continuous(limits = c(0, 100), expand = c(0, 0), breaks = seq(0, 100, 25)) +
    labs(x = NULL, y = "Relative abundance (%)", title = title) + theme_classic() +
    guides(fill = guide_legend(ncol = ceiling(length(keep) / per_col), keywidth = unit(0.25, "cm"), keyheight = unit(0.25, "cm"))) +
    theme(legend.text = element_text(size = 5), legend.spacing.y = unit(0, "cm"), legend.key.size = unit(0.25, "cm"))
}
save_fig(create_all_taxa_barplot(rel_list$Genus, "All detected genera"), "Fig2e_all_genera_barplot",
         5 + 2.3 * ceiling(nrow(rel_list$Genus) / 45), 8)
save_fig(create_all_taxa_barplot(rel_list$Species, "All detected species (closest GG2 label)"), "Fig2f_all_species_barplot",
         5 + 2.3 * ceiling(nrow(rel_list$Species) / 45), 10)

# Total Bacillota (the former "Firmicutes"; GTDB splits it into several phyla)
phy  <- rel_list$Phylum
firm <- phy[grepl("^(Bacillota|Firmicutes)", rownames(phy)), , drop = FALSE]
firm_tbl <- rbind(mat_to_df(round(firm, 2), "phylum"),
                  data.frame(phylum = "SUM of all Bacillota", t(round(colSums(firm), 2)), check.names = FALSE))
cat("\n===== Bacillota phyla (% of reads) =====\n"); print(firm_tbl); save_tab(firm_tbl, "Table_Bacillota_all_phyla")

# =============================================================================
## Per-feature relative abundance table
# =============================================================================
feat_rel <- t(ps.rarefied); feat_rel <- sweep(feat_rel, 2, colSums(feat_rel), "/") * 100
colnames(feat_rel) <- unname(grp[colnames(feat_rel)]); feat_rel <- feat_rel[, grp_levels, drop = FALSE]
feat_tbl <- left_join(data.frame(feature = rownames(feat_rel), feat_rel, check.names = FALSE, stringsAsFactors = FALSE),
                      tax.clean, by = "feature")
feat_tbl$total <- rowSums(feat_tbl[, grp_levels, drop = FALSE])     # used only for sorting

# =============================================================================
## NCBI-listed pathogen species and their genus-level contribution (Fig. 3)
# =============================================================================
# The same one-column list is used for both panels: only reads assigned to listed SPECIES
# are counted. Genera with unresolved/unlisted species (e.g. Escherichia, S. thermophilus)
# are NOT counted; they are reported in TableS_listed_genera_features_not_counted.
# 16S V3-V4 cannot show virulence: read these as "taxa that include listed species".
pathogen_file <- resolve(cfg$pathogen_file)
if (!is.null(pathogen_file) && file.exists(pathogen_file)) {
  pathogen_ref <- read.delim(pathogen_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                             check.names = FALSE, quote = "", comment.char = "")
  stopifnot("pathogen file needs a column named NCBI-Pathogen-Species" = "NCBI-Pathogen-Species" %in% colnames(pathogen_ref))
  normalise_species_match <- function(x) {
    x <- trimws(as.character(x)); x <- gsub("[\\[\\]]", "", x, perl = TRUE)   # "[Clostridium] innocuum"
    x <- gsub("\\s+", " ", x); x <- gsub("_[A-Z]{1,2}(?=\\s|$)", "", x, perl = TRUE); tolower(x)
  }
  ncbi_species <- unique(trimws(as.character(pathogen_ref[["NCBI-Pathogen-Species"]])))
  ncbi_species <- ncbi_species[!is.na(ncbi_species) & nzchar(ncbi_species)]
  ncbi_species_match <- unique(normalise_species_match(ncbi_species))
  ncbi_genera <- unique(sub(" .*$", "", gsub("[\\[\\]]", "", ncbi_species, perl = TRUE)))
  cat("NCBI list:", length(ncbi_species), "species,", length(ncbi_genera), "genera\n")
  
  feat_tbl$species_match_key <- normalise_species_match(feat_tbl$Species_GG2)
  # S. thermophilus (dairy starter) is excluded explicitly as a safeguard
  pathogen_features <- feat_tbl[feat_tbl$species_match_key %in% ncbi_species_match &
                                  feat_tbl$species_match_key != "streptococcus thermophilus" &
                                  !grepl("^Unclassified", feat_tbl$Species_GG2), , drop = FALSE]
  save_tab(data.frame(NCBI_Pathogen_Species = ncbi_species,
                      detected = normalise_species_match(ncbi_species) %in% unique(pathogen_features$species_match_key)),
           "TableS_NCBI_pathogen_species_match_status")
  
  not_counted <- feat_tbl %>% filter(Genus %in% ncbi_genera, !(feature %in% pathogen_features$feature)) %>%
    mutate(reason = ifelse(grepl("^Unclassified", Species_GG2) | grepl("\\ssp[0-9]+", Species_GG2),
                           "species unresolved", "species not in NCBI list")) %>%
    arrange(Genus, reason, desc(total)) %>%
    select(feature, Genus, Species_GG2, reason, all_of(grp_levels))
  save_tab(not_counted %>% mutate(across(where(is.numeric), ~ round(.x, 3))), "TableS_listed_genera_features_not_counted")
  not_counted_genus <- not_counted %>% group_by(Genus, reason) %>%
    summarise(across(all_of(grp_levels), ~ round(sum(.x), 3)), .groups = "drop") %>%
    mutate(total = rowSums(across(all_of(grp_levels)))) %>% arrange(desc(total)) %>% select(-total)
  cat("\n===== Reads in NCBI-listed genera NOT counted in Fig. 3 (% of reads) =====\n"); print(as.data.frame(not_counted_genus))
  save_tab(not_counted_genus, "TableS_listed_genera_not_counted_by_genus")
  
  if (nrow(pathogen_features) == 0) {
    warning("No NCBI-listed species matched the Greengenes2 taxonomy; Fig. 3 not generated.")
  } else {
    species_rel <- rowsum(as.matrix(pathogen_features[, grp_levels, drop = FALSE]), group = pathogen_features$Species, reorder = FALSE)
    genus_rel_pathogen <- rowsum(as.matrix(pathogen_features[, grp_levels, drop = FALSE]), group = pathogen_features$Genus, reorder = FALSE)
    species_rel <- species_rel[order(-apply(species_rel, 1, max)), , drop = FALSE]
    genus_rel_pathogen <- genus_rel_pathogen[order(-apply(genus_rel_pathogen, 1, max)), , drop = FALSE]
    cat("\n===== Total reads in NCBI-listed species (% of reads) =====\n"); print(round(colSums(species_rel), 2))
    save_tab(mat_to_df(round(species_rel, 3), "species"), "TableS_NCBI_listed_pathogen_species_abundance")
    save_tab(mat_to_df(round(genus_rel_pathogen, 3), "genus"), "TableS_NCBI_listed_pathogen_species_by_genus_abundance")
    save_fig(create_taxa_barplot(species_rel, nrow(species_rel), "Relative abundance of NCBI-listed pathogen species"),
             "Fig3a_NCBI_pathogen_species", 10, 7)
    save_fig(create_taxa_barplot(genus_rel_pathogen, nrow(genus_rel_pathogen), "Genus-level abundance contributed by NCBI-listed species"),
             "Fig3b_NCBI_pathogen_species_by_genus", 9, 6)
    save_tab(pathogen_features %>% select(feature, Genus_GG2, Species_GG2, all_of(grp_levels)) %>%
               arrange(Genus_GG2, Species_GG2) %>% mutate(across(where(is.numeric), ~ round(.x, 4))),
             "TableS_NCBI_pathogen_contributing_features")
  }
} else cat("\nNCBI pathogen list not found - pathogen section skipped.\n")

# Enterococcus split by GG2 genus (A, B, D, H are merged in the figures)
ent <- rel_list$Genus_GG2[grepl("^Enterococcus", rownames(rel_list$Genus_GG2)), , drop = FALSE]
cat("\n===== Enterococcus by GG2 genus (% of reads) =====\n"); print(round(ent, 2))
save_tab(mat_to_df(round(ent, 3), "genus_GG2"), "Table_Enterococcus_GG2_split")

# Streptococcus features
strep <- feat_tbl %>% filter(Genus == "Streptococcus") %>% arrange(desc(total)) %>%
  select(feature, Species, Species_GG2, all_of(grp_levels))
cat("\n===== Streptococcus features (% of reads) =====\n"); print(strep %>% mutate(across(where(is.numeric), ~ round(.x, 2))))
save_tab(strep %>% mutate(across(where(is.numeric), ~ round(.x, 3))), "Table_Streptococcus_features")

# =============================================================================
## Probiotic-type taxa and targeted look-ups
# =============================================================================
# Yeasts (e.g. S. boulardii) cannot be detected by 16S. These are 97% closed-reference
# features; 16S cannot identify strains (e.g. L. paracasei Shirota).
prob <- feat_tbl %>% filter(grepl(cfg$probiotic_pattern, paste(Genus_GG2, Species_GG2))) %>%
  arrange(Genus_GG2, desc(total)) %>% select(feature, Genus_GG2, Species_GG2, all_of(grp_levels))
cat("\n===== Probiotic-type features (% of reads) =====\n"); print(prob %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
save_tab(prob %>% mutate(across(where(is.numeric), ~ round(.x, 4))), "Table_probiotic_type_taxa")

# Target genera in stool (un-rarefied reads, so very low counts are not lost)
tgt_pat <- paste0("^(", paste(cfg$target_genera, collapse = "|"), ")")
lk <- tax.clean[grepl(tgt_pat, tax.clean$Genus), c("feature","Genus","Species")]
if (nrow(lk) > 0) {
  reads <- otu[lk$feature, , drop = FALSE]; colnames(reads) <- paste0("reads_", unname(grp[colnames(reads)]))
  relp  <- sweep(otu, 2, colSums(otu), "/")[lk$feature, , drop = FALSE] * 100
  colnames(relp) <- paste0("pct_", unname(grp[colnames(relp)]))
  lk_out <- cbind(lk, reads, round(relp, 4)); rownames(lk_out) <- NULL
  print(lk_out); save_tab(lk_out, "Table_target_genera_lookup")
} else cat("\nNo features assigned to the target genera:", paste(cfg$target_genera, collapse = ", "), "\n")

# =============================================================================
## Key taxa quoted in the text
# =============================================================================
get_rel <- function(rank, name) {
  Mx <- rel_list[[rank]]
  if (name %in% rownames(Mx)) Mx[name, ] else setNames(rep(0, ncol(Mx)), colnames(Mx))
}
key <- cfg$key_taxa
key_tbl <- data.frame(key, round(t(mapply(get_rel, key$rank, key$name)), 2), row.names = NULL, check.names = FALSE)
key_tbl <- rbind(key_tbl, data.frame(rank = "Phylum", name = "All Bacillota combined", t(round(colSums(firm), 2)), check.names = FALSE))
cat("\n===== Key taxa (% of rarefied reads) =====\n"); print(key_tbl); save_tab(key_tbl, "Table_key_taxa_for_text")

# =============================================================================
## Sensitivity: all DADA2 ASVs (incl. those unmapped to GG2) vs mapped features
# =============================================================================
asv_t <- t(asv); d_asv <- min(rowSums(asv_t))
set.seed(cfg$seed); r_asv <- rrarefy(asv_t, d_asv)
cmp <- list(Bray_ASV = as.matrix(vegdist(r_asv, "bray")), Bray_mapped = dist_list$bray,
            Aitchison_ASV = as.matrix(dist(clr_mat(asv_t))), Aitchison_mapped = dist_list$aitchison)
sens <- sapply(cmp, function(Mx) Mx[pat_ids, ref_id]); rownames(sens) <- grp[pat_ids]
print(round(sens, 3))
ut <- function(Mx) { Mx <- Mx[metadata$sample, metadata$sample]; Mx[upper.tri(Mx)] }
cat("Spearman, Bray ASV vs mapped:", round(cor(ut(cmp$Bray_ASV), ut(cmp$Bray_mapped), method = "spearman"), 3), "\n")
cat("Spearman, Aitchison ASV vs mapped:", round(cor(ut(cmp$Aitchison_ASV), ut(cmp$Aitchison_mapped), method = "spearman"), 3), "\n")
cat("Observed ASVs at", d_asv, "reads:\n"); print(rowSums(r_asv > 0)[metadata$sample])
save_tab(data.frame(sample_group = rownames(sens), round(sens, 4)), "TableS_ASV_vs_mapped_sensitivity")

# =============================================================================
## Independent classifier cross-check: SILVA 138.1 naive Bayes on all ASVs (optional)
# =============================================================================
silva_file <- resolve(cfg$silva_taxonomy)
if (!is.null(silva_file) && file.exists(silva_file)) {
  silva <- read.delim(silva_file, row.names = 1, check.names = FALSE)
  get_rank <- function(x, p) { y <- x[grepl(paste0("^", p, "__"), x)]; if (length(y)) sub(paste0("^", p, "__"), "", y[1]) else "" }
  lin <- strsplit(silva$Taxon, ";\\s*")
  rank_id <- function(p) { v <- vapply(lin, get_rank, "", p = p); v[v == ""] <- "Unclassified"; names(v) <- rownames(silva); v }
  silva_genus_id <- rank_id("g"); silva_phylum_id <- rank_id("p"); fam_id <- rank_id("f")
  
  asv_rel <- sweep(asv, 2, colSums(asv), "/") * 100
  colnames(asv_rel) <- unname(grp[colnames(asv_rel)]); asv_rel <- asv_rel[, grp_levels, drop = FALSE]
  silva_genus  <- rowsum(asv_rel, silva_genus_id[rownames(asv_rel)])
  silva_phylum <- rowsum(asv_rel, silva_phylum_id[rownames(asv_rel)])
  silva_family <- rowsum(asv_rel, fam_id[rownames(asv_rel)])
  if ("Unclassified" %in% rownames(silva_genus))
    cat("SILVA: % reads with genus assigned:", paste(round(100 - silva_genus["Unclassified", ], 1), collapse = ", "), "\n")
  save_tab(mat_to_df(round(silva_phylum[order(-apply(silva_phylum, 1, max)), , drop = FALSE], 2), "SILVA_phylum"), "TableS_SILVA_phylum")
  
  cmp_tbl <- do.call(rbind, lapply(cfg$silva_pairs, function(p) {
    g <- colSums(rel_list$Genus[intersect(p[[1]], rownames(rel_list$Genus)), , drop = FALSE])
    s <- if (p[[2]] %in% rownames(silva_genus)) silva_genus[p[[2]], ] else setNames(rep(0, ncol(silva_genus)), colnames(silva_genus))
    data.frame(taxon = p[[2]], sample = names(g), GG2 = round(g, 2), SILVA = round(s[names(g)], 2), row.names = NULL)
  }))
  cat("Spearman GG2 vs SILVA (key genera x samples):", round(cor(cmp_tbl$GG2, cmp_tbl$SILVA, method = "spearman"), 3), "\n")
  save_tab(cmp_tbl, "TableS_GG2_vs_SILVA_key_genera")
  
  # Combined family-level + genus-level cross-check table (families taken from the SILVA taxonomy itself)
  gf <- data.frame(Genus = unname(silva_genus_id), Family = unname(fam_id), stringsAsFactors = FALSE)
  gf <- gf[gf$Genus != "Unclassified" & gf$Family != "Unclassified", ]
  gf <- aggregate(Family ~ Genus, data = gf, FUN = function(x) names(which.max(table(x))))
  genus_out <- data.frame(Genus = as.character(cmp_tbl$taxon), Sample = as.character(cmp_tbl$sample),
                          GG2 = as.numeric(cmp_tbl$GG2), SILVA = as.numeric(cmp_tbl$SILVA), stringsAsFactors = FALSE)
  genus_out$Family <- gf$Family[match(genus_out$Genus, gf$Genus)]
  if (anyNA(genus_out$Family)) {
    warning("No SILVA family found for: ", paste(unique(genus_out$Genus[is.na(genus_out$Family)]), collapse = ", "))
    genus_out$Family[is.na(genus_out$Family)] <- "not assigned"
  }
  genus_out <- genus_out[, c("Family","Genus","Sample","GG2","SILVA")]
  fam_keep <- intersect(unique(genus_out$Family), rownames(silva_family)); fam_mat <- silva_family[fam_keep, , drop = FALSE]
  family_out <- data.frame(Family = rep(rownames(fam_mat), each = ncol(fam_mat)), Genus = "-",
                           Sample = rep(colnames(fam_mat), times = nrow(fam_mat)), GG2 = NA_real_,
                           SILVA = round(as.vector(t(fam_mat)), 2), stringsAsFactors = FALSE)
  combined_crosscheck <- rbind(family_out, genus_out)
  save_tab(combined_crosscheck, "TableS6_GG2_SILVA_family_genus_crosscheck")
  
  # Audit of the target genera on the SILVA side
  tg <- grepl(paste(cfg$target_genera, collapse = "|"), rownames(silva_genus), ignore.case = TRUE)
  cat("\n===== SILVA genus-level abundance of target genera (%) =====\n")
  if (any(tg)) print(round(silva_genus[tg, , drop = FALSE], 4)) else cat("None detected.\n")
  sel <- names(silva_genus_id)[grepl(paste(cfg$target_genera, collapse = "|"), silva_genus_id, ignore.case = TRUE)]
  if (length(sel) > 0) {
    save_tab(data.frame(ASV = sel, SILVA_genus = unname(silva_genus_id[sel]), asv[sel, , drop = FALSE], check.names = FALSE),
             "SILVA_target_genera_ASV_audit")
    save_tab(mat_to_df(round(sweep(asv[sel, , drop = FALSE], 2, colSums(asv), "/") * 100, 5), "ASV"),
             "SILVA_target_genera_relative_abundance")
  }
} else cat("\nSILVA taxonomy not found - cross-check skipped.\n")

# =============================================================================
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("=================== Analysis completed ================== \n")
cat("Check", file.path(out_dir, "tables"), "for any file ending in _NEW (those were locked when written).\n")
