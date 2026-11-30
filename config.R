# =============================================================================
# config.R  -  all study-specific settings for 02_postqiime_analysis.R
# Relative paths are resolved against project_dir. Set optional items to NULL to skip.
# =============================================================================
cfg <- list(

  # ---- paths --------------------------------------------------------------
  project_dir   = ".",                       # repository root (run Rscript from here)
  export_dir    = "qiime2/export",           # folder produced by 01_qiime2_pipeline.sh
  metadata_file = "qiime2/metadata.tsv",
  out_dir       = "results",                 # tables/ and figures/ are created here
  pathogen_file = "data/NCBI_pathogen_species.tsv",   # one column: NCBI-Pathogen-Species (NULL = skip)
  # SILVA cross-check runs only if this file exists (RUN_SILVA=yes in the shell script)
  silva_taxonomy = "qiime2/export/taxonomy_silva/taxonomy.tsv",

  # ---- metadata columns ---------------------------------------------------
  # Row names of the metadata file = sample IDs (identical to the feature-table columns).
  # IMPORTANT: values in group_col must be UNIQUE per sample (one sample per label),
  # because labels (HR, P0, ...) are used as column names in all tables/figures.
  group_col   = "sample_group",
  group_order = c("HR", "P0", "P1", "P2", "P3"),   # plotting / table order
  reference_group = "HR",                          # sample used as compositional reference
  days_col    = "days_since_start",                # numeric: days since first patient sample
  run_col     = "sequencing_run",                  # optional (NULL if a single run); used for
                                                   # the within-run / between-run distance table
  date_col    = NULL,                              # optional; NULL recommended for public repos
  date_format = "%Y-%m-%d",

  # ---- analysis parameters ------------------------------------------------
  depth       = NULL,        # rarefaction depth; NULL = minimum post-mapping depth
  sens_depth  = 50000,       # lower depth for the alpha-diversity sensitivity check (NULL = skip)
  n_reps      = 100,         # rarefactions for alpha diversity
  n_reps_beta = 20,          # rarefactions for distance-stability check
  seed        = 2026,
  top_genus   = 20,
  top_species = 20,
  top_heatmap = 30,

  # ---- targeted look-ups --------------------------------------------------
  # Genera searched for in stool (e.g. organisms cultured from the abscess)
  target_genera = c("Acinetobacter", "Staphylococcus"),

  # Genus / species patterns for "probiotic-type" taxa (16S cannot resolve strains,
  # and yeasts such as S. boulardii are invisible to 16S)
  probiotic_pattern = paste("Lactobacillus", "Lacticaseibacillus", "Lactiplantibacillus",
                            "Limosilactobacillus", "Ligilactobacillus", "Levilactobacillus",
                            "Latilactobacillus", "Lactococcus", "Bacillus", "Heyndrickxia",
                            "Weizmannia", "Bifidobacterium", "Streptococcus thermophilus", sep = "|"),

  # Taxa reported in the text (one table, so manuscript and supplement agree)
  key_taxa = data.frame(
    rank = c(rep("Phylum", 4), rep("Genus", 10), rep("Species", 7)),
    name = c("Bacteroidota", "Pseudomonadota", "Actinomycetota", "Verrucomicrobiota",
             "Enterococcus", "Escherichia", "Klebsiella", "Enterobacter", "Streptococcus",
             "Faecalibacterium", "Blautia", "Akkermansia", "Phocaeicola", "Bacteroides",
             "Phocaeicola vulgatus", "Streptococcus thermophilus", "Bacteroides eggerthii",
             "Akkermansia muciniphila", "Faecalibacterium duncaniae", "Blautia wexlerae",
             "Enterococcus faecium"),
    stringsAsFactors = FALSE),

  # GG2 genus (can be a vector, summed) -> SILVA genus label, for the classifier cross-check
  silva_pairs = list(
    list("Enterococcus", "Enterococcus"), list("Escherichia", "Escherichia-Shigella"),
    list("Enterobacter", "Enterobacter"), list("Klebsiella", "Klebsiella"),
    list("Streptococcus", "Streptococcus"), list("Akkermansia", "Akkermansia"),
    list("Faecalibacterium", "Faecalibacterium"), list("Blautia", "Blautia"),
    list("Alistipes", "Alistipes"), list("Parabacteroides", "Parabacteroides"),
    list("Bifidobacterium", "Bifidobacterium"),
    list(c("Bacteroides", "Phocaeicola"), "Bacteroides")   # SILVA 138.1 has no Phocaeicola
  )
)
