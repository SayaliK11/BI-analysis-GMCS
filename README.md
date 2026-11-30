# 16S rRNA (V3–V4) longitudinal gut-microbiome analysis: QIIME2 + R

Analysis code for the case study *"Trajectory of Gut Microbiome Recovery under Multi-Probiotic Exposure Following Antibiotic-Induced Dysbiosis: A Longitudinal Case Study"* (Kadam & Shaikh, Foundation for Medical Research, Mumbai).

The pipeline is written for small longitudinal designs (a few timepoints from one subject plus one reference sample), but it is generic: sample labels, reference sample, depth, target taxa and paths are all set in `config.R`.

## Repository layout

| File | Purpose |
|---|---|
| `01_qiime2_pipeline.sh` | Raw FASTQ → primer trimming → DADA2 → Greengenes2 closed-reference mapping → taxonomy/tree → exports (optional SILVA cross-check) |
| `02_postqiime_analysis.R` | Read tracking, rarefaction, alpha/beta diversity, composition, NCBI-listed pathogen species, probiotic-type taxa, classifier cross-check |
| `config.R` | All study-specific settings (paths, group labels, reference sample, target genera…) |
| `metadata_template.tsv` | Example QIIME2 metadata |
| `data/` | Put `NCBI_pathogen_species.tsv` here (one column: `NCBI-Pathogen-Species`) |
| `reference/` | Put the Greengenes2 2024.09 `.qza` files here (not tracked) |
| `raw_fastq/` | Put `<sample>_R1.fastq.gz` / `<sample>_R2.fastq.gz` here (not tracked) |

## Input data (not stored in this repository)

**Raw reads** - NCBI SRA, BioProject **PRJNA1508395** (https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1508395).
Run `bash raw_fastq/download_sra.sh` (needs `sra-tools` and `entrez-direct`), or pick the runs in the SRA Run Selector.
Files must be named `<sample>_R1.fastq.gz` / `<sample>_R2.fastq.gz`, and `<sample>` must equal the `sample-id` in the metadata (SRR accessions can be used as sample IDs).

**Greengenes2 2024.09 reference files** - public release, too large for GitHub. Run
`bash reference/download_greengenes2.sh`, or download manually from
https://ftp.microbio.me/greengenes_release/2024.09/ :

* `2024.09.backbone.full-length.fna.qza` (closed-reference mapping)
* `2024.09.taxonomy.asv.nwk.qza` (taxonomy for mapped features)
* `2024.09.phylogeny.id.nwk.qza` (phylogeny for UniFrac)

Cite: McDonald D. *et al.* Greengenes2 unifies microbial data in a single reference tree. *Nat Biotechnol* 42, 715-718 (2024). https://doi.org/10.1038/s41587-023-01845-1

## Requirements

* QIIME2 amplicon distribution 2024.2 (with the `greengenes2`, `rescript`, `dada2`, `cutadapt`, `vsearch` plugins), `biom-format`
* Greengenes2 **2024.09** files: `2024.09.backbone.full-length.fna.qza`, `2024.09.taxonomy.asv.nwk.qza`, `2024.09.phylogeny.id.nwk.qza`
* R ≥ 4.5 with `tidyverse`, `vegan`, `phyloseq`, `ape`, `ggrepel`
* Optional: `NCBI_pathogen_species.tsv` (state the date/version of the NCBI Pathogen Detection list used)

## Usage

```bash
# 1. metadata
cp metadata_template.tsv metadata.tsv      # edit: sample IDs, group labels, run, days

# 2. QIIME2 (activate your QIIME2 environment first)
bash 01_qiime2_pipeline.sh                 # outputs in ./qiime2/ ; add RUN_SILVA=yes for the SILVA check

# 3. R
Rscript 02_postqiime_analysis.R config.R   # outputs in ./results/{tables,figures}
```

### Metadata columns

| Column | Required | Meaning |
|---|---|---|
| `sample-id` | yes | Sample ID (= FASTQ prefix) |
| `sample_group` | yes | Unique label per sample (e.g. HR, P0, P1, P2, P3) |
| `days_since_start` | yes | Days since the first patient sample |
| `sequencing_run` | optional | Enables the within-run vs between-run distance table (batch check) |

Collection dates are deliberately **not** required; use relative days in public metadata.

## Outputs (mapping to manuscript items)

| Output | Content |
|---|---|
| `Fig2a_phylum`, `Fig2b_genus`, `Fig2c_genus_heatmap`, `FigS_species_closest_reference`, `Fig2e/2f_*` | Composition |
| `Fig3a/3b_NCBI_pathogen_species*` | NCBI-listed pathogen species (species-level matches only) |
| `Fig4_PCoA_four_metrics`, `FigS_distance_to_HR` | Beta diversity (weighted/unweighted UniFrac, Bray–Curtis, Aitchison) |
| `Fig_alpha_diversity`, `Table2_alpha_diversity` | Chao1, Shannon, Simpson, Pielou (mean of repeated rarefactions) |
| `FigS_rarefaction_curves`, `FigS_read_tracking`, `Table_read_tracking` | QC |
| `TableS_pairwise_distances_*` | All pairwise distances, rarefaction stability, within/between-run |
| `Table_probiotic_type_taxa`, `Table_target_genera_lookup` | Targeted look-ups |
| `TableS6_GG2_SILVA_family_genus_crosscheck` | Independent classifier check |
| `sessionInfo.txt`, `qiime2/qiime_info.txt` | Software versions |

## Notes and limitations

* Rarefaction and sub-sampling are seeded (`seed` in `config.R`) for reproducibility.
* Letter suffixes of GTDB genus/species names are merged in figures (e.g. *Enterococcus_A/B/D/H* → *Enterococcus*); original names are kept in the `Genus_GG2`/`Species_GG2` columns and `TableS_relabund_Genus_GG2.csv`.
* Species-level labels are "closest Greengenes2 reference at 97 % identity"; V3–V4 amplicons do not reliably resolve species or strains, and yeasts (*S. boulardii*) are invisible to 16S.
* The analysis is descriptive (n = 1, one sample per timepoint); no hypothesis tests are performed.

## Data availability statement (suggested text)

> Raw sequences are deposited in NCBI SRA under BioProject PRJNA1508395. All code used for sequence processing (QIIME2) and downstream analysis (R) is available at https://github.com/<user>/<repo> (archived at Zenodo, DOI: <doi>).

Tip: create a GitHub release and link the repository to Zenodo to obtain a citable DOI before submission.

## Licence

Add a licence file (e.g. MIT) before publishing.
