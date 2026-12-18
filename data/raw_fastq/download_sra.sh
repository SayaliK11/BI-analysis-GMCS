#!/usr/bin/env bash
# Download raw reads for BioProject PRJNA1508395 (NCBI SRA) and name them <sample>_R1/_R2.fastq.gz
# Requires sra-tools (prefetch, fasterq-dump) and entrez-direct (esearch, efetch), or a list of SRR IDs.
set -euo pipefail
cd "$(dirname "$0")"
# 1) list run accessions (or write them to srr_list.txt yourself from the SRA Run Selector)
esearch -db sra -query PRJNA1508395 | efetch -format runinfo | cut -d, -f1 | grep '^SRR' > srr_list.txt
# 2) download + convert
while read -r srr; do
  prefetch "$srr" && fasterq-dump --split-files --threads 4 "$srr" && gzip "${srr}_1.fastq" "${srr}_2.fastq"
  mv "${srr}_1.fastq.gz" "${srr}_R1.fastq.gz"; mv "${srr}_2.fastq.gz" "${srr}_R2.fastq.gz"
done < srr_list.txt
echo "Files are named by SRR accession. Rename them to the sample IDs used in metadata.tsv"
echo "(the SRA Run Selector table maps SRR -> sample/library name), or use SRR IDs as sample-id in metadata."
