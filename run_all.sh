#!/usr/bin/env bash
# Runs the analyses in order, from the repository root:
#   bash run_all.sh
# RNA-seq preprocessing from raw reads is separate (see README). The
# phylogeny step writes its own distance files to results/phylogeny/; the
# analyses use the published ones in data/phylogeny/.
set -euo pipefail

if [[ -f data/phylogeny/its_sequences.fasta ]]; then
  Rscript scripts/phylogeny/01_time_calibrated_tree.R
fi

bash scripts/annotation/blast_to_arabidopsis.sh          # skipped if results exist

for sp in pedicularis mimulus; do
  Rscript scripts/deg/01_deseq2.R "$sp"
  Rscript scripts/deg/02_distance_decay_models.R "$sp"
  Rscript scripts/deg/02_distance_decay_models.R "$sp" exclude_conspecific
  Rscript scripts/deg/03_technical_confounds.R "$sp"
  Rscript scripts/deg/04_go_enrichment.R "$sp"
  Rscript scripts/deg/05_deg_overlap.R "$sp"
done
Rscript scripts/deg/06_orthogroups.R
Rscript scripts/deg/07_wgcna_gene_traits.R pedicularis
Rscript scripts/deg/08_hmsc.R pedicularis

if [[ -f data/ptgr/raw/PT_growth.csv ]]; then
  Rscript scripts/ptgr/01_clean_ptgr.R
fi
Rscript scripts/ptgr/02_ptgr_analysis.R
