# Pollen–pistil interactions across phylogenetic distance

Data and code for Cohen, R. O., A. Masi, S. M. Chin, J. H. Williams, and D. A. R. Eaton. 2026. From recognition to neglect: Molecular and physiological responses to heterospecific pollen decay with evolutionary distance. bioRxiv.

The repository has three parts:

1. **RNA-seq preprocessing** (command line): raw reads to gene-level counts for the two maternal species, *Pedicularis groenlandica* and *Mimulus guttatus*.
2. **Differential expression and distance-decay models** (R): DESeq2 for each maternal species, then models of DEG count as a function of phylogenetic distance between pollen donor and maternal species.
3. **Pollen tube growth rates** (R): cleaning of the field and microscopy data, and models of growth rate in *P. groenlandica* pistils.

## Repository layout

```
├── README.md
├── environment.yml               # conda environment for the command-line tools
├── install_R_packages.R          # R packages
├── run_all.sh                    # runs every analysis in order
├── data/
│   ├── rnaseq/
│   │   ├── pedicularis_final_counts.txt   # featureCounts output, P. groenlandica pistils
│   │   ├── mimulus_final_counts.txt       # featureCounts output, M. guttatus pistils
│   │   └── sample_metadata.csv            # treatment and inclusion for every sample
│   ├── phylogeny/
│   │   ├── its_sequences.fasta            # ITS sequence for each species
│   │   └── genetic_distance_to_{pg,mg}.csv  # patristic distances used in all analyses
│   ├── annotation/
│   │   ├── Pgroenlandica_{proteins,cds}.fa.gz
│   │   ├── Mguttatus_{proteins,cds}.fa.gz
│   │   ├── Athaliana_447_Araport11.protein.fa.gz
│   │   ├── Orthogroups.tsv.gz             # OrthoFinder orthogroups (A. thaliana, M. guttatus, P. groenlandica)
│   │   ├── orthofinder_N1.tsv.gz          # hierarchical orthogroups at the M. guttatus + P. groenlandica node
│   │   └── Arabidopsis_pollen_pistil_genes_TAIR.csv  # TAIR genes annotated to pollination / pollen-pistil terms
│   └── ptgr/
│       ├── raw/                           # raw field and microscopy files (see raw/README.md)
│       └── ptgr_clean.csv                 # cleaned table, one row per pistil
├── scripts/
│   ├── rnaseq_preprocessing/              # reads -> counts (bash)
│   ├── phylogeny/01_time_calibrated_tree.R
│   ├── annotation/blast_to_arabidopsis.sh
│   ├── deg/
│   │   ├── 00_config.R                    # shared settings, sourced by the others
│   │   ├── 01_deseq2.R
│   │   ├── 02_distance_decay_models.R
│   │   ├── 03_technical_confounds.R
│   │   ├── 04_go_enrichment.R
│   │   ├── 05_deg_overlap.R
│   │   ├── 06_orthogroups.R
│   │   ├── 07_wgcna_gene_traits.R
│   │   └── 08_hmsc.R
│   └── ptgr/
│       ├── 01_clean_ptgr.R
│       └── 02_ptgr_analysis.R
└── results/                       # created by the scripts
```

## Requirements

- Command-line tools: `conda env create -f environment.yml` (FastQC, Trim Galore, RiboDetector, STAR 2.7.11, Subread/featureCounts 2.0.6, BLAST+).
- R ≥ 4.3 with the packages in `install_R_packages.R` (Bioconductor: DESeq2, Biostrings, msa, clusterProfiler, org.At.tair.db; rjags also needs [JAGS](https://mcmc-jags.sourceforge.io)).

## Inputs to add before running

| File | Needed by |
|---|---|
| `data/ptgr/raw/*.csv` (see `data/ptgr/raw/README.md`) | `scripts/ptgr/01_clean_ptgr.R` |
| Raw reads and reference genomes (paths in the `.conf` files and sample sheets) | `scripts/rnaseq_preprocessing/` only |

Raw reads are archived at [SRA BioProject accession].

## How to run

All commands are run from the repository root.

**Everything after the count matrices:**

```bash
bash run_all.sh
```

**Step by step:**

```bash
# Time-calibrated ITS tree and distances (writes to results/phylogeny/; the analyses
# use the published distance files in data/phylogeny/)
Rscript scripts/phylogeny/01_time_calibrated_tree.R

# BLASTp of both proteomes against Arabidopsis (a few hours; run once)
bash scripts/annotation/blast_to_arabidopsis.sh

# Differential expression and downstream analyses, per maternal species
Rscript scripts/deg/01_deseq2.R pedicularis               # also: mimulus
Rscript scripts/deg/02_distance_decay_models.R pedicularis
Rscript scripts/deg/02_distance_decay_models.R pedicularis exclude_conspecific
Rscript scripts/deg/03_technical_confounds.R pedicularis
Rscript scripts/deg/04_go_enrichment.R pedicularis
Rscript scripts/deg/05_deg_overlap.R pedicularis
Rscript scripts/deg/06_orthogroups.R                      # both species together
Rscript scripts/deg/07_wgcna_gene_traits.R pedicularis
Rscript scripts/deg/08_hmsc.R pedicularis

# Pollen tube growth rates
Rscript scripts/ptgr/01_clean_ptgr.R
Rscript scripts/ptgr/02_ptgr_analysis.R
```

**RNA-seq preprocessing** (only needed to regenerate the count files). Edit the genome paths in the `.conf` file and the read paths in the sample sheet, then:

```bash
conda activate pollen-pistil-rnaseq
bash scripts/rnaseq_preprocessing/rnaseq_pipeline.sh scripts/rnaseq_preprocessing/pedicularis.conf
bash scripts/rnaseq_preprocessing/rnaseq_pipeline.sh scripts/rnaseq_preprocessing/mimulus.conf
```

Individual steps can be run by name (`qc_raw trim rrna qc_filtered index align count`); samples that already have output are skipped.

The distance-decay script saves each JAGS fit in `results/deg/<species>/fits/` and reloads it on later runs if the data and MCMC settings are unchanged (delete the folder or set `REFIT <- TRUE` to refit). Each fit uses a fixed random seed.

## Analysis decisions recorded in the data

- **RNA-seq samples** (`data/rnaseq/sample_metadata.csv`): `include = FALSE` marks samples left out of DESeq2, with the reason: one *P. bracteosa* × *P. groenlandica* replicate (`pgxpb2`) and one *P. groenlandica* × *M. guttatus* replicate (`mgxpg1`) were outliers; `mgpt1`–`2` are in vitro pollen tubes not used in this study; `pvxmg2`–`3` appear in the *P. groenlandica* count file but are *M. guttatus* pistils. Most sample IDs are written pollen donor × maternal species (e.g. `afxpg`), but `pgxmg`, `pgxpb`, and `mgxpg` are written maternal × donor; the `treatment` column gives the pollen donor for every sample.
- **Gene annotation**: each gene is linked to its top five *A. thaliana* BLASTp hits (by bitscore, E < 1e-5) for GO enrichment (`N_TAIR_HITS` in `scripts/deg/00_config.R`). Coding length and GC content for the gene-trait table come from the longest CDS of each gene.
- **Pollen tube growth** (`data/ptgr/ptgr_clean.csv`): every pistil is kept, and the rows the analysis excludes are flagged. `image_excluded` marks images too poor to score; `contaminated_individual` marks every pistil from a maternal individual whose no-pollen control contained pollen tubes. The contamination rule is set at the top of `scripts/ptgr/01_clean_ptgr.R`.
- **Tubes that reached the base of the style** have no exact growth rate. They are excluded from the main growth-rate models and included as right-censored observations (lower bound = style length / time since pollination) in the supplementary models.

## `data/ptgr/ptgr_clean.csv` columns

| Column | Description |
|---|---|
| `cross` | Cross as recorded, pollen donor X maternal species (e.g. `CM X PG`); no-pollen controls appear as `NP X PG` or `PG X NP` |
| `cross_type` | `conspecific`, `heterospecific`, or `no-pollen control` |
| `pollen_donor`, `maternal_species` | Species codes: PG *P. groenlandica*, PB *P. bracteosa*, PP *P. procera*, CM *Castilleja miniata*, CS *C. sulphurea*, MG *Mimulus guttatus*, NP no pollen |
| `individual_id` | Maternal plant |
| `timepoint` | `T1` (~8 h), `T2` (~9.5 h), or `N/A` (no-pollen control) |
| `field_date` | Date of pollination |
| `minutes_since_pollination` | Time from pollination to collection |
| `pollen_on_stigma`, `tubes_in_stigma` | Pollen grains on the stigma; pollen tubes in the stigma (TRUE/FALSE) |
| `tubes_q1` … `tubes_q4` | Pollen tubes observed in each quarter of the style (TRUE/FALSE) |
| `reached_base` | Pollen tubes had reached the base of the style |
| `farthest_quarter` | Farthest style quarter with pollen tubes (0–4) |
| `style_length`, `stigma_depth`, `pt_length` | Measurements from ZEN; `pt_length` is the longest pollen tube, stigma surface to tip |
| `ptgr` | `pt_length / minutes_since_pollination`; blank when tubes reached the base or no tube was present |
| `ptgr_lower_bound` | `style_length / minutes_since_pollination` for pistils where tubes reached the base |
| `image_excluded`, `image_exclusion_note` | Image too poor to score, and the reason recorded |
| `contaminated_individual` | Individual's no-pollen control contained pollen tubes |
| `possible_duplicate` | Pistil listed in `Duplicated_samples.csv` |
| `cross2`, `collector`, `measurer` | As recorded |
| `notes_field`, `notes_growth`, `notes_measurement` | Free-text notes; commas were recorded as "(comma)" |

## Citation

...
