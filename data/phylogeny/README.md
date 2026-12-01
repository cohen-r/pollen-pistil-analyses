`genetic_distance_to_pg.csv` and `genetic_distance_to_mg.csv` give the mean and
95% interval of patristic distance (Mya) from each species to *P. groenlandica*
and *M. guttatus*, across 1,000 penalized-likelihood datings of the ITS tree.
They are used by `scripts/deg/` and `scripts/ptgr/`.

`scripts/phylogeny/01_time_calibrated_tree.R` regenerates them (into
`results/phylogeny/`) from `its_sequences.fasta`, which holds one ITS sequence
per species, named as in the distance files (genus and species without a
space, e.g. `Pedicularisgroenlandica`). GenBank accessions are listed in Table S1.
