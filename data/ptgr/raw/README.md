Raw pollen tube growth files, read by `scripts/ptgr/01_clean_ptgr.R`:

| File | Contents |
|---|---|
| `Field_Data.csv` | One row per cross x individual: `date` (YYYY-MM-DD), `time_pollinated`, `t1`, `t2` (HH:MM:SS), `cross`, `individual_id` |
| `Alphanumeric_Key.csv` | Links each blind-scoring code (`alphanumeral`) to `cross`, `individual_id`, `time` (T1, T2, N/A), `date`, `collector`, `notes`, `cross2` |
| `PT_growth.csv` | Scoring of each pistil: `pollen_grains`, `pt_stigma`, `q1`–`q4`, `at_end` (y/n), `notes`, `exclude` |
| `PT_Measurements.csv` | ZEN measurements: `style_length`, `stigma_depth`, `pt_length`, `measurer`, `notes`, `exclude` |
| `Duplicated_samples.csv` | Optional: `cross`, `cross2`, `individual_id` of pistils recorded more than once |

If you prefer not to share these files, delete them after running the cleaning
script; `scripts/ptgr/02_ptgr_analysis.R` only needs `data/ptgr/ptgr_clean.csv`.
