# Pooled CellChat input for Figures 7 and S7

Run from the directory containing `codes/`:

```sh
Rscript codes/10_cci/cci.R
```

This is the manuscript branch of the project’s versioned CellChat workflow
(`cci_v4.R`, analysis option `6`, phenotype `all`). The “v6” suffix refers to
the **cell grouping in this analysis**, not a CellChat package version. Each
batch is fitted separately, pooling Control and Clozapine cells within that
batch; the scores are not a test of treatment differences.

| Cell group | Fine clusters (`COBRA_snn_res.0.5`) |
| --- | --- |
| M0 | MG 2, 1, 14 |
| M1 | MG 3 |
| M2 | MG 6 |
| EC_i | EC 4, 5 |
| EC_o | EC 0, 9, 17 |

Input: `04_batchcorrection/schizo_merge_afbc.rds` from the merge step. State
labels are assigned by fine cluster on the merged cell IDs, as defined by the
MG-state script and the original v6 EC mapping. No pseudotime estimate or
previously computed `ec_state`/`mg_state` label enters the fits.

The original scripts report R 4.1.1 and Seurat 4.4.0; they do not pin a
CellChat package/DB release. Use the original CellChat installation if available
to reproduce the reported probabilities. Runs use the normalized `RNA` data
slot (not the COBRA assay), the complete bundled mouse database, the original
overexpression and communication-probability defaults, and
`filterCommunication(min.cells=10)`. The CellChat version and R session
information are recorded in the output. Fits run serially by batch;
`CCI_WORKERS` may be set to parallelize within a batch (default: 1).

| Output under the project root | Contents |
| --- | --- |
| `10_cci/cellchat_1_v6.rds`, `10_cci/cellchat_2_v6.rds` | Fitted CellChat objects for batches 1 and 2 |
| `plots/cci_v6/batch{1,2}/screening_results.rds` | Both directions, with all tested LR scores and p-values; includes undetected and unselected pairs |
| Same folder: `group_sizes.csv`, `*_LR_screening.csv`, `*_all_pair_scores.csv` | Cell counts, full tested LR rosters, and per-MG paired EC scores |

Existing original fits can be converted to the complete score caches without
rerunning inference:

```sh
Rscript codes/10_cci/cci.R --from-fits
```

`FIG_PROJECT_ROOT` overrides the detected project root. To read checkpoints
from a separate data tree, set `FIG_DATA_ROOT` (or `CLOZ_DATA`): it is searched
before the project root. New fits and caches are written to the project root.
Use a separate output root if you wish to preserve existing fits and caches.

The cache preserves the original exploratory EC-screen flags (nominal
`p < 0.01`, twofold when both sides are detected, the same EC group favored
in at least two MG states). **Those flags do not restrict the raw LR roster.**
The manuscript rendering scripts `codes/figure_scripts/figure7.R` and
`codes/figure_scripts/figureS7.R` independently apply their requested detection,
state-preference and cross-batch rules to those raw scores.
