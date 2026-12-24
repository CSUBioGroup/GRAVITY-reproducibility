# Fig. 3b sources and reproduction

Run `python fig3/fig3b/plot.py` from the repository root. The bundled
`fig3b_cells.csv` contains cell IDs, coordinates, reference positions, method
pseudotimes, and projected velocity vectors for the 2,793 RPE1 cells. The
program calculates each title's Spearman coefficient from the same cell rows
used in the panels and writes the full precision results to
`outputs/fig3b_measured_spearman.csv`. It skips nonfinite velocity arrows and
keeps those cells in the pseudotime calculation.

The CSV comes from saved model outputs. GRAVITY and CellDancer use
`obs["velocity_pseudotime"]`, `obsm["X_cdr"]`, and `obsm["velocity_cdr"]`
from `cdr_sceu_stage2.h5ad` and `cdr_sceu_celldancer.h5ad`. The remaining
three methods use the RPE1 H5AD files listed in [h5ad.sha256](h5ad.sha256).
The reference column is `Cell_cycle_relativePos`. It has 290 distinct values
among the 2,793 cells. The export aligns each input to the reference by cell ID.

With the archived H5ADs in the locations listed in the checksums file, run the
same plot directly or regenerate the CSV using the following commands.

```bash
python fig3/fig3b/plot.py --work-root /path/to/archive
python fig3/fig3b/export.py --work-root /path/to/archive > fig3/fig3b/inputs/fig3b_cells.csv
```

The `--work-root` option uses AnnData to load the archived results. These
commands start from saved model outputs.

## Earlier repository version

Commit `2ce1836` used `gravity_pseudotime.npz` and
`celldancer_pseudotime.npz` for the GRAVITY and CellDancer plots. Those
exports, recovered from the archived reproduction directory, contain different
times and velocity vectors from the H5ADs used for the manuscript statistics.
Their correlations are preserved in
[previous_npz_measured_spearman.csv](previous_npz_measured_spearman.csv).
The old plot used fixed manuscript values in its titles.

| Method | Recomputed from historical H5ADs | Previous repository measured value |
| --- | ---: | ---: |
| GRAVITY | 0.999062 | 0.991809 |
| CellDancer | 0.988439 | 0.994891 |
| scVelo | 0.289913 | 0.289913 |
| TFvelo | 0.527104 | 0.527104 |
| RegVelo | 0.518724 | 0.518724 |
