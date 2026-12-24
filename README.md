# GRAVITY reproducibility

Lightweight scripts and rendered outputs for reproducing selected figures from
the GRAVITY study.

## Layout

- `fig2/`: simulation benchmark panels and BATC robustness analysis.
- `fig3/`: embryonic brain and cell-cycle case-study panels.

Each subdirectory contains a `plot.py` script that writes its panel to an
`outputs/` directory. The corresponding `inputs/` directory contains the
tables, cached method results, or image assets needed by that panel. Panels
requiring a calculation step also include a separate `calculate.py` or
`compute_batc.py` script.

`fig2b`--`fig2e` contain the per-method data used to render the simulation
velocity fields. `fig2f`, `fig2g`, and `fig3c` contain the score or kinetic-rate
tables. `fig3a` contains method-specific images for composition. `fig3b` and
`fig3d` can run from the bundled exports or from archived model outputs.

## Figure corrections

- **Fig. 2f.** The average is the unweighted mean of the four topology scores.
  The corrected means are 0.527425 for GRAVITY and 0.474600 for scVelo, a
  difference of 0.052825 BATC. On the quadrifurcating dataset, scVelo scores
  0.7729 and GRAVITY scores 0.5873. The script exports the values used by the bars.
- **Fig. 3b.** The figure and Spearman table now use the same exported model
  outputs, aligned by cell ID. The earlier repository version plotted two
  different pseudotime exports under fixed titles. The provenance and both sets
  of scores are documented in [the figure inputs](fig3/fig3b/inputs/README.md).
- **Fig. 3c–d.** The panels use Cooperative for cosine values above 0.5,
  Destabilizing below −0.5, and Neutral for the inclusive interval between them.
  The historical Fig. 3d classification scales predictions using the reference
  extrema from the 100 evaluated genes. Its figure is `fig3d.png` and the
  raw-threshold panel is `fig3d_raw.png`. The comparison table includes counts,
  macro recall, and the always-Neutral baseline. Spearman uses continuous raw
  cosines on the same 100 genes, selected by the absolute correlation between
  CellDancer expression and cell-cycle position.

## Usage

Run a directly reproducible panel from the repository root, for example:

```bash
python fig2/fig2f/plot.py
python fig3/fig3b/plot.py
python fig3/fig3c/plot.py
python fig3/fig3d/calculate.py
python fig3/fig3d/plot.py
```

PNG figure assets are versioned directly in Git.

## Repository preparation

Codex assisted with organizing the reproducibility directory and its figure
rendering scripts. All analyses, source data and scientific results originate
from the GRAVITY study.
