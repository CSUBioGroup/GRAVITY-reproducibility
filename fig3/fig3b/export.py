"""Extract the per-cell values used by the RPE1 panel from archived H5ADs."""

from pathlib import Path

import numpy as np
import pandas as pd


def read_h5ad_inputs(work_root: Path) -> pd.DataFrame:
    import anndata as ad

    source = work_root / "fig3_work" / "inputs"
    # (method, path, time, embedding, projected velocity)
    specs = [
        ("reference", "rpe1/rpe1_cc.h5ad", "Cell_cycle_relativePos", "X_umap", None),
        ("GRAVITY", "sceu/cdr_sceu_stage2.h5ad", "velocity_pseudotime", "X_cdr", "velocity_cdr"),
        ("scVelo", "rpe1/rpe1_velocity_scvelo.h5ad", "dynamical_velocity_pseudotime",
         "X_umap", "dynamical_velocity_umap"),
        ("CellDancer", "sceu/cdr_sceu_celldancer.h5ad", "velocity_pseudotime", "X_cdr", "velocity_cdr"),
        ("TFvelo", "rpe1/TFvelo_all.h5ad", "velocity_pseudotime", "X_umap", "velocity_umap"),
        ("RegVelo", "rpe1/adata_processed_rpe1_regvelo.h5ad", None, "X_umap", "velocity_umap"),
    ]
    frames = []
    for method, path, time, embedding, velocity in specs:
        obj = ad.read_h5ad(source / path, backed="r")
        try:
            if not obj.obs_names.is_unique or obj.obs_names.hasnans:
                raise ValueError(f"{method} needs unique, non-null cell IDs")
            xy = np.asarray(obj.obsm[embedding])
            t = (pd.to_numeric(obj.obs[time], errors="raise").to_numpy() if time
                 else np.asarray(obj.layers["fit_t"]).mean(axis=1))
            data = {"time": t, "x": xy[:, 0], "y": xy[:, 1]}
            if velocity:
                v = np.asarray(obj.obsm[velocity])
                data.update(vx=v[:, 0], vy=v[:, 1])
            frame = pd.DataFrame(data, index=obj.obs_names).add_prefix(method + "_")
            if frames and not frame.index.sort_values().equals(frames[0].index.sort_values()):
                raise ValueError(f"{method} and the reference have different cell IDs")
            frames.append(frame)
        finally:
            obj.file.close()
    return pd.concat(frames, axis=1).rename_axis("cell_id")


if __name__ == "__main__":
    import argparse
    import sys

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-root", type=Path, required=True)
    args = parser.parse_args()
    read_h5ad_inputs(args.work_root).to_csv(sys.stdout, float_format="%.17g")
