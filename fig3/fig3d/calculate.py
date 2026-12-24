#!/usr/bin/env python3
"""Compute Fig. 3d rate-cosine labels from archived scEU-seq model outputs.

By default this script rebuilds the figure tables from the bundled per-gene
calculation cache.  Supplying ``--work-root`` reruns the full calculation from
the archived H5AD inputs.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


LABELS = ("Cooperative", "Neutral", "Destabilizing")


def as_dense(value) -> np.ndarray:
    return value.toarray() if hasattr(value, "toarray") else np.asarray(value)


def classify(values: np.ndarray) -> np.ndarray:
    return np.select(
        [values > 0.5, values < -0.5],
        ["Cooperative", "Destabilizing"],
        default="Neutral",
    )


def zscore_rows(values: np.ndarray) -> np.ndarray:
    centered = values - values.mean(axis=1, keepdims=True)
    scale = values.std(axis=1, ddof=1, keepdims=True)
    return np.divide(centered, scale, out=np.zeros_like(centered), where=scale > 0)


def process_mean(values: np.ndarray, process: np.ndarray) -> np.ndarray:
    ordered = np.unique(process)
    return np.vstack([values[process == point].mean(axis=0) for point in ordered]).T


def rate_cosine(adata, cells: pd.Index, genes: list[str], process: np.ndarray) -> np.ndarray:
    subset = adata[cells, genes]
    alpha = process_mean(as_dense(subset.layers["alpha"]), process)
    gamma = process_mean(as_dense(subset.layers["gamma"]), process)
    alpha_z = zscore_rows(alpha)
    gamma_z = zscore_rows(gamma)
    return np.divide(
        np.einsum("ij,ij->i", alpha_z, gamma_z),
        np.linalg.norm(alpha_z, axis=1) * np.linalg.norm(gamma_z, axis=1),
        out=np.zeros(alpha_z.shape[0]),
        where=(np.linalg.norm(alpha_z, axis=1) * np.linalg.norm(gamma_z, axis=1)) > 0,
    )


def match_reference_range(values: np.ndarray, reference: np.ndarray) -> np.ndarray:
    """Use the legacy linear range match before threshold-based label calls."""
    lower, upper = values.min(), values.max()
    if upper <= lower:
        return np.full_like(values, reference.mean())
    return (values - lower) / (upper - lower) * (reference.max() - reference.min()) + reference.min()


def top_dynamic_genes(adata, cells: pd.Index, genes: list[str], process: np.ndarray) -> list[str]:
    expression = as_dense(adata[cells, genes].X)
    scores = np.array([abs(spearmanr(expression[:, index], process).statistic) for index in range(expression.shape[1])])
    selected = np.argsort(scores)[::-1][:100]
    return [genes[index] for index in selected]


def from_h5ad(work_root: Path):
    import anndata as ad

    source = work_root / "fig3_work" / "inputs"
    table = pd.read_csv(source / "sceu" / "aax3072_table-s1.csv", skiprows=1)
    table = table.dropna(subset=["gene_symbol", "cosine_similarity"]).drop_duplicates("gene_symbol").set_index("gene_symbol")
    gravity = ad.read_h5ad(source / "sceu" / "cdr_sceu_stage2.h5ad")
    celldancer = ad.read_h5ad(source / "sceu" / "cdr_sceu_celldancer.h5ad")
    reference = ad.read_h5ad(source / "rpe1" / "rpe1_cc.h5ad", backed="r")
    scvelo = ad.read_h5ad(source / "rpe1" / "rpe1_velocity_scvelo.h5ad", backed="r")

    cells = gravity.obs_names.intersection(celldancer.obs_names).intersection(reference.obs_names)
    process = pd.to_numeric(reference.obs.loc[cells, "Cell_cycle_relativePos"], errors="coerce").to_numpy()
    valid = np.isfinite(process)
    cells = cells[valid]
    process = process[valid]
    common_genes = sorted(set(gravity.var_names) & set(celldancer.var_names) & set(scvelo.var_names) & set(table.index))
    genes = top_dynamic_genes(celldancer, cells, common_genes, process)

    truth_cosine = table.loc[genes, "cosine_similarity"].to_numpy(dtype=float)
    records = []
    for method, adata in (("GRAVITY", gravity), ("CellDancer", celldancer)):
        records.append(pd.DataFrame({
            "method": method,
            "gene": genes,
            "truth_cosine": truth_cosine,
            "predicted_cosine": rate_cosine(adata, cells, genes, process),
        }))
    return pd.concat(records, ignore_index=True), len(cells)


def evaluate(scores: pd.DataFrame, output_dir: Path) -> None:
    """Recompute both evaluations from raw cosines, ignoring any cached labels."""
    columns = ["method", "gene", "truth_cosine", "predicted_cosine"]
    scores = scores[columns].copy()
    if scores.isna().any().any() or scores.duplicated(["method", "gene"]).any():
        raise ValueError("Missing data or duplicate method/gene pair")
    if not np.isfinite(scores[["truth_cosine", "predicted_cosine"]]).all().all():
        raise ValueError("Cosines must be finite")
    truth = scores.pivot(index="gene", columns="method", values="truth_cosine")
    if set(truth) != {"GRAVITY", "CellDancer"} or not truth.GRAVITY.equals(truth.CellDancer):
        raise ValueError("Both methods must have the same genes and reference cosines")

    metrics = []
    records = []
    for method, group in scores.groupby("method", sort=False):
        group = group.copy()
        reference = group.truth_cosine.to_numpy()
        predicted = group.predicted_cosine.to_numpy()
        group["truth_label"] = classify(reference)
        group["raw_label"] = classify(predicted)
        group["predicted_cosine_range_matched"] = match_reference_range(predicted, reference)
        group["range_matched_label"] = classify(group.predicted_cosine_range_matched.to_numpy())
        records.append(group)
        rho = float(spearmanr(reference, predicted)[0])
        for mode in ("raw", "range_matched"):
            labels = group[mode + "_label"]
            cm = pd.crosstab(group.truth_label, labels).reindex(index=LABELS, columns=LABELS, fill_value=0)
            cm.columns.name = "predicted_label"
            suffix = "raw_confusion.csv" if mode == "raw" else "label_confusion.csv"
            cm.to_csv(output_dir / f"{method.lower()}_{suffix}")
            counts = cm.sum(axis=1)
            metrics.append({
                "method": method,
                "classification": mode,
                "n_genes": len(group),
                "label_agreement_count": int(np.trace(cm)),
                "changed_from_raw": int((labels != group.raw_label).sum()),
                "macro_recall": float((np.diag(cm) / counts).mean()),
                "always_neutral_correct": int(counts["Neutral"]),
                "cosine_spearman": rho,
            })
    per_gene = pd.concat(records).rename(columns={"range_matched_label": "predicted_label"})
    per_gene[columns + ["predicted_cosine_range_matched", "truth_label", "predicted_label", "raw_label"]].to_csv(
        output_dir / "kinetic_cosine_scores.csv", index=False
    )
    comparison = pd.DataFrame(metrics)
    comparison.to_csv(output_dir / "fig3d_classification_comparison.csv", index=False)
    historical = comparison.loc[comparison.classification == "range_matched"]
    historical[["method", "label_agreement_count", "cosine_spearman"]].to_csv(
        output_dir / "fig3d_summary.csv", index=False
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    panel_dir = Path(__file__).resolve().parent
    parser.add_argument(
        "--work-root",
        type=Path,
        help="Directory containing fig3_work/inputs for a full H5AD-based recalculation.",
    )
    parser.add_argument(
        "--cached-scores",
        type=Path,
        default=panel_dir / "inputs" / "kinetic_cosine_scores.csv",
        help="Bundled per-gene cache used when --work-root is omitted.",
    )
    parser.add_argument("--output-dir", type=Path, default=panel_dir / "outputs")
    args = parser.parse_args()

    output_dir = args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    if args.work_root is None:
        scores = pd.read_csv(args.cached_scores, float_precision="round_trip")
        source = "per-gene cache"
        cells = None
    else:
        scores, cells = from_h5ad(args.work_root)
        source = "archived H5ADs"
    evaluate(scores, output_dir)
    manifest = {
        "source": source,
        "n_genes": int(scores.gene.nunique()),
        "gene_selection": "Top 100 by absolute CellDancer expression vs cell-cycle position Spearman",
        "raw": "Direct thresholds on predicted cosines",
        "range_matched": "Historical variant using the evaluation reference minimum and maximum",
        "cosine_spearman": "Raw predicted vs reference cosines on the selected genes",
    }
    if cells is not None:
        manifest["n_cells"] = cells
    (output_dir / "calculation_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
