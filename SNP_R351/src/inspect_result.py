"""Извлечение одного эксперимента из сохранённых данных без запуска модели."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from .config import HOME, GRID, KEY, RANKS, MODELS, require
from .metrics.classification import evaluate


def read(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False)


def filter_config(df, selection):
    mask = np.ones(len(df), dtype=bool)
    for k, v in selection.items():
        mask &= df[k].eq(v)
    return df[mask]


def panel(folder, s, r, ld, size):
    source = "rankings" if ld == "none" else "panels"
    ids = read(folder / source / (s + ".tsv.gz"))[["rank", r]].head(size)
    ids.columns = ["panel_rank", "row_index"]
    selected = ids.merge(
        read(folder / "loci" / (s + ".tsv.gz")), on="row_index", how="left", validate="1:1"
    )
    require(len(selected) == size and selected.pos.notna().all(), "Missing SNP")
    scores = folder / "scores" / (s + ".tsv.gz")
    if scores.exists():
        t = read(scores)
        raw = t[t.ranking == r][["row_index", "rank", "score"]]
    else:
        raw = read(folder / "rankings" / (s + ".tsv.gz"))[["rank", r]].rename(
            columns={r: "row_index"}
        )
    return selected.merge(
        raw.rename(columns={"rank": "raw_rank"}), how="left", on="row_index", validate="1:1"
    )


def inspect(root, species, split, ranking, ld, classifier, size):
    stage = "outer" if split.endswith("_i00") else "inner"
    top = root / species / stage
    sel = dict(zip(KEY, [ranking, ld, classifier, size]))
    data = filter_config(read(top / "metrics" / (split + ".tsv.gz")), sel)
    require(len(data) == 1, "Unknown configuration")
    row = data.index[0]
    with np.load(top / "predictions" / (split + ".npz"), allow_pickle=False) as t:
        require(all(t[k][row] == v for k, v in sel.items()), "Prediction key changed")
        labels = np.append(t["classes"], "UNASSIGNED")
        predictions = pd.DataFrame(
            {
                "sample_id": t["eval_ids"],
                "truth": labels[t["truth"]],
                "prediction": labels[t["predictions"][row]],
            }
        )
    cm = pd.crosstab(predictions.truth, predictions.prediction).reindex(
        index=labels[:-1], columns=labels, fill_value=0
    )
    recalculated = evaluate(predictions.truth, predictions.prediction)
    require(
        all(abs(data.at[row, k] - v) < 1e-10 for k, v in recalculated.items()), "Metric mismatch"
    )
    return {
        "metrics": data,
        "panel": panel(top, split, ranking, ld, size),
        "predictions": predictions,
        "confusion": cm.reset_index(),
        "repeats": filter_config(read(top / "repeats.tsv.gz"), sel),
        "summary": filter_config(read(top / "summary.tsv.gz"), sel),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("species", choices=GRID["species"])
    parser.add_argument("split")
    parser.add_argument("ranking", choices=RANKS, metavar="RANKING")
    parser.add_argument("ld", choices=GRID["ld"])
    parser.add_argument("classifier", choices=MODELS, metavar="MODEL")
    parser.add_argument("size", type=int, choices=GRID["sizes"], metavar="N")
    parser.add_argument("--root", type=Path, default=HOME / "results")
    parser.add_argument("--out", type=Path)
    a = parser.parse_args()
    require(a.split in read(a.root / "index.tsv").split.values, "Unknown split")
    tables = inspect(a.root, a.species, a.split, a.ranking, a.ld, a.classifier, a.size)
    for k in ["metrics", "summary", "confusion", "panel", "predictions"]:
        v = tables[k]
        print("\n", k, len(v), "rows")
        print(v.head(10).to_string(index=False, float_format=lambda x: f"{x:.5f}"))
    if a.out:
        a.out.mkdir(parents=True, exist_ok=False)
        for k, t in tables.items():
            t.to_csv(a.out / (k + ".tsv"), sep="\t", index=False, na_rep="NA")
        print("Saved", a.out)


if __name__ == "__main__":
    main()
