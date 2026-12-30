"""Запуск одного эксперимента на отдельной матрице прошедших S2 локусов."""

from pathlib import Path
import argparse
import pandas as pd
from .config import MODELS, RANKS, GRID, require
from .ranking import rank
from .panels import select
from .classifiers import predict
from .metrics.classification import evaluate


def run(X, membership, method, ld, model, n):
    require(membership.split.nunique() == 1, "Expected one split")
    roles = set(membership.role)
    require(
        roles in [{"outer_train", "outer_test"}, {"inner_train", "inner_validation"}],
        "Unexpected roles",
    )
    frame = membership.set_index("sample_id", verify_integrity=True)
    require(X.index.is_unique and set(frame.index) <= set(X.index), "Genotype ID mismatch")
    train = frame[frame.role.str.endswith("_train")]
    test = frame[~frame.role.str.endswith("_train")]
    if "relatedness_group" in frame:
        family = frame.relatedness_group.replace("", pd.NA)
        require(
            not (set(family.loc[train.index].dropna()) & set(family.loc[test.index].dropna())),
            "Relatedness leakage",
        )
    require(set(train.population) == set(test.population), "Missing population")
    ranked = rank(X.loc[train.index], train.population, method)
    chosen = select(X.loc[train.index], ranked, ld, n)
    ids = chosen.row_index
    pred = predict(model, X.loc[train.index, ids], train.population, X.loc[test.index, ids])
    forecasts = pd.DataFrame({"truth": test.population, "prediction": pred}).reset_index()
    metrics = evaluate(test.population, pred)
    meta = dict(
        split=membership.split.iloc[0], ranking=method, ld=ld, classifier=model, panel_size=n
    )
    return {
        "ranking": ranked,
        "panel": chosen,
        "predictions": forecasts,
        "metrics": pd.DataFrame([{**meta, **metrics}]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("genotypes", type=Path)
    parser.add_argument("split", type=Path)
    parser.add_argument("ranking", choices=RANKS, metavar="RANKING")
    parser.add_argument("ld", choices=GRID["ld"])
    parser.add_argument("classifier", choices=MODELS, metavar="MODEL")
    parser.add_argument("size", type=int)
    parser.add_argument("out", type=Path)
    a = parser.parse_args()
    X = pd.read_csv(
        a.genotypes, sep="\t", dtype={"sample_id": str}, keep_default_na=False
    ).set_index("sample_id")
    X.columns = X.columns.astype(int)
    membership = pd.read_csv(a.split, sep="\t", dtype=str, keep_default_na=False)
    results = run(X, membership, a.ranking, a.ld, a.classifier, a.size)
    a.out.mkdir(parents=True, exist_ok=False)
    for k, df in results.items():
        df.to_csv(a.out / (k + ".tsv"), sep="\t", index=False)
    print(results["metrics"].to_string(index=False))


if __name__ == "__main__":
    main()
