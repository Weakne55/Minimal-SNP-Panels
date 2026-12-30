"""Опциональные НОВЫЕ разбиения. Для R3.5.1 используйте сохранённую таблицу membership."""

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold
from ..config import GRID, require


def grouped_splits(samples, seed=42):
    """Таблица sample_id, population, relatedness_group в порядке матрицы → строка на роль."""
    require(samples.sample_id.is_unique, "Duplicate sample IDs")
    require(
        not samples[["sample_id", "population", "relatedness_group"]].isna().any().any(),
        "Missing labels",
    )
    df = samples.reset_index(drop=True).copy()
    if "matrix_index" in df:
        require(np.array_equal(df.matrix_index, np.arange(len(df))), "Incorrect matrix order")
    df["matrix_index"] = np.arange(len(df))
    rng = np.random.default_rng(seed)

    def folds(frame, n):
        splitter = StratifiedGroupKFold(
            n_splits=n, shuffle=True, random_state=int(rng.integers(2**31))
        )
        for tr, te in splitter.split(frame, frame.population, groups=frame.relatedness_group):
            train = frame.iloc[tr]
            test = frame.iloc[te]
            require(
                set(train.population) == set(test.population) == set(df.population),
                "Some classes missing. Inspect group sizes or change seed.",
            )
            require(
                not set(train.relatedness_group) & set(test.relatedness_group), "Family overlap"
            )
            yield train, test

    parts = []
    for repeat in range(1, GRID["repeats"] + 1):
        for outer, (train, test) in enumerate(folds(df, GRID["outer"]), 1):

            def add(inner, role, frame):
                parts.append(
                    frame.assign(
                        repeat=repeat,
                        outer_fold=outer,
                        inner_fold=inner,
                        role=role,
                        split=f"r{repeat:02}_o{outer:02}_i{inner:02}",
                    )
                )

            add(0, "outer_train", train)
            add(0, "outer_test", test)
            for inner, (fit, validation) in enumerate(folds(train, GRID["inner"]), 1):
                add(inner, "inner_train", fit)
                add(inner, "inner_validation", validation)
    return pd.concat(parts, ignore_index=True)
