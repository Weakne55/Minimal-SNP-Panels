"""Читаем фактические назначения по разбиениям. Новая рандомизация не выполняется."""

from itertools import product
import numpy as np
import pandas as pd
from ..config import GRID, require


def schedule():
    for r, o, i in product(
        range(1, GRID["repeats"] + 1), range(1, GRID["outer"] + 1), range(GRID["inner"] + 1)
    ):
        yield r, o, i, f"r{r:02}_o{o:02}_i{i:02}"


def load_membership(paths, cv_file=None):
    """В Outer проверочные ID заданы явно, в Inner обучаем на дополнении внутри Outer train."""
    tests = {}
    population = {}
    groups = {}
    for _, _, _, s in schedule():
        with np.load(paths[s], allow_pickle=False) as data:
            ids = data["eval_ids"].astype(str)
            labels = data["classes"][data["truth"]]
        tests[s] = set(ids)
        require(len(tests[s]) == len(ids) == len(labels), s + " duplicate IDs")
        for sample, name in zip(ids, labels):
            require(population.setdefault(sample, name) == name, s + " population")
    cohort = set(population)
    for r in range(1, GRID["repeats"] + 1):
        folds = [tests[s] for rep, o, i, s in schedule() if rep == r and not i]
        require(
            set.union(*folds) == cohort and sum(map(len, folds)) == len(cohort), "Outer coverage"
        )
    if cv_file is not None:
        cv = pd.read_csv(cv_file, sep="\t", dtype=str, keep_default_na=False)
        for t in cv.itertuples():
            require(
                t.relatedness_group
                and groups.setdefault(t.sample_id, t.relatedness_group) == t.relatedness_group,
                "Missing or inconsistent family",
            )
            require(population.get(t.sample_id) == t.population, "CV population")
    for r, o, i, s in schedule():
        outer_test = tests[s[:-1] + "0"]
        pool = cohort - outer_test
        if not i:
            inner = [tests[s[:-1] + str(j)] for j in range(1, GRID["inner"] + 1)]
            require(
                set.union(*inner) == pool and sum(map(len, inner)) == len(pool),
                s + " Inner coverage",
            )
        train = (pool if i else cohort) - tests[s]
        train_role, test_role = (
            ("inner_train", "inner_validation") if i else ("outer_train", "outer_test")
        )
        if cv_file is not None:
            rows = cv[
                (cv["repeat"].astype(int) == r)
                & (cv.outer_fold.astype(int) == o)
                & (cv.inner_fold.astype(int) == i)
            ]
            for role, expected in [(train_role, train), (test_role, tests[s])]:
                got = rows.loc[rows.role == role, "sample_id"]
                require(set(got) == expected and len(got) == len(expected), s + " " + role)
            require(
                not {groups[x] for x in train} & {groups[x] for x in tests[s]},
                s + " relatedness leakage",
            )
        records = [
            (
                s,
                r,
                o,
                i,
                x,
                population[x],
                groups.get(x, ""),
                train_role if x in train else test_role,
            )
            for x in sorted(train | tests[s])
        ]
        yield s, pd.DataFrame(
            records,
            columns=[
                "split",
                "repeat",
                "outer_fold",
                "inner_fold",
                "sample_id",
                "population",
                "relatedness_group",
                "role",
            ],
        )
