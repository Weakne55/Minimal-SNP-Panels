"""Сверка исходных результатов с прогнозами. Ни один классификатор не обучается."""

import numpy as np
import pandas as pd
from ..config import KEY, grid_keys, require
from ..metrics.classification import batch
from .selection import choose


def check_values(actual, expected, context):
    for k in actual.columns:
        if not np.allclose(actual[k], expected[k], atol=1e-10, rtol=0, equal_nan=True):
            raise ValueError(f"{context}: {k}")


def check_keys(df, keys, where):
    require(len(df) == len(keys), str(where) + " n")
    for k in keys:
        require(np.array_equal(df[k], keys[k]), str(where) + " " + k)


def pooled(blocks, names):
    pred = np.concatenate([p for p, y in blocks], axis=1)
    y = np.concatenate([y for p, y in blocks])
    pred[(pred == 255).any(axis=1)] = 255
    return batch(y, pred, names)


def verify_fold(folder, s, keys):
    with np.load(folder / "predictions" / (s + ".npz"), allow_pickle=False) as z:
        check_keys(pd.DataFrame({k: z[k] for k in KEY}), keys, s)
        p = z["predictions"]
        y = z["truth"]
        names = z["classes"]
    m = pd.read_csv(folder / "metrics" / (s + ".tsv.gz"), sep="\t", keep_default_na=False)
    check_keys(m, keys, s)
    require(
        m.split.eq(s).all() and m.species.eq(folder.parent.name).all() and m.status.eq("ok").all(),
        s + " wrong label or status",
    )
    require(not (p == 255).any(), s + " missing predictions")
    check_values(batch(y, p, names), m, s)
    return p, y, names


def verify_summary(folder, keys, frames):
    path = folder / "summary.tsv.gz"
    df = pd.read_csv(path, sep="\t")
    check_keys(df, keys, path)
    by_repeat = pd.read_csv(folder / "repeats.tsv.gz", sep="\t")
    require(len(by_repeat) == len(keys) * 5, "repeat size")
    for i, frame in enumerate(frames, 1):
        block = by_repeat[by_repeat["repeat"] == i]
        check_keys(block, keys, path)
        check_values(frame, block, path)
    a = np.stack([f.to_numpy(float) for f in frames])
    require(np.array_equal(np.isfinite(a[:, :, 0]).sum(0), df.n_repeats), str(path) + " n_repeats")
    for stat, vals in [("", a.mean(0)), ("_sd", a.std(0, ddof=1))]:
        cols = [("BA" if x == "balanced_accuracy" else x) + stat for x in frames[0]]
        check_values(pd.DataFrame(vals, columns=cols), df, path)


def audit(root):
    keys = grid_keys()
    choices = pd.read_csv(root / "nested/choices.tsv.gz", sep="\t")
    targets = choices.target.unique()
    require(len(targets) == 382 and len(choices) == 20 * 382, "strategies")
    frames = {k: [] for k in ["inner", "outer", "nested"]}
    groups = None
    for r in range(1, 6):
        parts = {k: [] for k in frames}
        for o in range(1, 5):
            prefix = f"r{r:02}_o{o:02}_i"
            for i in [1, 2, 3, 0]:
                s = prefix + f"{i:02}"
                phase = "inner" if i else "outer"
                p, y, names = verify_fold(root / phase, s, keys)
                if groups is None:
                    groups = names
                require(np.array_equal(groups, names), s + " labels")
                parts[phase].append((p, y))
            # Последние три блока Inner принадлежат именно текущему Outer.
            inside = pooled(parts["inner"][-3:], groups)
            selected = choose(pd.concat([keys, inside], axis=1))
            rows = choices[choices.split == s]
            require(np.array_equal(rows.target, targets), s + " targets")
            pred = np.full((len(targets), len(y)), 255, dtype="uint8")
            for j, row in enumerate(rows.itertuples()):
                ix = selected[row.target]
                if ix is None:
                    require(row.status == "inner_target_unmet", s + " threshold")
                else:
                    require(
                        row.status == "ok" and all(keys.at[ix, k] == getattr(row, k) for k in KEY),
                        s + " " + row.target,
                    )
                    require(
                        abs(row.inner_BA - inside.at[ix, "balanced_accuracy"]) < 1e-10
                        and abs(row.inner_min_recall - inside.at[ix, "min_recall"]) < 1e-10,
                        s + " selection metrics",
                    )
                    pred[j] = p[ix]
            parts["nested"].append((pred, y))
        for key in parts:
            frames[key].append(pooled(parts[key], groups))
        print(root.name, "verified repeat", r, flush=True)
    for k, v in frames.items():
        verify_summary(root / k, pd.DataFrame({"target": targets}) if k == "nested" else keys, v)
        df = pd.read_csv(root / k / "summary.tsv.gz", sep="\t")
        expected = 60 if k == "inner" else 20
        valid = (
            choices.status.eq("ok").groupby(choices.target).sum().reindex(targets).to_numpy()
            if k == "nested"
            else expected
        )
        require((df.n_expected == expected).all() and (df.n_valid == valid).all(), k + " coverage")
