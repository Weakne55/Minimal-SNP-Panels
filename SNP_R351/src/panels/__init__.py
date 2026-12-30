"""Последовательный отбор. Корреляции считаются только по обучающим особям."""

import numpy as np
from ..config import GRID, require
from ..inputs import genotypes


def safe_ratio(a, b):
    return np.divide(a, b, out=np.zeros_like(a, dtype=float), where=b != 0)


def panel_conflicts(x, y):
    # R34 dosage Pearson r², pairwise deletion on training animals only.
    a = (x >= 0).astype(float)
    b = (y >= 0).astype(float)
    u = x * a
    v = y * b
    n = a @ b.T
    sx = u @ b.T
    sy = a @ v.T
    vx = (u * u) @ b.T - safe_ratio(sx * sx, n)
    vy = a @ (v * v).T - safe_ratio(sy * sy, n)
    cov = u @ v.T - safe_ratio(sx * sy, n)
    ok = (n >= max(3, np.ceil(0.8 * x.shape[1]))) & (vx > 1e-6) & (vy > 1e-6)
    r2 = np.zeros_like(n)
    np.divide(cov * cov, vx * vy, out=r2, where=ok)
    return (~ok) | (r2 > 0.5 + 1e-12)


def append_ld(accepted, train, order, target):
    """Indices in train. Blocked exact greedy filter, no pool x pool allocation."""
    keep = list(accepted)
    for start in range(0, len(order), 1024):
        if len(keep) >= target:
            break
        ids = order[start : start + 1024]
        for k in range(0, len(keep), 128):
            if not len(ids):
                break
            ids = ids[~panel_conflicts(train[ids], train[keep[k : k + 128]]).any(axis=1)]
        for j in range(0, len(ids), 128):
            if len(keep) >= target:
                break
            ix = ids[j : j + 128]
            if j:
                # Newly accepted rows from earlier sub-blocks also constrain this block.
                ix = ix[~panel_conflicts(train[ix], train[keep[origin:]]).any(axis=1)]
            else:
                origin = len(keep)
            if not len(ix):
                continue
            bad = panel_conflicts(train[ix], train[ix])
            live = np.ones(len(ix), bool)
            for k, v in enumerate(ix):
                if live[k]:
                    keep.append(int(v))
                    if len(keep) >= target:
                        break
                    live[k:] &= ~bad[k, k:]
    return np.asarray(keep, dtype=np.int64)


def select(X_train, ranking, ld, size):
    """Возвращает только выбранные локусы в порядке включения."""
    require(ld in GRID["ld"] and size > 0 and ranking.row_index.is_unique, "Invalid panel request")
    require(
        ranking["rank"].is_monotonic_increasing and ranking["rank"].is_unique, "Sort ranking first"
    )
    if ld == "none":
        panel = ranking.iloc[:size].copy()
    else:
        gt = genotypes(X_train.loc[:, ranking.row_index])
        keep = append_ld([], gt, np.arange(len(gt)), size)
        panel = ranking.iloc[keep].copy()
    require(len(panel) == size, "Insufficient SNP after filtering")
    panel["ld"] = ld
    panel["panel_rank"] = np.arange(1, size + 1)
    return panel
