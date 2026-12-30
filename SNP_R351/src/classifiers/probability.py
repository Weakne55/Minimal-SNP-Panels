"""Вероятностные модели с равными априорными вероятностями групп."""

import numpy as np


def hwe(p):
    return np.stack([(1 - p) ** 2, 2 * p * (1 - p), p * p], axis=-1)


def predict_curve(gtrain, gtest, labels, names, sizes):
    # Equal class prior; Jeffreys-smoothed allele frequencies; missing test calls contribute zero log-likelihood.
    logL = []
    for p in names:
        x = gtrain[:, labels == p]
        ac = np.maximum(x, 0).sum(axis=1)
        an = 2 * (x >= 0).sum(axis=1)
        if np.any(an == 0):
            raise ValueError("No training calls")
        f = (ac + 0.5) / (an + 1)
        g = gtest
        ll = np.where(
            g == 0,
            2 * np.log1p(-f[:, None]),
            np.where(
                g == 1,
                np.log(2) + np.log(f[:, None]) + np.log1p(-f[:, None]),
                np.where(g == 2, 2 * np.log(f[:, None]), 0),
            ),
        )
        logL.append(ll)
    cumulative = np.cumsum(np.stack(logL, axis=2), axis=0)
    for size in sizes:
        ll = cumulative[size - 1]
        calls = (gtest[:size] >= 0).sum(axis=0)
        # Do not silently give tied/no-information samples to the first class.
        tie = (np.isclose(ll, ll.max(axis=1, keepdims=True), rtol=0, atol=1e-10)).sum(axis=1) != 1
        pred = np.asarray(names, dtype=object)[ll.argmax(axis=1)]
        pred[tie | (calls == 0)] = "UNASSIGNED"
        yield size, pred, calls


def likelihood(gtr, gte, y, names, size, kind):
    gtr = gtr[:size]
    gte = gte[:size]
    ll = []
    for cls in names:
        x = gtr[:, y == cls]
        c = np.stack([(x == v).sum(1) for v in range(3)], axis=1)
        if kind == "empirical":
            pr = (c + 0.5) / (c.sum(1, keepdims=True) + 1.5)
        elif kind == "hwe_shrink":
            # Fixed shrinkage towards pooled AF, equivalent to 10 pseudoalleles.
            total = (gtr >= 0).sum(1) * 2
            pooled = (np.maximum(gtr, 0).sum(1) + 0.5) / (total + 1)
            p = (c[:, 1] + 2 * c[:, 2] + 0.5 + 10 * pooled) / (2 * c.sum(1) + 11)
            pr = hwe(p)
        else:
            p = (c[:, 1] + 2 * c[:, 2] + 0.5) / (2 * c.sum(1) + 1)
            pr = hwe(p)
        terms = np.take_along_axis(np.log(pr), np.maximum(gte, 0), axis=1)
        ll.append(np.where(gte >= 0, terms, 0).sum(0))
    ll = np.stack(ll, 1)
    pred = names[ll.argmax(1)].astype(object)
    ties = np.isclose(ll, ll.max(1, keepdims=True), atol=1e-10, rtol=0).sum(1) != 1
    pred[ties | ((gte >= 0).sum(0) == 0)] = "UNASSIGNED"
    return pred
