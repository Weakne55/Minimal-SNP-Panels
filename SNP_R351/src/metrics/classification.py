"""Одна реализация для одиночного прогноза, сетки и объединённых частей повтора."""

import numpy as np
import pandas as pd
from ..config import require


def batch(truth, predictions, classes):
    """Целые коды. K означает отказ, 255 — целиком отсутствующая оценка."""
    y = np.asarray(truth)
    pr = np.atleast_2d(predictions)
    k = len(classes)
    require(
        y.ndim == 1 and len(y) == pr.shape[1] and np.array_equal(np.unique(y), np.arange(k)),
        "Ожидались все классы в проверке",
    )
    valid = (pr != 255).all(axis=1)
    p = pr[valid]
    require(
        (pr[~valid] == 255).all() and np.isin(p, np.arange(k + 1)).all(),
        "Некорректный код прогноза",
    )
    recalls = []
    f1 = []
    results = {}
    for i, name in enumerate(classes):
        actual = y == i
        tp = (p[:, actual] == i).sum(axis=1)
        recall = tp / actual.sum()
        recalls.append(recall)
        f1.append(2 * tp / (actual.sum() + (p == i).sum(axis=1)))
        results["recall_" + str(name)] = recall
    results.update(
        balanced_accuracy=np.mean(recalls, axis=0),
        min_recall=np.min(recalls, axis=0),
        accuracy=(p == y).mean(axis=1),
        macro_f1=np.mean(f1, axis=0),
        n_unassigned=(p == k).sum(axis=1),
    )
    return pd.DataFrame(results, index=np.flatnonzero(valid)).reindex(range(len(pr)))


def evaluate(truth, predictions):
    """Два вектора меток одинаковой длины → словарь скалярных метрик."""
    y = np.asarray(truth, dtype=str)
    p = np.asarray(predictions, dtype=str)
    require(y.ndim == 1 and y.shape == p.shape and len(y) > 0, "Проверьте размерности")
    names, ty = np.unique(y, return_inverse=True)
    require("UNASSIGNED" not in names, "Недопустимый истинный класс")
    labels = {s: i for i, s in enumerate(names)}
    labels["UNASSIGNED"] = len(names)
    codes = np.array([labels[s] for s in p])
    return batch(ty, codes, names).iloc[0].to_dict()
