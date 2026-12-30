"""Единый вход и выход для 15 классификаторов. Метки проверки не передаются."""

import warnings
import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.utils.class_weight import compute_sample_weight
from ..inputs import genotypes, labels
from ..config import MODELS, require
from .models import make_model
from .probability import predict_curve, likelihood


def impute(train, test):
    """Средняя дозировка для каждого SNP определяется только по обучению."""
    x = train.astype(np.float32)
    x[x < 0] = np.nan
    mu = np.nanmean(x, axis=1)
    require(np.isfinite(mu).all(), "Missing training genotypes")
    return tuple(np.where(g < 0, mu[:, None], g).T.astype(np.float32) for g in (train, test))


def predict(method, X_train, y_train, X_eval):
    require(method in MODELS, "Unknown classifier")
    require(X_train.columns.equals(X_eval.columns), "Mismatch in SNP or order")
    require(X_train.index.intersection(X_eval.index).empty, "Training and evaluation IDs overlap")
    train, test = genotypes(X_train), genotypes(X_eval)
    y = labels(X_train, y_train)
    names, codes = np.unique(y, return_inverse=True)
    size = len(train)
    if method == "hwe":
        out = next(predict_curve(train, test, y, names, [size]))[1]
    elif method in ("hwe_shrink", "empirical"):
        out = likelihood(train, test, y, names, size, method)
    else:
        x, z = impute(train, test)
        if method == "centroid":
            means = np.stack([x[y == g].astype(float).mean(0) for g in names])
            squared = ((z[:, None, :] - means[None, :, :]) ** 2).sum(2)
            pred = squared.argmin(1)
        else:
            model = make_model(method, len(names), len(y))
            options = {}
            if method in ("catboost", "lightgbm", "xgboost"):
                options["sample_weight"] = compute_sample_weight("balanced", codes)
            with warnings.catch_warnings():
                warnings.simplefilter("error", ConvergenceWarning)
                try:
                    model.fit(x, codes, **options)
                except ConvergenceWarning:
                    if method != "svm":
                        raise
                    model.set_params(max_iter=1000000).fit(x, codes)
            pred = np.asarray(model.predict(z)).reshape(-1).astype(int)
        out = names[pred].astype(object)
        out[(test >= 0).sum(axis=0) == 0] = "UNASSIGNED"
    return pd.Series(out, index=X_eval.index, name="prediction")
