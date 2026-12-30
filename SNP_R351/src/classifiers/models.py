"""Настройки исходной сетки R3.5.1. Каждый вызов создаёт новую модель."""

from sklearn.linear_model import LogisticRegression, RidgeClassifier
from sklearn.svm import LinearSVC, SVC
from sklearn.neighbors import KNeighborsClassifier
from sklearn.naive_bayes import GaussianNB
from sklearn.ensemble import ExtraTreesClassifier, RandomForestClassifier
import numpy as np


def make_model(name, n_classes, n_train):
    if name == "lr_l2":
        return LogisticRegression(
            solver="lbfgs", C=1.0, max_iter=1000, class_weight="balanced", random_state=42
        )
    if name == "svm":
        return LinearSVC(
            C=0.1, dual=True, class_weight="balanced", max_iter=100000, random_state=42
        )
    if name == "rbf":
        return SVC(C=1.0, kernel="rbf", class_weight="balanced")
    if name == "extra":
        return ExtraTreesClassifier(
            n_estimators=100,
            class_weight="balanced",
            n_jobs=1,
            random_state=42,
            max_features="sqrt",
        )
    if name == "rf":
        return RandomForestClassifier(
            n_estimators=100, class_weight="balanced", n_jobs=1, random_state=42
        )
    if name == "ridge":
        return RidgeClassifier(alpha=1, class_weight="balanced", solver="cholesky")
    if name == "gaussian_nb":
        return GaussianNB(priors=np.ones(n_classes) / n_classes, var_smoothing=1e-8)
    if name == "knn":
        return KNeighborsClassifier(n_neighbors=min(3, n_train), weights="uniform")
    if name == "catboost":
        from catboost import CatBoostClassifier

        return CatBoostClassifier(
            iterations=100,
            depth=4,
            learning_rate=0.1,
            loss_function="MultiClass",
            thread_count=1,
            random_seed=42,
            verbose=False,
            allow_writing_files=False,
        )
    if name == "xgboost":
        from xgboost import XGBClassifier

        return XGBClassifier(
            n_estimators=100,
            max_depth=3,
            learning_rate=0.1,
            n_jobs=1,
            random_state=42,
            tree_method="hist",
            eval_metric="mlogloss",
        )
    if name == "lightgbm":
        from lightgbm import LGBMClassifier

        return LGBMClassifier(
            n_estimators=100,
            max_depth=3,
            num_leaves=7,
            min_child_samples=3,
            n_jobs=1,
            random_state=42,
            verbosity=-1,
        )
    raise ValueError(name)
