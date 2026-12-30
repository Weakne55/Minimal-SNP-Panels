"""Общий контракт. Строки — особи, столбцы — постоянные целочисленные ID локусов."""

import pandas as pd
import numpy as np
from .config import require


def genotypes(X):
    require(
        isinstance(X, pd.DataFrame) and X.index.is_unique and X.columns.is_unique and not X.empty,
        "Expected nonempty DataFrame with unique axes",
    )
    require(
        np.issubdtype(X.columns.dtype, np.integer) and min(X.columns) >= 0,
        "Use nonnegative integer row_index for SNP",
    )
    require(X.isin([-1, 0, 1, 2]).all().all(), "Genotypes must be -1, 0, 1 or 2")
    return X.to_numpy(dtype=np.int8).T


def labels(X, y):
    require(
        isinstance(y, pd.Series) and y.index.equals(X.index) and not y.isna().any(),
        "Sample IDs and order must match",
    )
    names = y.to_numpy(str)
    require("UNASSIGNED" not in names and len(np.unique(names)) > 1, "Invalid training labels")
    return names
