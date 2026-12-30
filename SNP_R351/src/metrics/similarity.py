"""Два упорядоченных набора внутри одного разбиения."""

import numpy as np
from scipy.stats import spearmanr
from ..config import require


def compare(a, b):
    left = {v: i for i, v in enumerate(a)}
    right = {v: i for i, v in enumerate(b)}
    require(len(left) == len(a) > 0 and len(right) == len(b) > 0, "Empty or duplicated SNP")
    common = left.keys() & right.keys()
    rho = np.nan
    if len(common) > 1:
        rho = float(spearmanr([left[k] for k in common], [right[k] for k in common])[0])
    return {
        "shared": len(common),
        "jaccard": len(common) / len(left.keys() | right.keys()),
        "spearman": rho,
    }
