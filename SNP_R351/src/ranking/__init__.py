"""Все 61 способ используют только обучающие генотипы и метки."""

from itertools import combinations
import numpy as np
import pandas as pd
from scipy.special import rel_entr
from ..config import RANKS, require
from ..inputs import genotypes, labels
from .formulas import (
    divide,
    wc_fst,
    hudson_components,
    pair_summary,
    entropy,
    probabilities,
    pair_distances,
    DIST_NAMES,
    hash64,
    random_scores,
)


def genotype_counts(X_train, y_train):
    g = genotypes(X_train)
    y = labels(X_train, y_train)
    return np.stack(
        [
            np.stack([(g[:, y == name] == v).sum(1) for v in range(3)], axis=1)
            for name in np.unique(y)
        ],
        axis=1,
    )


def distance_scores(counts):
    """Арифметическое среднее по неупорядоченным парам популяций."""
    total = np.zeros((len(counts), len(DIST_NAMES)))
    pairs = list(combinations(range(counts.shape[1]), 2))
    probs = probabilities(counts, 0.5)
    for i, j in pairs:
        blocks = [pair_distances(p[:, i], p[:, j], k > 0) for k, p in enumerate(probs)]
        total += np.column_stack(blocks)
    return total / len(pairs)


def score_counts(counts, rows):
    """Считаем связанные формулы одновременно, чтобы не повторять расчёт частот."""
    # n — число вызванных генотипов в группе, N — для всего локуса.
    c = counts.astype(np.float64)
    n = c.sum(2)
    N = n.sum(1)
    if np.any(n <= 0):
        raise ValueError("Missing all calls in population")
    # ac и an — числа альтернативных и всех вызванных аллелей.
    ac = c[:, :, 1] + 2 * c[:, :, 2]
    an = 2 * n
    p = ac / an
    k = p.shape[1]
    i, j = np.triu_indices(k, 1)
    d = np.abs(p[:, i] - p[:, j])
    pb = p.mean(1)
    # Сглаживание Джеффриса добавляет по половине наблюдения аллеля.
    ps = (ac + 0.5) / (an + 1)
    emp = c / n[:, :, None]
    allg = c.sum(1)
    a = np.stack([1 - p, p], -1)
    priv = (a > 0).sum(1) == 1
    hs = (2 * p * (1 - p)).mean(1)
    ht = 2 * pb * (1 - pb)
    rest = (ac.sum(1)[:, None] - ac) / (an.sum(1)[:, None] - an)
    eqrest = (k * pb[:, None] - p) / (k - 1)
    out = {"random": random_scores(rows, 42)}
    out.update(
        max_delta_AF=d.max(1),
        mean_pairwise_delta_AF=d.mean(1),
        min_delta_AF=d.min(1),
        rms_delta_AF=np.sqrt((d * d).mean(1)),
        mean_smoothed_delta_AF=np.abs(ps[:, i] - ps[:, j]).mean(1),
        af_variance=p.var(1),
        max_one_vs_rest_delta_AF=np.abs(p - rest).max(1),
        max_ovr_equal=np.abs(p - eqrest).max(1),
        private_allele_count=priv.sum(1),
        private_allele_strength=(a.max(1) * priv).sum(1),
        fixed_difference_count=(d == 1).sum(1),
        nei_gst=divide(ht - hs, ht),
        jost_D=divide(k * (ht - hs), (k - 1) * (1 - hs)),
        weir_cockerham_theta=wc_fst(c),
    )
    # Попарные оценки дифференциации.
    w = []
    h = []
    hn = []
    hd = []
    for a0, b0 in zip(i, j):
        w.append(wc_fst(c[:, [a0, b0], :]))
        num, den = hudson_components(p, an, a0, b0)
        h.append(divide(num, den))
        hn.append(num)
        hd.append(den)
    for name, val in [("wc_pair", w), ("hudson_fst_pair", h)]:
        for tag, v in zip(("mean", "min", "max"), pair_summary(np.stack(val, axis=1))):
            out[name + "_" + tag] = v
    out["hudson_fst_global"] = divide(
        np.sum(hn, 0), np.sum(hd, 0)
    )  # pooled components across pair contrasts
    # Критерии независимости и различия дозировок.
    expected = n[:, :, None] * allg[:, None, :] / N[:, None, None]
    chi = np.divide((c - expected) ** 2, expected, out=np.zeros_like(c), where=expected > 0).sum(
        (1, 2)
    )
    gt = np.maximum(0, 2 * rel_entr(c, expected).sum((1, 2)))
    df = np.minimum(k - 1, (allg > 0).sum(1) - 1)
    mu = 2 * p
    grand = ac.sum(1) / N
    ssb = (n * (mu - grand[:, None]) ** 2).sum(1)
    vp = (c * (np.arange(3) - mu[:, :, None]) ** 2).sum(2)
    ssw = vp.sum(1)
    with np.errstate(divide="ignore", invalid="ignore"):
        f = (ssb / (k - 1)) / (ssw / (N - k))
        fisher = mu.var(1) / (vp / n).mean(1)
    ar = np.cumsum(allg, axis=1) - allg + (allg + 1) / 2
    rs = (c * ar[:, None, :]).sum(2)
    H = 12 * (rs**2 / n).sum(1) / (N * (N + 1)) - 3 * (N + 1)
    correction = 1 - (allg**3 - allg).sum(1) / (N**3 - N)
    # Взаимная информация и качество одного маркера.
    mi_emp = gt / (2 * N)
    mi_eq = np.maximum(0, entropy(emp.mean(1)) - entropy(emp).mean(1))
    hp = entropy(n / N[:, None])
    hg = entropy(allg / N[:, None])
    hgeq = entropy(emp.mean(1))
    hwe = np.stack([(1 - ps) ** 2, 2 * ps * (1 - ps), ps**2], -1)
    q = (c + 0.5) / (n[:, :, None] + 1.5)
    out.update(
        chi2=chi,
        g_test=gt,
        cramers_v=np.sqrt(divide(chi, N * df)),
        anova_F=f,
        fisher_score_equal=fisher,
        kruskal_wallis=np.maximum(0, divide(H, correction)),
        rosenberg_In=np.maximum(0, entropy(a.mean(1)) - entropy(a).mean(1)),
        genotype_MI=mi_eq,
        genotype_MI_empirical_prior=mi_emp,
        normalized_genotype_MI=divide(mi_eq, hgeq),
        nmi_symmetric=divide(mi_emp, np.sqrt(hp * hg)),
        bayes_single_snp=hwe.max(1).sum(1) / k,
        bayes_single_snp_emp=q.max(1).sum(1) / k,
    )
    # Mean over all unordered population pairs. Two directional divergences use max direction.
    D = distance_scores(counts)
    rename = {"kl_maxdir": "kl_max", "renyi2_maxdir": "renyi2_max"}
    for idx, method in enumerate(DIST_NAMES):
        metric, rep = method.rsplit("_", 1)
        metric = rename.get(metric, metric)
        rep = "alleles" if rep == "allele" else rep
        out[metric + "_" + rep] = D[:, idx]
    return out


def score_all(X_train, y_train):
    """Строка на SNP, столбец на метод. Вход уже прошёл фильтр S2 на обучении."""
    counts = genotype_counts(X_train, y_train)
    ids = X_train.columns.to_numpy()
    values = score_counts(counts, ids)
    require(set(values) == set(RANKS), "Inconsistent method list")
    return pd.DataFrame(values, index=pd.Index(ids, name="row_index"))[RANKS]


def ordered(scores, method):
    """Пропускаем неопределённые значения. При равенстве используем исходное правило R3.4."""
    v = scores[method].dropna()
    ids = v.index.to_numpy()
    order = np.lexsort((hash64(ids, 42), -v.to_numpy()))
    return pd.DataFrame(
        {
            "ranking": method,
            "rank": np.arange(1, len(v) + 1),
            "row_index": ids[order],
            "score": v.to_numpy()[order],
        }
    )


def rank(X_train, y_train, method):
    require(method in RANKS, "Unknown ranking")
    return ordered(score_all(X_train, y_train), method)
