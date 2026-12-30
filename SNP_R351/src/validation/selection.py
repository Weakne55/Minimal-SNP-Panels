"""Выбор только по прогнозам трёх внутренних частей одного Outer."""

from ..config import GRID


def choose(inner):
    df = inner[inner.ranking.ne("random") & inner.balanced_accuracy.notna()]
    df = df.sort_values(
        ["balanced_accuracy", "min_recall", "panel_size", "ranking", "ld", "classifier"],
        ascending=[False, False, True, True, True, True],
    )
    picked = {"BEST": df.index[0]}
    for name, (ba, mr) in GRID["thresholds"].items():
        ok = df[(df.balanced_accuracy >= ba - 1e-12) & (df.min_recall >= mr - 1e-12)]
        picked[name] = None if ok.empty else ok[ok.panel_size == ok.panel_size.min()].index[0]
    for prefix, fields in [
        ("BEST", ["ld"]),
        ("MODEL", ["classifier"]),
        ("LD", ["ld", "classifier"]),
        ("SIZE", ["panel_size", "classifier"]),
    ]:
        for idx, row in df.drop_duplicates(fields).iterrows():
            picked["__".join([prefix] + [str(row[col]) for col in fields])] = idx
    return picked
