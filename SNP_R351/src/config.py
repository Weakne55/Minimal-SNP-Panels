"""Имена и порядок ключей в исходных таблицах R3.5.1."""

import json
from pathlib import Path
import pandas as pd

HOME = Path(__file__).resolve().parents[1]
CONFIG = HOME / "config"
GRID = json.loads((CONFIG / "grid.json").read_text())
RANKS = pd.read_csv(CONFIG / "rankings.tsv", sep="\t").ranking.tolist()
MODELS = pd.read_csv(CONFIG / "classifiers.tsv", sep="\t").classifier.tolist()
KEY = ["ranking", "ld", "classifier", "panel_size"]


def grid_keys():
    return pd.DataFrame(
        [(r, l, c, n) for l in GRID["ld"] for r in RANKS for c in MODELS for n in GRID["sizes"]],
        columns=KEY,
    )


def require(ok, message):
    if not ok:
        raise ValueError(message)
