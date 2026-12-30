"""Одна таблица для сравнения одного метода между всеми разбиениями одного уровня."""

import argparse
from ..config import HOME, GRID, RANKS
from ..inspect_result import panel, read


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("species", choices=GRID["species"])
    p.add_argument("stage", choices=["inner", "outer"])
    p.add_argument("ranking", choices=RANKS, metavar="RANKING")
    p.add_argument("ld", choices=GRID["ld"])
    p.add_argument("size", type=int, choices=GRID["sizes"])
    a = p.parse_args()
    root = HOME / "results"
    index = read(root / "index.tsv")
    splits = index[(index.species == a.species) & (index.stage == a.stage)].split
    for i, s in enumerate(splits):
        x = panel(root / a.species / a.stage, s, a.ranking, a.ld, a.size)
        x.insert(0, "split", s)
        print(x.to_csv(sep="\t", header=i == 0, index=False, na_rep="NA"), end="")


if __name__ == "__main__":
    main()
