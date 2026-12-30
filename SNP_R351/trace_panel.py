#!/usr/bin/env python3
"""Разбор одной настройки по всем частям Inner или Outer без обучения.

Положите файл рядом с view.sh и выполните
python trace_panel.py beluga outer js_hwe global05 hwe_shrink 40
"""
import argparse
import os
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd

from src.config import GRID, HOME, KEY, MODELS, RANKS, require
from src.inspect_result import filter_config, panel, read
from src.splits.membership import schedule


def compare(values, saved, context):
    for name, value in values.items():
        require(np.isclose(value, saved[name], rtol=0, atol=1e-10),
                f"{context} / {name} — получено {value}, в таблице {saved[name]}")


def measure(frame):
    """Независимая сверка метрик по таблице назначений."""
    y, p = frame.truth, frame.prediction
    counts = y.value_counts().sort_index()
    tp = y[y == p].value_counts().reindex(counts.index, fill_value=0)
    assigned = p.value_counts().reindex(counts.index, fill_value=0)
    recall = tp / counts
    return {
        **{"recall_" + k: v for k, v in recall.items()},
        "balanced_accuracy": recall.mean(),
        "min_recall": recall.min(),
        "accuracy": (p == y).mean(),
        "macro_f1": (2 * tp / (counts + assigned)).mean(),
        "n_unassigned": (p == "UNASSIGNED").sum(),
    }


def assignments(folder, split, key, row):
    with np.load(folder / "predictions" / (split + ".npz"), allow_pickle=False) as z:
        require(all(z[k][row] == v for k, v in key.items()), split + " — ключ прогноза")
        labels = z["classes"]
        codes = z["predictions"][row]
        require(np.isin(codes, np.arange(len(labels) + 1)).all(), split + " — код прогноза")
        return pd.DataFrame(dict(sample_id=z["eval_ids"], truth=labels[z["truth"]],
                                 prediction=np.append(labels, "UNASSIGNED")[codes]))


def check_split(folder, s, key, species, index_row):
    saved = filter_config(read(folder / "metrics" / (s + ".tsv.gz")), key)
    require(len(saved) == 1, s + " — конфигурация не уникальна или отсутствует")
    row = saved.iloc[0]
    require(row.status == "ok" and row.species == species and row.split == s,
            s + " — статус, вид или разбиение")
    pred = assignments(folder, s, key, saved.index[0])
    members = pd.read_csv(folder / "splits" / (s + ".tsv"), sep="\t",
                          dtype=str, keep_default_na=False)
    role = "outer_test" if folder.name == "outer" else "inner_validation"
    test = members[members.role == role]
    require(members.sample_id.is_unique and pred.sample_id.is_unique
            and set(members.role) == {role, folder.name + "_train"}
            and members.split.eq(s).all()
            and len(test) == index_row.n_eval and len(members) == index_row.n_in_scope
            and len(members) - len(test) == index_row.n_train
            and dict(zip(test.sample_id, test.population)) == dict(zip(pred.sample_id, pred.truth)),
            s + " — проверьте ID, роли и популяции")
    scores = measure(pred)
    compare(scores, row, s)
    snps = panel(folder, s, key["ranking"], key["ld"], key["panel_size"])
    require(snps.row_index.is_unique and snps.panel_rank.tolist() == list(range(1, len(snps)+1)),
            s + " — дубли или ошибка нумерации SNP")
    return members, pred, snps, {"origin": row.origin, **scores}


def check_repeats(folder, key, pred, n_splits):
    saved = filter_config(read(folder / "repeats.tsv.gz"), key).set_index("repeat")
    require(saved.index.is_unique and set(saved.index) == set(range(1, GRID["repeats"]+1)),
            "Неполный список повторов")
    expected = 1 if folder.name == "outer" else GRID["outer"] - 1
    counts = pd.crosstab(pred.sample_id, pred["repeat"])
    require((counts == expected).all().all() and pred.groupby("sample_id").truth.nunique().eq(1).all(),
            "Нарушена кратность проверок особей или поменялись метки")
    rows = []
    for rep, block in pred.groupby("repeat"):
        values = measure(block)
        compare(values, saved.loc[rep], f"Повтор {rep}")
        rows.append({"repeat": rep, **values})
    repeats = pd.DataFrame(rows)
    require(len(repeats) == len(saved), "Не все повторы представлены")
    summary = filter_config(read(folder / "summary.tsv.gz"), key)
    require(len(summary) == 1, "Неверное число строк в сводке")
    source = summary.iloc[0]
    require(source.n_expected == source.n_valid == n_splits and source.n_repeats == len(repeats),
            "Неполная сводка")
    metrics = repeats.drop(columns="repeat").rename(columns={"balanced_accuracy": "BA"})
    check = pd.concat([metrics.mean(), metrics.std(ddof=1).add_suffix("_sd")])
    compare(check.to_dict(), source, "Средние и стандартные отклонения")
    return repeats, summary


def trace(args):
    folder = HOME / "results" / args.species / args.stage
    key = {k: getattr(args, k) for k in KEY}
    idx = read(HOME / "results/index.tsv")
    idx = idx[(idx.species == args.species) & (idx.stage == args.stage)].set_index("split")
    splits = [(r, s) for r, _, i, s in schedule() if bool(i) == (args.stage == "inner")]
    require(idx.index.is_unique and set(idx.index) == {s for _, s in splits}, "Проверьте index.tsv")
    people, forecasts, panels, metrics = [], [], [], []
    for r, s in splits:
        m, p, snps, values = check_split(folder, s, key, args.species, idx.loc[s])
        people.append(m)
        forecasts.append(p.assign(split=s, repeat=r, correct=p.truth == p.prediction))
        panels.append(snps.assign(split=s, repeat=r))
        metrics.append(dict(split=s, repeat=r, **values))
    pred = pd.concat(forecasts, ignore_index=True)
    selected = pd.concat(panels, ignore_index=True)
    repeats, summary = check_repeats(folder, key, pred, len(splits))
    freq = selected.groupby(["row_index", "chrom", "pos", "ref", "alt"], as_index=False,
                            dropna=False).agg(n_splits=("split", "nunique"),
                                             median_rank=("panel_rank", "median"))
    require(freq.row_index.is_unique, "У одного ID разные координаты")
    freq["fraction"] = freq.n_splits / len(splits)
    freq = freq.sort_values(["n_splits", "median_rank", "row_index"], ascending=[False, True, True])
    cm = pd.crosstab([pred["repeat"], pred.truth], pred.prediction)
    cm = cm.reindex(columns=sorted(pred.truth.unique())+["UNASSIGNED"], fill_value=0).reset_index()
    return dict(splits=pd.concat(people), panels=selected, frequency=freq, predictions=pred,
                confusion_by_repeat=cm, metrics=pd.DataFrame(metrics), repeats=repeats, summary=summary)


def describe(args, tables):
    row = tables["summary"].iloc[0]
    f = tables["frequency"]
    n = len(tables["metrics"])
    before = len(tables["panels"]) - tables["panels"].raw_rank.count()
    return f"""# Проверка одной конфигурации R3.5.1

Вид `{args.species}` · {args.stage.capitalize()} · {args.panel_size} SNP
Ранжирование `{args.ranking}` · LD `{args.ld}` · классификатор `{args.classifier}`

Проверены {n} разбиений и {int(row.n_repeats)} повторов. Всего {len(tables['predictions'])} прогнозов
для {tables['predictions'].sample_id.nunique()} уникальных особей.
Средняя BA **{row.BA:.4%}**, стандартное отклонение {100*row.BA_sd:.4f} п.п.
Средний минимум полноты по группам **{row.min_recall:.4%}**.

Встречалось {len(f)} разных SNP. Из них {int((f.n_splits == n).sum())} вошли во все {n} панелей.
Для {before} включений SNP исходный ранг за пределами сохранённого списка.
Состав панели определялся отдельно в каждой обучающей части.

## Как повторить проверку

1. В `splits.tsv` найдите особей и роли. Соединяйте таблицы по split и sample_id.
2. В `panels.tsv` указаны позиции после отбора и исходный ранг, если он сохранён.
   В `frequency.tsv` доля включений считается по разбиениям. Это не частота аллеля.
3. В `predictions.tsv` сравните truth и prediction. Отказ считается ошибкой.
4. В `metrics.tsv` каждая строка относится к одному разбиению. В `confusion_by_repeat.tsv`
   объединены прогнозы частей одного повтора. Строки обозначают истинные группы.
5. В `repeats.tsv` BA равна среднему долей правильных ответов по группам одного повтора.
   В Outer особь учитывается один раз за повтор, в Inner трижды.
6. В `summary.tsv` приведены средние пяти повторов и выборочные стандартные отклонения.
   Все доли в таблицах записаны от 0 до 1. Метрики сверены с допуском 1e-10.

Проверена фиксированная конфигурация сетки. Подбор по Inner записан отдельно в nested.
Ранжирование и модель заново не рассчитывались. Таблицы содержат идентификаторы особей.
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("species", choices=GRID["species"])
    parser.add_argument("stage", choices=["inner", "outer"])
    parser.add_argument("ranking", choices=RANKS, metavar="RANKING")
    parser.add_argument("ld", choices=GRID["ld"])
    parser.add_argument("classifier", choices=MODELS, metavar="MODEL")
    parser.add_argument("panel_size", type=int, choices=GRID["sizes"], metavar="N")
    args = parser.parse_args()
    os.umask(0o077)
    dest = HOME / "traces"
    require(not dest.is_symlink(), "Ожидается обычная папка traces")
    tables = trace(args)
    note = describe(args, tables)
    dest.mkdir(exist_ok=True)
    prefix = "_".join(str(v) for v in vars(args).values()) + "_"
    directory = Path(tempfile.mkdtemp(prefix=prefix, dir=dest))
    for name, table in tables.items():
        table.to_csv(directory / (name + ".tsv"), sep="\t", index=False, na_rep="NA")
    (directory / "README.md").write_text(note, encoding="utf-8")
    print(note.split("##")[0])
    print(tables["repeats"][["repeat", "balanced_accuracy", "min_recall"]].to_string(index=False))
    print("OK", directory)


if __name__ == "__main__":
    main()
