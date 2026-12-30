"""Автономный HTML R3.5.1. Использует только проверенные таблицы и сохранённые прогнозы."""

import base64, gzip, json, tempfile, os
from pathlib import Path
import numpy as np
import pandas as pd
from ..config import HOME, RANKS, GRID, require
from ..export import verify
from ..splits.membership import schedule

# Порядок подписей в исходной легенде HTML.
MODELS = "hwe_shrink hwe empirical lr_l2 ridge svm rbf knn centroid gaussian_nb rf extra catboost xgboost lightgbm".split()
LD = GRID["ld"]
SIZES = GRID["sizes"]
INDEX = pd.MultiIndex.from_product(
    [LD, RANKS, MODELS, SIZES], names=["ld", "ranking", "classifier", "panel_size"]
)


def read(path):
    return pd.read_csv(path, sep="\t")


def embed(stream, key, payload):
    if isinstance(payload, dict):
        payload = json.dumps(payload, separators=(",", ":")).encode()
    binary = base64.b64encode(gzip.compress(payload, compresslevel=3, mtime=0))
    stream.write(
        f'<script type="application/octet-stream" id="{key}">'.encode() + binary + b"</script>\n"
    )


def confusion(z, k):
    src = pd.MultiIndex.from_arrays([z[x] for x in INDEX.names])
    order = src.get_indexer(INDEX)
    require(min(order) >= 0, "Missing configurations")
    p = z["predictions"][order]
    y = z["truth"]
    cm = np.zeros((len(INDEX), k, k + 1), np.uint16)
    for i in range(k):
        subset = p[:, y == i]
        for j in range(k + 1):
            cm[:, i, j] = (subset == j).sum(1)
    return cm


def write_loci(stream, tag, frames, panels, metadata):
    """Локальный словарь координат. В панели хранится индекс в словаре, не геномная позиция."""
    df = pd.concat(frames, ignore_index=True).drop_duplicates().sort_values("row_index")
    require(df.row_index.is_unique, "Inconsistent genomic coordinates")
    ids = df.row_index.to_numpy()
    a = np.stack(panels)
    keys = np.searchsorted(ids, a)
    require((ids[keys] == a).all(), "Missing markers")
    chromosome, chrom = pd.factorize(df.chrom)
    alleles, allele_labels = pd.factorize(df.ref + ":" + df.alt)
    require(
        len(chrom) < 65536 and len(allele_labels) < 256 and len(ids) < 2**24, "Dictionary too large"
    )
    metadata.update(ct=chrom.tolist(), at=allele_labels.tolist(), count=len(df))
    embed(stream, "cv" + tag, metadata)
    catalog = (
        np.diff(ids, prepend=0).astype("<i4").tobytes()
        + np.diff(df.pos, prepend=0).astype("<i4").tobytes()
        + chromosome.astype("<u2").tobytes()
        + alleles.astype("u1").tobytes()
    )
    embed(stream, "l" + tag, catalog)
    # Одинаковые списки храним один раз. Шаблон читает три байта на индекс.
    unique, inverse = np.unique(keys.reshape(-1, 1000), axis=0, return_inverse=True)
    packed = unique.astype("<u4").view("u1").reshape(-1, 4)[:, :3].T.tobytes()
    embed(stream, "p" + tag, inverse.astype("<u2").tobytes() + packed)


def species_report(stream, base, tag):
    choices = read(base / "nested/choices.tsv.gz")
    selected = {target: [None] * 20 for target in choices.target.unique()}
    population = {}
    folds = []
    catalog = []
    panels = []
    for level, phase in enumerate(["inner", "outer"]):
        folder = base / phase
        sessions = [(r, s) for r, o, i, s in schedule() if (i == 0) == (phase == "outer")]
        for fold, (repeat, s) in enumerate(sessions):
            folds.append(s)
            with np.load(folder / "predictions" / (s + ".npz"), allow_pickle=False) as z:
                labels = z["classes"].tolist()
                k = len(labels)
                if fold == 0:
                    total = np.zeros((len(INDEX), 5, k, k + 1), np.uint16)
                cm = confusion(z, k)
                total[:, repeat - 1] += cm
                population.update(zip(z["eval_ids"], z["truth"]))
            if level:
                for t in choices[choices.split == s].itertuples():
                    if t.status == "inner_target_unmet":
                        continue
                    idx = INDEX.get_loc((t.ld, t.ranking, t.classifier, int(t.panel_size)))
                    selected[t.target][fold] = [
                        2 * RANKS.index(t.ranking) + LD.index(t.ld),
                        MODELS.index(t.classifier),
                        int(t.panel_size),
                        cm[idx].ravel().tolist(),
                        t.inner_BA,
                        t.inner_min_recall,
                    ]
            data = [read(folder / name / (s + ".tsv.gz")) for name in ["rankings", "panels"]]
            panels.append(np.stack([tab[r].values for r in RANKS for tab in data]).astype("i4"))
            catalog.append(read(folder / "loci" / (s + ".tsv.gz")))
        require(total.max() < 256, "Count too large for HTML template")
        embed(stream, "m" + tag + str(level), total.astype("u1").tobytes())
    metadata = dict(
        O=selected,
        C=MODELS,
        S=SIZES,
        G=labels,
        N=np.bincount(list(population.values())).tolist(),
        folds=folds,
    )
    write_loci(stream, tag, catalog, panels, metadata)


def main():
    dst = HOME / "reports/SNP_Atlas_R35.html"
    if dst.exists():
        print("SKIP", dst)
        return
    verify(HOME / "results")
    dst.parent.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dst.parent) as tmp:
        path = Path(tmp) / dst.name
        with path.open("wb") as stream:
            stream.write(Path(__file__).with_name("template.html").read_bytes())
            for i, sp in enumerate(["polar_bear", "beluga"]):
                print("HTML", sp, flush=True)
                species_report(stream, HOME / "results" / sp, str(i))
            stream.write(b"<script>start()</script></html>")
        os.link(path, dst)
    print(dst, dst.stat().st_size)


if __name__ == "__main__":
    main()
