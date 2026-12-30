"""Сборка читаемого каталога. Только чтение файлов исходного проекта."""

import argparse, fcntl, hashlib, json, shutil, tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from .config import HOME, GRID, RANKS, require
from .splits.membership import schedule, load_membership
from .validation.audit import audit


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024**2), b""):
            h.update(chunk)
    return h.hexdigest()


def verified(folder):
    require((folder / "DONE").read_text().strip() == "COMPLETE", str(folder))
    return json.loads((folder / "parameters.json").read_text())


def check_file(folder, receipt, name):
    f = folder / name
    require(sha(f) == receipt["checksums"][name], str(f) + " checksum")
    return f


def write(df, path):
    df.to_csv(
        path,
        sep="\t",
        index=False,
        compression=(
            {"method": "gzip", "compresslevel": 2, "mtime": 0} if path.suffix == ".gz" else None
        ),
    )


def get_inputs(base, sp, project):
    folder = base / sp
    info = json.loads((folder / "coverage.json").read_text())
    require(info["missing_grid_rows"] == 0 and len(info["input_hashes"]) == 80, "incomplete grid")
    if project:
        receipt = verified(folder)
        for name in receipt["checksums"]:
            check_file(folder, receipt, name)
    sources = {}
    for _, _, _, s in schedule():
        if project:
            root = project / "results" / sp / "08_validation/grid_complete_r35" / s
            require(
                sha(root / "grid/parameters.json") == info["input_hashes"][s], s + " grid changed"
            )
            grid = verified(root / "grid")
            require(
                sha(root / "prepared/parameters.json") == grid["signature"]["inputs"],
                s + " panels changed",
            )
            prep = verified(root / "prepared")
            files = {
                name: check_file(root / "grid", grid, name)
                for name in ["predictions.npz", "metrics.tsv.gz"]
            }
            for name in ["panels.npz", "loci.tsv.gz", "prefix_audit.json"]:
                if name != "prefix_audit.json" or (root / "prepared" / name).exists():
                    files[name] = check_file(root / "prepared", prep, name)
            files["prepared_receipt"] = root / "prepared/parameters.json"
            files["grid_receipt"] = root / "grid/parameters.json"
        else:
            files = {p.name: p for p in (folder / "folds" / s).iterdir() if p.is_file()}
        sources[s] = files
    return sources


def original_scores(folder, out, raw, cvsha, s, species, membership):
    receipt = verified(folder)
    sig = receipt["signature"]
    require(
        sig["cv_sha256"] == cvsha and sig["species"] == species and sig["split"] == s,
        s + " CV source",
    )
    for field, is_train in [("train_ids", True), ("eval_ids", False)]:
        expected = membership.loc[membership.role.str.endswith("_train") == is_train, "sample_id"]
        require(set(sig[field]) == set(expected), s + " membership")
    source = check_file(folder, receipt, "rankings.npz")
    scores = []
    with np.load(source, allow_pickle=False) as z:
        for r in RANKS:
            ids = z[r + "__rows"]
            v = z[r + "__scores"]
            require(
                len(np.unique(ids)) == len(ids)
                and np.array_equal(ids[:1000], raw[r])
                and len(ids) == len(v)
                and np.all(v[:-1] >= v[1:]),
                s + " R34 mismatch " + r,
            )
            scores.append(
                pd.DataFrame(
                    dict(ranking=r, rank=np.arange(1, len(ids) + 1), row_index=ids, score=v)
                )
            )
    write(pd.concat(scores, ignore_index=True), out / "scores" / (s + ".tsv.gz"))
    shutil.copyfile(folder / "parameters.json", out / "audit" / (s + ".rank.json"))


def export_species(base, sp, dst, project):
    src = base / sp
    root = dst / sp
    for phase in ["inner", "outer"]:
        folder = root / phase
        for kind in ["splits", "loci", "rankings", "panels", "metrics", "predictions", "audit"] + (
            ["scores"] if project else []
        ):
            (folder / kind).mkdir(parents=True)
    (root / "nested").mkdir()
    (root / "audit").mkdir()
    for name in ["audit.tsv", "coverage.json", "availability.tsv.gz"]:
        shutil.copyfile(src / name, root / "audit" / name)
    for tag, phase in [("inner", "inner"), ("outer_grid", "outer"), ("outer_nested", "nested")]:
        for old, new in [("summary", "summary"), ("repeat", "repeats")]:
            shutil.copyfile(src / f"{tag}_{old}.tsv.gz", root / phase / f"{new}.tsv.gz")
    shutil.copyfile(src / "outer_nested_choices.tsv.gz", root / "nested/choices.tsv.gz")
    files = get_inputs(base, sp, project)
    cv = None
    if project:
        cv = project / "results" / sp / "03_cv_splits/cv_splits.tsv"
        cvsha = sha(cv)
        shutil.copyfile(cv, root / "audit/original_cv_splits.tsv")
        for name in ["samples.tsv", "splits.tsv"]:
            shutil.copyfile(
                project / "results" / sp / "02_genotypes/s2" / name, root / "audit" / name
            )
    predicted = {s: v["predictions.npz"] for s, v in files.items()}
    for s, people in load_membership(predicted, cv):
        phase = "outer" if s.endswith("_i00") else "inner"
        folder = root / phase
        write(people, folder / "splits" / (s + ".tsv"))
        f = files[s]
        for kind, ext in [("predictions", ".npz"), ("metrics", ".tsv.gz"), ("loci", ".tsv.gz")]:
            shutil.copyfile(f[kind + ext], folder / kind / (s + ext))
        if project:
            for k in ["prepared_receipt", "grid_receipt"]:
                shutil.copyfile(f[k], folder / "audit" / (s + "." + k + ".json"))
        if "prefix_audit.json" in f:
            shutil.copyfile(f["prefix_audit.json"], folder / "audit" / (s + ".prefix.json"))
        loci = pd.read_csv(f["loci.tsv.gz"], sep="\t")
        require(loci.row_index.is_unique, s + " duplicate coordinates")
        with np.load(f["panels.npz"], allow_pickle=False) as z:
            require(
                set(z.files) == {r + "__" + l for r in RANKS for l in GRID["ld"]},
                s + " panel names",
            )
            for l, kind in [("none", "rankings"), ("global05", "panels")]:
                df = pd.DataFrame({r: z[r + "__" + l] for r in RANKS})
                require(
                    len(df) == 1000
                    and df.nunique().eq(1000).all()
                    and np.isin(df.values, loci.row_index).all(),
                    s + " panel IDs",
                )
                if l == "none" and project:
                    old = project / "results" / sp / "08_validation/grid_reuse_r34" / s / "rank"
                    original_scores(old, folder, df, cvsha, s, sp, people)
                df.insert(0, "rank", np.arange(1, 1001))
                write(df, folder / kind / (s + ".tsv.gz"))
        yield [
            sp,
            phase,
            s,
            len(people),
            int(people.role.str.endswith("_train").sum()),
            int((~people.role.str.endswith("_train")).sum()),
            len(loci),
            40260,
        ]
    audit(root)


def verify(root):
    require((root / "COMPLETE").is_file(), str(root) + " is not a complete export")
    manifest = root / "sha256.tsv"
    require(sha(manifest) == (root / "COMPLETE").read_text().strip(), "Manifest changed")
    for row in pd.read_csv(manifest, sep="\t").itertuples():
        require(sha(root / row.path) == row.sha256, "Changed file " + row.path)
    print("OK", root)


def build(base, project, out):
    if out.exists():
        verify(out)
        print("SKIP: существующая сборка проверена. Для другой сборки укажите новый --out.")
        return
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=".assembling-") as tmp:
        dst = Path(tmp) / "results"
        dst.mkdir()
        catalog = []
        for sp in GRID["species"]:
            catalog.extend(export_species(base, sp, dst, project))
        df = pd.DataFrame(
            catalog,
            columns=[
                "species",
                "stage",
                "split",
                "n_in_scope",
                "n_train",
                "n_eval",
                "n_loci",
                "n_configurations",
            ],
        )
        write(df, dst / "index.tsv")
        (dst / "SOURCE.txt").write_text(
            (
                "sphinx: checked against CV, R34 rank and R35 receipts"
                if project
                else "portable: membership reconstructed from prediction IDs; no family data or numeric ranking scores"
            )
            + "\n"
            + (str(base) if project else "r35_results.tar.gz")
            + "\n"
        )
        rows = [(str(p.relative_to(dst)), sha(p)) for p in sorted(dst.rglob("*")) if p.is_file()]
        write(pd.DataFrame(rows, columns=["path", "sha256"]), dst / "sha256.tsv")
        (dst / "COMPLETE").write_text(sha(dst / "sha256.tsv") + "\n")
        dst.rename(out)
    print("COMPLETE", out, "splits", len(df), "grid rows", df.n_configurations.sum())


def main():
    parser = argparse.ArgumentParser()
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--project", type=Path, help="Корень проекта на sphinx")
    source.add_argument("--extracted", type=Path, help="Распакованный r35_results.tar.gz")
    source.add_argument("--verify", action="store_true")
    parser.add_argument("--out", type=Path, default=HOME / "results")
    args = parser.parse_args()
    out = args.out.resolve()
    if args.verify:
        return verify(out)
    proj = args.project.resolve() if args.project else None
    base = proj / "reports/grid_complete_r35" if proj else args.extracted.resolve()
    require((base / "tasks.tsv").exists(), "Не найден tasks.tsv в " + str(base))
    out.parent.mkdir(parents=True, exist_ok=True)
    with (out.parent / ("." + out.name + ".lock")).open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        build(base, proj, out)


if __name__ == "__main__":
    main()
