"""Verify the published subset without installing scientific dependencies."""
import csv
import gzip
import hashlib
from pathlib import Path

root = Path(__file__).resolve().parent
def check(ok, path):
    if not ok:
        raise ValueError(str(path))

def verify():
    hashes = (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    for line in hashes:
        expected, name = line.split("  ", 1)
        check(hashlib.sha256((root / name).read_bytes()).hexdigest() == expected, name)
    with (root / "results/index.tsv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    check(len(rows) == 160 and sum(int(r["n_configurations"]) for r in rows) == 6441600, "index.tsv")
    for sp in ("beluga", "polar_bear"):
        for stage, folds in (("inner", 60), ("outer", 20), ("nested", 20)):
            table = root / "results" / sp / stage / "summary.tsv.gz"
            with gzip.open(table, "rt", encoding="utf-8") as f:
                records = list(csv.DictReader(f, delimiter="\t"))
            count = 382 if stage == "nested" else 40260
            check(len(records) == count and all(int(t["n_expected"]) == folds for t in records), table)
            check(sum(int(t["n_valid"]) == folds for t in records) == (380 if stage == "nested" else count), table)
    print("OK", len(hashes), "files, 160 splits, 6441600 evaluations")

if __name__ == "__main__":
    verify()
