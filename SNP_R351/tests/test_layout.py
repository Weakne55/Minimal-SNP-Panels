"""Проверка формата входов на небольших искусственных данных."""

import json, tempfile, unittest
from pathlib import Path
import numpy as np
import pandas as pd
from src.config import RANKS
from src.splits.generate import grouped_splits
from src.splits.membership import load_membership
from src.export import sha, original_scores


class Layout(unittest.TestCase):
    def test_cv(self):
        with tempfile.TemporaryDirectory() as tmp:
            dst = Path(tmp)
            samples = pd.DataFrame(
                {
                    "sample_id": ["a" + str(i) for i in range(120)],
                    "population": ["A", "B", "C"] * 40,
                    "relatedness_group": ["p" + str(i // 3) for i in range(120)],
                }
            )
            cv = grouped_splits(samples)
            cv.to_csv(dst / "cv.tsv", sep="\t", index=False)
            paths = {}
            for name, v in cv.groupby("split"):
                test = v[~v.role.str.endswith("_train")]
                paths[name] = dst / (name + ".npz")
                names, truth = np.unique(test.population.to_numpy(str), return_inverse=True)
                np.savez(
                    paths[name], eval_ids=test.sample_id.to_numpy(str), classes=names, truth=truth
                )
            self.assertEqual(len(list(load_membership(paths, dst / "cv.tsv"))), 80)
            cv.loc[0, "role"] = "bad"
            cv.to_csv(dst / "cv.tsv", sep="\t", index=False)
            with self.assertRaises(ValueError):
                list(load_membership(paths, dst / "cv.tsv"))

    def test_source_rank(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "scores").mkdir()
            (d / "audit").mkdir()
            (d / "DONE").write_text("COMPLETE")
            raw = pd.DataFrame({r: np.arange(1000) for r in RANKS})
            z = {r + "__rows": np.arange(1010) for r in RANKS}
            z.update({r + "__scores": np.arange(1010, 0, -1) for r in RANKS})
            np.savez_compressed(d / "rankings.npz", **z)
            sig = dict(
                cv_sha256="test", species="toy", split="split", train_ids=["a"], eval_ids=["b"]
            )
            (d / "parameters.json").write_text(
                json.dumps(
                    {"signature": sig, "checksums": {"rankings.npz": sha(d / "rankings.npz")}}
                )
            )
            samples = pd.DataFrame({"sample_id": ["a", "b"], "role": ["outer_train", "outer_test"]})
            original_scores(d, d, raw, "test", "split", "toy", samples)
            self.assertEqual(len(pd.read_csv(d / "scores/split.tsv.gz", sep="\t")), 61 * 1010)
            raw.iloc[0, 0] = -1
            with self.assertRaises(ValueError):
                original_scores(d, d, raw, "test", "split", "toy", samples)
