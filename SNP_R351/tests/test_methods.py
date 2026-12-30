import sys, unittest
from types import SimpleNamespace
import numpy as np
import pandas as pd
from sklearn.metrics import f1_score
from src.config import HOME, RANKS, MODELS
from src.ranking import score_all, genotype_counts, ordered
from src.panels import select
from src.classifiers import predict
from src.metrics.classification import evaluate
from src.metrics.similarity import compare

sys.path.insert(0, str(HOME / "archive/snp_grid_r351"))
import pipeline as original
import ranking as old_rank
import pilot


class Parity(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(42)
        self.x = pd.DataFrame(
            rng.integers(0, 3, size=(36, 40), dtype=np.int8), columns=np.arange(100, 140)
        )
        self.y = pd.Series(np.repeat(["A", "B", "C"], [8, 10, 9]))
        self.x.iloc[27:30, :3] = -1
        self.x.iloc[-1, :] = -1
        self.train = self.x.iloc[:27]
        self.test = self.x.iloc[27:]

    def test_ranking(self):
        scores = score_all(self.train, self.y)
        lookup = old_rank.DistanceLookup(np.array([8, 10, 9]), 90, 0.5)
        reference = old_rank.score(
            genotype_counts(self.train, self.y), self.train.columns.to_numpy(), lookup
        )
        for k in RANKS:
            with self.subTest(method=k):
                np.testing.assert_allclose(
                    scores[k], reference[k], atol=1e-12, rtol=1e-12, equal_nan=True
                )
        for mode in ["none", "global05"]:
            q = ordered(scores, "max_delta_AF")
            out = select(self.train, q, mode, 12)
            ids = q.row_index.to_numpy()
            if mode == "global05":
                g = self.train[ids].to_numpy().T
                ids = ids[original.append_ld([], g, np.arange(len(g)), 12)]
            np.testing.assert_array_equal(out.row_index, ids[:12])

    def test_models(self):
        d = SimpleNamespace(
            names=np.unique(self.y),
            y=self.y.to_numpy(),
            train=np.arange(27),
            val=np.arange(27, 36),
            pilot=pilot,
        )
        for k in MODELS:
            with self.subTest(model=k):
                result = predict(k, self.train, self.y, self.test)
                ref = original.train(d, self.x.to_numpy().T, k, len(self.x.columns))
                np.testing.assert_array_equal(result, ref)
                self.assertEqual(result.iloc[-1], "UNASSIGNED")
        with self.assertRaises(ValueError):
            predict("knn", self.train, self.y, self.train)
        with self.assertRaises(ValueError):
            predict("knn", self.train, self.y, self.test.iloc[:, ::-1])

    def test_metrics(self):
        a = ["a", "a", "a", "b", "b"]
        b = ["a", "a", "b", "b", "UNASSIGNED"]
        m = evaluate(a, b)
        self.assertAlmostEqual(m["balanced_accuracy"], (2 / 3 + 1 / 2) / 2)
        self.assertAlmostEqual(m["macro_f1"], f1_score(a, b, labels=["a", "b"], average="macro"))
        self.assertEqual(m["n_unassigned"], 1)
        self.assertAlmostEqual(compare([1, 2, 3], [2, 1, 4])["jaccard"], 0.5)


if __name__ == "__main__":
    unittest.main()
