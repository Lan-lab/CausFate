"""Check the scaled-layer kernel against CellOracle's dense propagation."""
from pathlib import Path
from types import SimpleNamespace
import sys
import unittest

import numpy as np
import pandas as pd
from celloracle.trajectory.oracle_GRN import _do_simulation

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "inst" / "python"))
from causfate_grn import state_means


class ScaledKOTest(unittest.TestCase):
    def test_named_active_and_inactive_targets(self):
        genes = ["source", "middle", "sink", "isolated"]
        values = pd.DataFrame([[-1, 2, 0, -3], [2, -1, 3, 0], [0, 4, -2, 1]],
                              columns=genes, dtype=float)
        weights = pd.DataFrame(0.0, index=genes, columns=genes)
        weights.loc["source", "middle"] = .7
        weights.loc["middle", "sink"] = -.4
        weights.loc["middle", "source"] = .2
        for fitted in (weights, weights * 0):
            oracle = SimpleNamespace(coef_matrix_per_cluster={"state": fitted.iloc[::-1, ::-1]})
            for steps in range(1, 6):
                result = state_means(oracle, "state", genes, values, genes, steps)
                for j, target in enumerate(genes):
                    edit = values.copy()
                    edit[target] = 0.0
                    expected = _do_simulation(fitted, edit, values, steps)
                    np.testing.assert_allclose(result[:, j], expected.mean(axis=0), rtol=0, atol=1e-13)


if __name__ == "__main__":
    unittest.main()
