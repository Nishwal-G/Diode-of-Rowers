import unittest
from core.model import *
from optimisation.search import mutate, valid, chain
from experiments.signals import word, decide, information, single_step
from experiments.maps import controls
from tempfile import TemporaryDirectory


class Check(unittest.TestCase):
    def test_native_against_uploaded_engine(self):
        # Output of original PhysicsEngine::computeHydrodynamicTensor at a=1, eta=.006, h=6
        g = base.copy()
        g[:, :2] = [[0, 0], [11, 2], [23, -3], [36, 4], [49, -1], [60, 0]]
        for m, r in zip(models, np.loadtxt("tests/reference.txt").reshape(2, 12, 12)):
            M, _ = tensor(g, m, a=1, eta=0.006, h=6)
            np.testing.assert_allclose(M, r, atol=1e-12)
            np.testing.assert_allclose(M, M.T, atol=1e-14)
            np.linalg.cholesky(M)

    def test_drift(self):
        g = base.copy()
        g[:, 1] = [0, -2, 3, 0, 1, 0]
        for m in models:
            _, d = tensor(g, m)
            v = 0
            for i in range(12):
                x = np.zeros_like(g)
                x[i // 2, i % 2] = 1e-4
                v = v + (tensor(g + x, m)[0] - tensor(g - x, m)[0])[:, i] / 2e-4
            np.testing.assert_allclose(v, d, atol=1e-8)

    def test_limits(self):
        np.testing.assert_allclose(
            tensor(base, "oseen")[0], tensor(base, "blake", h=1e8)[0], atol=1e-6
        )
        with self.assertRaises(ValueError):
            tensor(base * 0, "oseen")

    def test_protocol(self):
        self.assertTrue((word(2).reshape(-1, 8).sum(axis=1) == 4).all())
        np.testing.assert_array_equal(
            decide(np.array([0, 0.1, -0.1, np.nan])), [0, 1, 0, -1]
        )
        self.assertAlmostEqual(information(word(1), word(1)), 1)
        self.assertEqual(len(slips([0, 6, 6.6, 13, 6, 0, -0.3])), 4)

    def test_constraints(self):
        for family in families:
            rng = np.random.default_rng(67)
            g = base.copy()
            for j in range(50):
                h, _ = mutate(g, family, rng)
                if valid(h):
                    g = h
            np.testing.assert_equal(g[[0, 5]], base[[0, 5]])
            if family == "spacing":
                np.testing.assert_equal(g[:, 1:], base[:, 1:])
            if family == "axes":
                np.testing.assert_equal(g[:, :2], base[:, :2])
            mirror = next(controls(g))[2]
            np.testing.assert_allclose(next(controls(mirror))[2], g, atol=1e-12)

    def test_seed_and_score(self):
        for m in models:
            args = (base, m, 0, 2, 5.4, 123, 0.01, np.zeros(5))
            np.testing.assert_array_equal(sim(*args), sim(*args))
            r = pair(base, m, 2, 5.4, 123, fast=True, duration=5, dt=0.00025)
            self.assertAlmostEqual((1 - r["f_R"]) ** 2 + r["r_R"] ** 2, r["loss"])

    def test_resume(self):
        old = C.copy()
        try:
            C.update(
                iterations=2,
                settle=12,
                observe=6,
                search_repeats=1,
                F=2,
                f=5,
                physics=C["physics"] | dict(dt=0.0005),
            )
            with TemporaryDirectory() as path:
                p = Path(path)
                first = chain(p, "oseen_axes", 0)
                file = p / "chain_00.jsonl"
                original = file.read_bytes()
                file.write_bytes(original[:-25])
                self.assertEqual(first, chain(p, "oseen_axes", 0))
                self.assertEqual(file.read_bytes(), original)
            self.assertAlmostEqual(
                single_step(base, "oseen", 0, 2, 0, 0, 14)["error"], 0
            )
        finally:
            C.clear()
            C.update(old)
