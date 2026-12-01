"""Regression tests for point-seed identities and cache/acceptance contracts."""
from copy import deepcopy
import unittest

from search_r12_lowedge import FRAME_BLOCK, SEED_SCHEME, crossing, point_seed, simulation_identity


class SeedIdentityTests(unittest.TestCase):
    def test_nearby_master_seeds_have_different_point_identifiers(self):
        first = point_seed(20260922, 7, "validate", 3.55, 1500000)
        second = point_seed(20260928, 7, "validate", 3.55, 1500000)
        self.assertNotEqual(first, second)

    def test_modes_stages_and_points_have_unique_seeds(self):
        seeds = []
        for mode in (7, 8):
            for stage in ("screen", "refine", "validate", "tail"):
                for snr in (2.65, 2.80, 2.95, 3.10, 3.25, 3.40, 3.55, 3.70, 3.85, 4.15):
                    seed = point_seed(20261001, mode, stage, snr, 1500000)
                    seeds.append(seed)
        self.assertEqual(len(seeds), len(set(seeds)))

    def test_uint64_boundary_and_invalid_inputs(self):
        seed = point_seed((1 << 25) - 1, 15, "tail", 5.11, FRAME_BLOCK - 1)
        self.assertLessEqual(seed + FRAME_BLOCK - 1, (1 << 64) - 1)
        for master, mode, snr, frames in ((1 << 25, 7, 3.55, 10), (1, 16, 3.55, 10),
                                           (1, 7, 3.555, 10), (1, 7, 3.55, FRAME_BLOCK)):
            with self.assertRaises(ValueError):
                point_seed(master, mode, "validate", snr, frames)


class ReuseAndCrossingTests(unittest.TestCase):
    def test_reuse_requires_matrix_seed_and_scheme_identity(self):
        request = dict(command=["sim.exe", "--matrix", "a.txt", "--seed", "123", "--out", "a.csv"],
                       executable_sha256="exe", matrix_sha256="matrix", seed_scheme=SEED_SCHEME)
        moved = deepcopy(request)
        moved["command"][2], moved["command"][6] = "b.txt", "b.csv"
        self.assertEqual(simulation_identity(request), simulation_identity(moved))
        for field in ("executable_sha256", "matrix_sha256", "seed_scheme"):
            changed = deepcopy(moved)
            changed[field] = "different"
            self.assertNotEqual(simulation_identity(request), simulation_identity(changed))
        moved["command"][4] = "124"
        self.assertNotEqual(simulation_identity(request), simulation_identity(moved))

    def test_crossing_does_not_extrapolate_or_accept_zero_error_points(self):
        below = [dict(ebn0_db=3.4, ber=5e-6), dict(ebn0_db=3.7, ber=1e-6)]
        self.assertIsNone(crossing(below))
        self.assertIsNone(crossing([dict(ebn0_db=3.4, ber=2e-5), dict(ebn0_db=3.7, ber=0)]))
        bracket = [dict(ebn0_db=3.4, ber=1e-4), dict(ebn0_db=3.8, ber=1e-6)]
        self.assertAlmostEqual(crossing(bracket), 3.6)


if __name__ == "__main__":
    unittest.main()
