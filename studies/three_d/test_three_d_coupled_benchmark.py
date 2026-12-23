"""Conservation and limiting-case checks for the coupled transport benchmark."""

import unittest

from three_d_coupled_benchmark import solve


class CoupledBenchmarkTests(unittest.TestCase):
    def test_reactants_are_consumed_and_fluxes_balance(self):
        result = solve(n=8, injection_flux=.1)
        self.assertTrue(result["all_converged"])
        self.assertGreater(result["hole_consumed_mol_s"], 0)
        self.assertLess(min(result["hf"]["bottom_face"]), 1000)
        self.assertLess(min(result["oxidant"]["bottom_face"]), 500)
        for name in ("holes", "hf", "oxidant"):
            self.assertLess(result[name]["relative_balance_error"], 1e-5)
        self.assertLess(result["stoichiometry_error"], 1e-5)
        self.assertLess(result["oxidant_stoichiometry_error"], 1e-5)

    def test_no_oxidant_or_no_catalyst_has_no_reaction(self):
        for kwargs in ({"oxidant_bulk": 0}, {"patch_fraction": 0}):
            with self.subTest(kwargs=kwargs):
                result = solve(n=8, **kwargs)
                self.assertTrue(result["all_converged"])
                self.assertEqual(result["injected_mol_s"], 0)
                self.assertEqual(result["hole_consumed_mol_s"], 0)
                self.assertEqual(result["hf_consumed_mol_s"], 0)
                self.assertEqual(result["si_equivalent_m3_s"], 0)


if __name__ == "__main__":
    unittest.main()
