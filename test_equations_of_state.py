import unittest
from fractions import Fraction

from EquationsOfState import (
    balance_redox_reaction,
    calculate_redox_gibbs,
    is_redox_pair,
    load_species,
    parse_formula,
)


class FormulaAndReactionTests(unittest.TestCase):
    def test_formula_parser_handles_groups_and_nist_whitespace(self):
        self.assertEqual(parse_formula("Fe 2 (SO 4) 3"), {"Fe": 2, "S": 3, "O": 12})

    def test_oxide_to_oxide_pair_balances_oxygen_transfer(self):
        self.assertTrue(is_redox_pair("Fe2O3", "FeO"))
        reaction = balance_redox_reaction("Fe2O3", "FeO")
        self.assertEqual(reaction.reactants, {"Fe2O3": Fraction(1)})
        self.assertEqual(
            reaction.products,
            {"FeO": Fraction(2), "O2": Fraction(1, 2)},
        )

    def test_pair_requires_matching_nonoxygen_composition_and_oxygen_difference(self):
        self.assertFalse(is_redox_pair("FeO", "Al2O3"))
        self.assertFalse(is_redox_pair("Fe2O2", "FeO"))
        self.assertFalse(is_redox_pair("O2", "O3"))

    def test_reduction_gibbs_is_calculated_for_oxide_to_metal(self):
        iron_oxide = load_species("FeO", "solid")
        iron = load_species("Fe", "solid")
        oxygen = load_species("O2", "gas")

        reaction, delta_g = calculate_redox_gibbs(iron_oxide, iron, oxygen, 1000)

        self.assertEqual(
            reaction.reactants,
            {"FeO": Fraction(1)},
        )
        self.assertEqual(
            reaction.products,
            {"Fe": Fraction(1), "O2": Fraction(1, 2)},
        )
        self.assertAlmostEqual(delta_g, 206.602, places=3)


if __name__ == "__main__":
    unittest.main()
