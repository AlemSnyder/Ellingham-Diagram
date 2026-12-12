#! ./.venv/bin/python

"""Calculate standard Gibbs-energy changes for oxygen-transfer reactions."""

import argparse
import json
import math
import re
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any

DATA_DIR = Path(__file__).resolve().parent / "data"
_FORMULA_TOKEN = re.compile(r"[A-Z][a-z]?|\(|\)|\d+")
SpeciesData = dict[str, Any]


@dataclass(frozen=True)
class BalancedReaction:
    reactants: dict[str, Fraction]
    products: dict[str, Fraction]


def parse_formula(formula: str) -> dict[str, int]:
    """Parse an elemental formula, including nested parenthesized groups."""
    compact = re.sub(r"\s+", "", formula)
    tokens = _FORMULA_TOKEN.findall(compact)
    if "".join(tokens) != compact:
        raise ValueError(f"Invalid chemical formula: {formula!r}")

    def parse_group(index: int, nested: bool = False) -> tuple[dict[str, int], int]:
        atoms: dict[str, int] = {}
        while index < len(tokens):
            token = tokens[index]
            if token == ")":
                if not nested:
                    raise ValueError(f"Unmatched ')' in formula: {formula!r}")
                return atoms, index + 1
            if token == "(":
                group, index = parse_group(index + 1, nested=True)
                multiplier = 1
                if index < len(tokens) and tokens[index].isdigit():
                    multiplier = int(tokens[index])
                    index += 1
                if multiplier < 1:
                    raise ValueError(f"Invalid subscript in formula: {formula!r}")
                for element, count in group.items():
                    atoms[element] = atoms.get(element, 0) + count * multiplier
                continue
            if token.isdigit():
                raise ValueError(f"Unexpected subscript in formula: {formula!r}")

            index += 1
            count = 1
            if index < len(tokens) and tokens[index].isdigit():
                count = int(tokens[index])
                index += 1
            if count < 1:
                raise ValueError(f"Invalid subscript in formula: {formula!r}")
            atoms[token] = atoms.get(token, 0) + count

        if nested:
            raise ValueError(f"Unmatched '(' in formula: {formula!r}")
        return atoms, index

    atoms, end = parse_group(0)
    if not atoms or end != len(tokens):
        raise ValueError(f"Invalid chemical formula: {formula!r}")
    return atoms


def _composition_per_nonoxygen_atom(
    formula: str,
) -> tuple[dict[str, int], Fraction]:
    atoms = parse_formula(formula)
    nonoxygen = {element: count for element, count in atoms.items() if element != "O"}
    if not nonoxygen:
        raise ValueError(f"{formula!r} has no non-oxygen elements")
    divisor = math.gcd(*nonoxygen.values())
    primitive_composition = {
        element: count // divisor for element, count in nonoxygen.items()
    }
    oxygen_per_unit = Fraction(atoms.get("O", 0), divisor)
    return primitive_composition, oxygen_per_unit


def is_redox_pair(formula_a: str, formula_b: str) -> bool:
    """Return whether two formulas differ only in their oxygen content."""
    atoms_a = parse_formula(formula_a)
    atoms_b = parse_formula(formula_b)
    if not any(element != "O" for element in atoms_a) or not any(
        element != "O" for element in atoms_b
    ):
        return False
    composition_a, oxygen_a = _composition_per_nonoxygen_atom(formula_a)
    composition_b, oxygen_b = _composition_per_nonoxygen_atom(formula_b)
    return composition_a == composition_b and oxygen_a != oxygen_b


def balance_redox_reaction(formula_a: str, formula_b: str) -> BalancedReaction:
    """Balance oxygen transfer from formula_a to formula_b using O2."""
    if not is_redox_pair(formula_a, formula_b):
        raise ValueError(
            f"{formula_a!r} and {formula_b!r} cannot be interconverted "
            "by oxygen transfer alone"
        )

    atoms_a = parse_formula(formula_a)
    atoms_b = parse_formula(formula_b)
    nonoxygen_a = {element: count for element, count in atoms_a.items() if element != "O"}
    nonoxygen_b = {element: count for element, count in atoms_b.items() if element != "O"}
    divisor_a = math.gcd(*nonoxygen_a.values())
    divisor_b = math.gcd(*nonoxygen_b.values())
    common_divisor = math.gcd(divisor_a, divisor_b)
    coefficient_a = Fraction(divisor_b, common_divisor)
    coefficient_b = Fraction(divisor_a, common_divisor)
    oxygen_delta = (
        coefficient_a * atoms_a.get("O", 0)
        - coefficient_b * atoms_b.get("O", 0)
    )
    oxygen_coefficient = abs(oxygen_delta) / 2

    if oxygen_delta > 0:
        return BalancedReaction(
            reactants={formula_a: coefficient_a},
            products={formula_b: coefficient_b, "O2": oxygen_coefficient},
        )
    return BalancedReaction(
        reactants={formula_a: coefficient_a, "O2": oxygen_coefficient},
        products={formula_b: coefficient_b},
    )


def shomate_enthalpy_entropy(species: SpeciesData, temperature: float) -> tuple[float, float]:
    """Return absolute H (kJ/mol) and S (J/mol/K) at temperature in kelvin."""
    if temperature <= 0:
        raise ValueError("Temperature must be greater than zero kelvin")

    ranges = [
        coefficients
        for coefficients in species.get("ranges", [])
        if coefficients["T_min"] <= temperature <= coefficients["T_max"]
    ]
    if ranges:
        coefficients = max(
            ranges,
            key=lambda item: (
                item["T_min"],
                -(item["T_max"] - item["T_min"]),
            ),
        )
        t = temperature / 1000
        enthalpy = (
            coefficients["A"] * t
            + coefficients["B"] * t**2 / 2
            + coefficients["C"] * t**3 / 3
            + coefficients["D"] * t**4 / 4
            - coefficients["E"] / t
            + coefficients["F"]
        )
        entropy = (
            coefficients["A"] * math.log(t)
            + coefficients["B"] * t
            + coefficients["C"] * t**2 / 2
            + coefficients["D"] * t**3 / 3
            - coefficients["E"] / (2 * t**2)
            + coefficients["G"]
        )
        return enthalpy, entropy

    label = species.get("label", species.get("formula", "species"))
    raise ValueError(f"No Shomate data for {label} at {temperature:g} K")


def calculate_redox_gibbs(
    compound_a: SpeciesData,
    compound_b: SpeciesData,
    oxygen: SpeciesData,
    temperature: float,
) -> tuple[BalancedReaction, float]:
    """Return the balanced reaction and its standard ΔG in kJ per reaction."""
    formula_a = compound_a["formula"]
    formula_b = compound_b["formula"]
    reaction = balance_redox_reaction(formula_a, formula_b)
    species_by_formula = {
        formula_a: compound_a,
        formula_b: compound_b,
        "O2": oxygen,
    }
    delta_h = 0.0
    delta_s = 0.0
    for side, sign in ((reaction.reactants, -1), (reaction.products, 1)):
        for formula, coefficient in side.items():
            enthalpy, entropy = shomate_enthalpy_entropy(
                species_by_formula[formula], temperature
            )
            delta_h += sign * float(coefficient) * enthalpy
            delta_s += sign * float(coefficient) * entropy
    return reaction, delta_h - temperature * delta_s / 1000


def load_species(label: str, phase: str) -> SpeciesData:
    """Load the unique local data record matching a species label and phase."""
    matches = []
    for path in DATA_DIR.glob("*.json"):
        record = json.loads(path.read_text(encoding="utf-8"))
        if record.get("label") == label and record.get("phase") == phase:
            matches.append(record)
    if len(matches) != 1:
        raise FileNotFoundError(
            f"Expected one data record for {label} ({phase}); found {len(matches)}"
        )
    return matches[0]


def _format_coefficient(coefficient: Fraction) -> str:
    return str(coefficient.numerator) if coefficient.denominator == 1 else str(coefficient)


def _format_side(side: dict[str, Fraction], labels: dict[str, str]) -> str:
    terms = []
    for formula, coefficient in side.items():
        term = labels.get(formula, formula)
        if coefficient != 1:
            term = f"{_format_coefficient(coefficient)} {term}"
        terms.append(term)
    return " + ".join(terms)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Calculate ΔG° for oxygen transfer between two compounds."
    )
    parser.add_argument("compound_a", help="First species label from data/*.json")
    parser.add_argument("compound_b", help="Second species label from data/*.json")
    parser.add_argument("temperature", type=float, help="Temperature in kelvin")
    parser.add_argument("--phase-a", default="solid")
    parser.add_argument("--phase-b", default="solid")
    args = parser.parse_args()

    compound_a = load_species(args.compound_a, args.phase_a)
    compound_b = load_species(args.compound_b, args.phase_b)
    oxygen = load_species("O2", "gas")
    reaction, delta_g = calculate_redox_gibbs(
        compound_a, compound_b, oxygen, args.temperature
    )
    labels = {
        compound_a["formula"]: compound_a["label"],
        compound_b["formula"]: compound_b["label"],
        "O2": oxygen["label"],
    }
    print(
        f"{_format_side(reaction.reactants, labels)} -> "
        f"{_format_side(reaction.products, labels)}"
    )
    print(f"ΔG° = {delta_g:.3f} kJ per balanced reaction at {args.temperature:g} K")


if __name__ == "__main__":
    main()
