#! ./.venv/bin/python

"""Plot Ellingham-style standard Gibbs energy lines from Shomate data.

Each line is the oxidation reaction (reduced -> oxidized) per mole of O2, so
the more negative a line is, the more stable the oxide.

Usage:
    ./PlotEllingham-Diagram.py                       # FeO <-> Fe
    ./PlotEllingham-Diagram.py FeO:Fe Fe2O3:FeO      # label pairs, oxide first
    ./PlotEllingham-Diagram.py --output ellingham.png
"""

import argparse

import matplotlib.pyplot as plt
import numpy as np

from EquationsOfState import (
    SpeciesData,
    calculate_redox_gibbs,
    load_species,
    shomate_enthalpy_entropy,
)


def temperature_limits(*species: SpeciesData) -> tuple[float, float]:
    """Return the temperature interval covered by every species' Shomate data."""
    lower = max(min(r["T_min"] for r in s["ranges"]) for s in species)
    upper = min(max(r["T_max"] for r in s["ranges"]) for s in species)
    return lower, upper


def oxidation_gibbs_per_o2(
    compound_a: SpeciesData,
    compound_b: SpeciesData,
    oxygen: SpeciesData,
    temperatures: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Return temperatures and oxidation dG (kJ per mol O2) where data exist."""
    kept_temperatures = []
    delta_g = []
    for temperature in temperatures:
        try:
            reaction, gibbs = calculate_redox_gibbs(
                compound_a, compound_b, oxygen, float(temperature)
            )
        except ValueError:
            continue  # outside the Shomate range of at least one species

        # calculate_redox_gibbs goes from compound_a to compound_b, so orient
        # every line as oxidation and normalise to one mole of O2.
        if "O2" in reaction.products:
            oxygen_moles = float(reaction.products["O2"])
            gibbs = -gibbs
        else:
            oxygen_moles = float(reaction.reactants["O2"])
        kept_temperatures.append(temperature)
        delta_g.append(gibbs / oxygen_moles)
    return np.array(kept_temperatures), np.array(delta_g)


def parse_pair(text: str) -> tuple[str, str]:
    first, separator, second = text.partition(":")
    if not separator or not first or not second:
        raise argparse.ArgumentTypeError(f"Expected LABEL:LABEL, got {text!r}")
    return first, second


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "pairs",
        nargs="*",
        type=parse_pair,
        default=[("FeO", "Fe")],
        help="LABEL:LABEL pairs of species from data/*.json (default: FeO:Fe)",
    )
    parser.add_argument("--phase", default="solid", help="phase of the condensed species")
    parser.add_argument("--t-min", type=float, help="lowest temperature in K")
    parser.add_argument("--t-max", type=float, help="highest temperature in K")
    parser.add_argument("--output", help="save the figure here instead of showing it")
    args = parser.parse_args()

    oxygen = load_species("O2", "gas")
    fig, ax = plt.subplots(figsize=(8, 6))

    for label_a, label_b in args.pairs:
        compound_a = load_species(label_a, args.phase)
        compound_b = load_species(label_b, args.phase)
        t_low, t_high = temperature_limits(compound_a, compound_b, oxygen)
        if args.t_min is not None:
            t_low = max(t_low, args.t_min)
        if args.t_max is not None:
            t_high = min(t_high, args.t_max)
        if t_low >= t_high:
            parser.error(f"No overlapping temperature range for {label_a}:{label_b}")

        temperatures, delta_g = oxidation_gibbs_per_o2(
            compound_a, compound_b, oxygen, np.linspace(t_low, t_high, 400)
        )
        # Orient from the more reduced to the more oxidized species.
        reduced, oxidized = label_a, label_b
        if "O2" in calculate_redox_gibbs(compound_a, compound_b, oxygen, t_low)[0].products:
            reduced, oxidized = label_b, label_a
        ax.plot(temperatures, delta_g, label=f"{reduced} + O$_2$ → {oxidized}")

    ax.set_xlabel("Temperature (K)")
    ax.set_ylabel("ΔG° (kJ per mol O$_2$)")
    ax.set_title("Ellingham diagram")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()

    if args.output:
        fig.savefig(args.output, dpi=200)
    else:
        plt.show()


if __name__ == "__main__":
    main()
