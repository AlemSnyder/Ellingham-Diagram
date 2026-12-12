# Ellingham-Diagram
Use NIST data to create an Ellingham Diagram

`EquationsOfState.py` calculates the standard Gibbs-energy change for an
oxygen-transfer reaction using the Shomate coefficients saved in `data/`.
Both input species must be present in that directory, and oxygen exchange is
the only allowed reaction: the two formulas must have the same non-oxygen
element ratios. This supports reductions that stop at another oxide as well
as reductions to a metal.

For example, calculate the reduction of solid FeO to solid Fe at 1000 K with:

```sh
./.venv/bin/python EquationsOfState.py FeO Fe 1000
```

Species default to the solid phase. Use `--phase-a` and `--phase-b` to select
other available phases. The program prints a balanced reaction and ΔG° in
kJ per balanced reaction. Temperatures outside the selected species' Shomate
data ranges are rejected.
