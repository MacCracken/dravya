# Architecture

A flat library. No source file includes another; `[lib] modules` in `cyrius.cyml` is the order.

```
xconst.cyr        pi, ln 2, the edge crack factor and the time of an impact, to more digits than are needed (generated)
xreal.cyr         the arithmetic under every result: exact integers, one rounding at the end
owned.cyr         buffers and text that belong to a record
error.cyr         error codes, and the record that says more
logging.cyr       warnings (with -D DRAVYA_LOGGING)
json.cyr          reading and writing records

elastic.cyr       Hooke's law, the moduli and their conversions
stress.cyr        the stress tensor: invariants, principal stresses, von Mises
strain.cyr        the strain tensor; engineering and true strain
yield.cyr         von Mises, Tresca, Drucker-Prager
beam.cyr          deflection, bending, shear, torsion, buckling, sections
material.cyr      13 materials, and tables over temperature
constitutive.cyr  stiffness, plasticity, Johnson-Cook, neo-Hookean, orthotropic solids
fatigue.cyr       Basquin, Miner, mean stress, Marin, Coffin-Manson, Neuber, rainflow
fracture.cyr      stress intensity, toughness, J, Paris
bridge.cyr        plain-number bridges: bone, contact and impact, heat, fields, mixtures of minerals
composite.cyr     laminas, laminate theory, failure criteria, progressive failure
soorat.cyr        fields for soorat to draw

thermal.cyr       the bridge to ushma's grids and networks: a bundle of its own
```

## How a result is made

1. A function takes binary64 numbers and opens a workspace, an array on its own frame.
2. It writes its formula with `_drx_*` operations. Sums and products are exact; quotients, roots to the fourth and whole
   powers to the 64th are exact where the result is a short number; everything else carries at least 330 bits.
3. `_drx_out` or `_drx_quot` rounds once. That is the only rounding.

So a formula must be written **whole**: a function that calls a public one and goes on computing with its result would round
twice. Shared parts are private functions that return a number of the workspace.

No allocation, no global state, no failure path: a full workspace gives NaN and never writes past its end. The fuzz harnesses
for numbers and for records count that this never happens.

## How it is proved

```
scripts/truth/   formulas and sources -> exact rationals and intervals -> rows of arguments and results
                 (Python, standard library, never calls dravya)
tests/*.tcyr     each row, to the bit, on x86_64, aarch64 and Windows
```

The rows are generated into `tests/golden/`, which is not committed; `scripts/truth/digests.txt`, which is, pins them.
`scripts/conflicts/` replays the same rows through the Rust crate, but for those of functions that it does not have, and writes
[conflicts.md](../development/conflicts.md).

## Consumers

- **impetus**: collision materials; the force, the pressure and the duration of an impact, and from which speed on it yields
- **soorat**: stress fields, deformed shapes and damage to draw
- **kiran/joshua**: destructible environments
- **ushma**: thermal expansion; its grids and networks give thermal stress
- **sharira**: bone and tendon
- **bijli**: strain and stress from fields
- **khanij**: stiffness and density of rock from its minerals

What each side does is in [ADR 004](../adr/004-who-owns-a-bridge.md); who uses dravya today, in
[state.md](../development/state.md#consumers).
