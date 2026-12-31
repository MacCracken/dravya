# For blows in a game: a faster impact of Hertz's, and what concrete and oak hold when they are pressed

**Status:** repaired in 2.2.1, 2026-12-31.
**Placement:** unpinned.
**Discovered:** 2026-12-30, by kiran, letting things break in a game (its phase 10.1).
**Severity:** Low. All numbers are right.
**Affects:** dravya 2.2.0.
**Needed by:** nobody in particular. kiran 2.0.0 lives with it (`UPSTREAM(L65)` in `src/wear.cyr`).

## Summary

1. **`dravya_hertz_impact_force` and `dravya_hertz_contact_radius` take 99 and 96 µs each** on a Ryzen 7 5800H, as they work with numbers of any length. A blow needs both for each of the two, and a heap of crates has a hundred blows in a frame of 16.7 ms. kiran works the same formulas out in three f64s with one fifth root, in 6 µs; its suite holds the result against dravya's.
2. **The presets have no compressive strength.** Concrete has 2.9 MPa for pulling, and oak 105 MPa for bending. A blow presses: C30/37 holds 30 MPa then (EN 1992-1-1). kiran takes these 30 MPa for concrete, and for oak the 51.3 MPa that its preset has as the yield strength.

## What would do

1. The radius of the disc in one step, r = (15 m v² R² / (16 E*))^(1/5), with the force 4 E* r³ / (3 R) from it, and a first try in double-double or triple-double that falls back to the long numbers when it can't tell how to round.
2. `compressive_strength` as one more field of a material, equal to the tensile one where nothing else is known.

## Repaired

1. **The roots.** `dravya_hertz_contact_radius` takes 3.1 µs and `dravya_hertz_impact_force` 4.2, where they took 93 and 95, and give the
   same bits. A cube root or a fifth root of a quotient of exact numbers needs no triple-double and no fallback: Newton's steps in
   binary64 find a number next to it, and x^k d against n, in whole numbers, says which one is nearest.
   `dravya_hertz_impact_radius(mass, velocity, radius, modulus)` is the disc's radius in one step, 3.0 µs. The force from it is
   4 E* a³ / (3 R), and the mean pressure 4 E* a / (3 π R).
2. **The strengths.** `dravya_material_compressive_strength(&material)` gives 30 MPa for the ready concrete, 51.3 MPa for oak and, by the same
   annex as its other numbers, 960 MPa for cast iron FG 300. Every other material gives its ultimate tensile strength.

   It is no field, as was proposed. `DravyaMaterial` is filled by hand and copied by its 72 bytes in other programs, and fresh structs
   are not zeroed in Cyrius, so a new field would hold garbage there without a word. Its JSON is serde_json's, with a fixed set of
   fields.
