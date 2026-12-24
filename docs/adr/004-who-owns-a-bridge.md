# 004 — The library that needs the other's types owns the bridge

## Status: Accepted

2026-12-23

## Context

A bridge turns what one library knows into what another needs: ushma's temperatures into dravya's stresses, impetus's impulse
into a pressure. Two libraries can meet in three places: in either one, or in plain numbers that neither has to know the other
for. Up to 2.0.1 dravya had all kinds without saying why: plain numbers in `bridge.cyr`, ushma's grids in a bundle of its own,
records for soorat in the core. Its siblings are in Cyrius now and have roadmaps that ask for more, sometimes each for the same
bridge from its own side.

Cyrius does resolve two libraries that name each other. But then each one that is built gets an older, tagged copy of itself
into `lib/`, beside its own `src/` ("duplicate fn, last definition wins"), and each release has to name a tag of the other that
names a tag of it. So of every pair at most one should name the other.

## Decision

- **Plain numbers first.** A bridge that needs no more than numbers is a function of numbers in dravya's core
  (`src/bridge.cyr`), and needs no other library. Its comment says what the other side's number means where that is easily
  mistaken: which mass, which radius, which reference state.
- **Otherwise the library that needs the other's types owns the bridge.** dravya reads ushma's grids and networks, so
  `src/thermal.cyr` is dravya's, a bundle of its own that a program takes only when it has ushma.
- **What others build on never names them back.** The order is hisab, ushma, dravya, and then khanij and soorat. A bridge from
  dravya's materials to khanij's rocks is khanij's, and one that draws dravya's fields is soorat's; the core gives both the
  numbers and the records for it.
- **sharira, bijli and impetus** share no type with dravya. Plain numbers do for them.

2.1.0 follows this: ten functions of plain numbers and one of dravya's own tables in the core, seven in the bundle for ushma,
and no new bundle or dependency.

## Consequences

- The core still needs the standard library only.
- The caller converts units and picks the right number. dravya cannot see that a density came in g/cm³ or that an impulse was
  taken for a force. The [guide](../guides/getting-started.md#beside-other-libraries) lists what to look out for.
- Both sides may still carry a formula for the same thing, and need not agree. dravya and sharira have the same one for bone's
  Young's modulus, but for its strength sharira puts the apparent density where dravya puts the ash density, 0.6 of it: 414
  against 130 MPa at 1800 kg/m³. dravya's comment names its source, and its result is held to the one error limit.
