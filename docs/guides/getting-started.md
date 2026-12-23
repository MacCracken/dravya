# Getting started

## Use dravya

In your `cyrius.cyml` (it needs Cyrius 6.7.24 or later):

```toml
[build]
dce = true

[deps.dravya]
git = "https://github.com/MacCracken/dravya.git"
tag = "2.0.1"
modules = ["dist/dravya.cyr"]
```

`cyrius deps` brings the bundle and the standard library modules it needs. For ushma's grids and networks, take
`dist/dravya-thermal.cyr` too, after `dravya.cyr`, and name [ushma](https://github.com/MacCracken/ushma) in your manifest.

## Rules of the interface

- SI units: Pa, m, kg/m^3, K, J. There are three exceptions. `dravya_grain_size_to_toughness_scale` takes mm. Paris' law
  takes whatever its C and m are for: with a handbook's, stresses in MPa, lengths in m and factors in MPa sqrt(m). And
  `dravya_marin_surface_factor` takes the strength in Pa, but Shigley's `a` for MPa.
- Tension is positive.
- A function with one number as its result returns it. What a constructor, a preset or a JSON reader makes is its **first**
  argument. What a calculation, a clone, a conversion or a `_to_json` fills is the **last**, but for `err`.
- A function that can fail returns `DRAVYA_ERR_NONE` (0) or another `DRAVYA_ERR_*`. `err` may be 0; otherwise it says what
  was wrong, and `dravya_error_display` puts it in words. It is written only on a failure, so give a new one to
  `dravya_error_init` first if you may look at it after a success.
- Five functions may have no answer: `dravya_abd_inverse`, `dravya_laminate_ply_stresses`, `dravya_sn_interpolate`,
  `dravya_deformation_deformed_position` and `dravya_time_to_yield`. They return 1 and put it at `out`, or 0 and leave `out`
  as it was. `dravya_find_thermal_yield_1d` returns a node, or -1.
- Input that makes no sense, such as a beam without a section, gives a fallback that the function's comment names: usually
  0.0, zeros in a matrix, or infinity. A 0.0 can be a true result as well, so check the divisor yourself, or call the
  `dravya_try_*` form where there is one. Most functions also log a warning then, if the program is built with `-D
  DRAVYA_LOGGING`, has the library `sakshi` and has called `dravya_log_init`. Some do not, such as `dravya_neuber_product` and
  `dravya_critical_crack_length`; 1.2.1's did not either.
- A NaN gives a NaN, unless the function's comment says otherwise: a table of materials takes its hottest point, Paris' life
  is 0 for a crack length that is not a number, and a ply without a strength has failed whatever its stress is. A function
  that answers yes or no says "no" to a NaN: `dravya_von_mises_check` is 0 for a stress that is not a number, and
  `dravya_safety_factor` shows it.
- A record that owns memory, a material for its name or a list, has a `dravya_*_drop`.
- Write numbers as floats: `200000000000.0`. Cyrius has no `200e9`, and takes `200` for an integer.

Lists and texts go to a `DravyaBuf`, which has to be initialized first. A function adds to what it holds:

```cyrius
var err: DravyaError;
var m: DravyaMaterial;
dravya_error_init(&err);
if (dravya_material_new(&m, "Mine", 200000000000.0, 0.7, 250000000.0, 400000000.0, 7850.0, 0.000012, &err)
  != DRAVYA_ERR_NONE) {
    var text: DravyaBuf;
    dravya_buf_init(&text, 0);                     # 0: the standard allocator
    if (dravya_error_display(&err, &text) == DRAVYA_ERR_NONE) { print(text.ptr, text.len); }
    dravya_buf_drop(&text);
}
```

```cyrius
fn main() {
    alloc_init();
    var steel: DravyaMaterial;
    if (dravya_material_steel(&steel) != DRAVYA_ERR_NONE) { return 1; }
    var s: DravyaStress;
    dravya_stress_uniaxial(&s, 200000000.0);
    fmt_float(dravya_safety_factor(&s, steel.yield_strength), 2);        # 1.25
    println("");
    dravya_material_drop(&steel);
    return 0;
}
```

[`docs/examples/basic.cyr`](../examples/basic.cyr) is a longer one.

## Work on dravya

```bash
bash scripts/gates.sh
```

runs everything that must hold. It needs Python 3 and, for the other two targets, `qemu-aarch64` and `wine`; without one it says
that it skips that target. One suite by itself needs the rows once:

```bash
python3 -I -B scripts/truth/gen.py --write
```

```bash
cyrius test --features thermal tests/solids.tcyr
```

After a change in `scripts/truth/`, `gen.py --pin` writes the rows and their digests. `--write` never changes a digest, and
fails if the rows are not the pinned ones.

A new function starts with its truth: see [CONTRIBUTING](../../CONTRIBUTING.md).
