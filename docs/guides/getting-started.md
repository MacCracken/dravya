# Getting started

## Use dravya

In your `cyrius.cyml` (it needs Cyrius 6.7.24 or later; the tag is the release you want):

```toml
[build]
dce = true

[deps.dravya]
git = "https://github.com/MacCracken/dravya.git"
tag = "<release>"
modules = ["dist/dravya.cyr"]
```

`cyrius deps` brings the bundle and the standard library modules it needs. For ushma's grids and networks, take
`dist/dravya-thermal.cyr` too, after `dravya.cyr`, and name [ushma](https://github.com/MacCracken/ushma) in your manifest.

## Rules of the interface

- SI units everywhere: Pa, m, kg/m^3, K, J.
- A function with one number as its result returns it. One that fills a record or an array takes a pointer to it, last but
  for `err`.
- A function that can fail returns `DRAVYA_ERR_NONE` (0) or another `DRAVYA_ERR_*`. `err` may be 0; otherwise it says what
  was wrong, and `dravya_error_display` puts it in words.
- A record that owns memory, a material for its name or a list, has a `dravya_*_drop`.
- Write numbers as floats: `200000000000.0`. Cyrius has no `200e9`, and takes `200` for an integer.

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

A new function starts with its truth: see [CONTRIBUTING](../../CONTRIBUTING.md).
