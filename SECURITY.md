# Security Policy

## Supported Versions
| Version | Supported |
|---------|-----------|
| 2.2.x   | Yes       |
| 2.1.x   | Yes       |
| 2.0.x   | Yes       |
| 1.2.x (Rust) | Yes |
| < 1.2   | No        |

## Scope
dravya computes. It opens no file and no connection; with `-D DRAVYA_LOGGING` it reads one environment variable, `DRAVYA_LOG`.

- **Untrusted JSON**: `dravya_*_from_json` checks what it reads, and gives an error for anything else. A stress field, a
  deformed shape, a damage map and a table of materials are validated as their checking constructors validate them: a grid has
  all its values. What is a number or a flag of a record is taken as written, so check it before you rely on it, a material with
  `dravya_material_new` and a lamina with `dravya_lamina_validate`.
- **Memory**: Cyrius does not check pointers. The caller must pass arrays as long as the count says and records that were
  initialized. Arithmetic works in fixed arrays on the stack and never writes past them.
- The fuzz harnesses, `tests/*.fcyr`, run with poisoned memory and checked bounds.

## Reporting
Report vulnerabilities privately via GitHub security advisories on
https://github.com/MacCracken/dravya rather than in public issues.
