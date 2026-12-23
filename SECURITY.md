# Security Policy

## Supported Versions
| Version | Supported |
|---------|-----------|
| 1.2.x (Rust) | Yes |
| < 1.2   | No        |

The Cyrius port is not released yet.

## Scope
dravya computes. It opens no file and no connection; with `-D DRAVYA_LOGGING` it reads one environment variable, `DRAVYA_LOG`.

- **Untrusted JSON**: `dravya_*_from_json` checks what it reads, and gives an error for anything else. Records that hold lists
  are validated as their constructors validate them.
- **Memory**: Cyrius does not check pointers. The caller must pass arrays as long as the count says and records that were
  initialized. Arithmetic works in fixed arrays on the stack and never writes past them.
- The fuzz harnesses, `tests/*.fcyr`, run with poisoned memory and checked bounds.

## Reporting
Report vulnerabilities privately via GitHub security advisories on
https://github.com/MacCracken/dravya rather than in public issues.
