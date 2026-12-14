# Security Policy

## Supported Versions
| Version | Supported |
|---------|-----------|
| 1.2.x   | Yes       |
| < 1.2   | No        |

## Scope
Dravya is a pure computation library. No network, no file I/O, no unsafe code.
Deserialized inputs (`Material`, `TempDependentMaterial`, tensors) are plain data;
`TempDependentMaterial` is validated on deserialization so untrusted JSON cannot
construct a table that panics on lookup.

## Reporting
Report vulnerabilities privately via GitHub security advisories on
https://github.com/MacCracken/dravya rather than in public issues.
