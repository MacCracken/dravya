# Architecture Decision Records

Decisions about dravya — what we chose, the context, and the consequences we accept. Use these when a future reader would reasonably ask *"why did we do it this way?"*

## Conventions

- **Filename**: `NNN-kebab-case-title.md`, zero-padded to three digits (CLAUDE.md). Never renumber.
- **One decision per ADR.** If a decision supersedes a prior one, add a new ADR and set the old one's status to `Superseded by NNN`.
- **Status lifecycle**: `Proposed` → `Accepted` → (optionally) `Superseded` or `Deprecated`.
- Use [`template.md`](template.md) as the starting point.

## ADR vs. architecture note vs. guide

| Kind | Lives in | Answers |
|---|---|---|
| ADR | `docs/adr/` | *Why did we choose X over Y?* |
| Architecture note | `docs/architecture/` | *What non-obvious constraint is true about the code?* |
| Guide | `docs/guides/` | *How do I do X?* |

## Index

- [001 — Port to Cyrius: 1.2.1 says what, not how much](001-cyrius-port.md)
- [002 — One error limit for every function](002-one-error-limit.md)
- [003 — Conflicts with 1.2.1 are listed with both values](003-conflicts-with-1.2.1.md)
- [004 — The library that needs the other's types owns the bridge](004-who-owns-a-bridge.md)
