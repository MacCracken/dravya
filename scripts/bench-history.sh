#!/bin/bash
# Appends one run of the benches to bench-history.txt, with the date and the load. Read it only for a quiet host.
set -euo pipefail
cd "$(dirname "$0")/.."
{ echo "== $(date -u +%Y-%m-%dT%H:%M:%SZ) $(cat VERSION) $(uptime | sed 's/.*load/load/')"
  cyrius bench tests/dravya.bcyr 2>/dev/null | grep -E '^  [a-z]+/'; } | tee -a bench-history.txt
