#!/bin/bash
# Sets the version, X.Y.Z: cyrius.cyml takes its own from VERSION, and the guide names the tag. The bundles name it too, so
# they are written again.
set -euo pipefail
cd "$(dirname "$0")/.."
[[ ${1-} =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]] || { echo "usage: $0 X.Y.Z" >&2; exit 2; }
echo "$1" > VERSION
sed -i "s/^tag = \".*\"$/tag = \"$1\"/" docs/guides/getting-started.md
cyrius distlib --all || cyrius distlib --all --check
