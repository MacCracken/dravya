#!/bin/bash
# Sets the version: cyrius.cyml takes its own from VERSION. The bundles name it, so they are written again.
set -euo pipefail
cd "$(dirname "$0")/.."
echo "$1" > VERSION
cyrius distlib --all || cyrius distlib --all --check
