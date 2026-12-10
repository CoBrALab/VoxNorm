#!/usr/bin/env bash
# smoke_test_bids_resolve.sh — unit tests for --bids mode's input rules
# (src/lib/nm_bids.py), against synthetic BIDS trees built in a
# temporary directory. Fully self-checking, runs in about a second, needs
# only python3 -- nothing to submit.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

python3 -I tests/test_bids_resolve.py
