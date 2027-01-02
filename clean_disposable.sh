#!/usr/bin/env bash
# Read-only inventory. No job-state authority is configured for deletion yet.
set -eu
unset CDPATH
cd -P -- "$(dirname -- "$0")"
exec python3 -B -E -S -m python.e72.storage.disposable "$@"
