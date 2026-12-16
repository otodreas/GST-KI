#!/usr/bin/env bash

# Check whether an ANNOVAR tarball matches the expected SHA-256 hash.
# Pass your tarball as an argument

set -euo pipefail

expected_hash="d32e18747eb3eafdc4889397483fbd9d15ac8aeefda14ef17442ae54dd192f57"

if [[ $# -ne 1 ]]; then
    printf 'Usage: %s <tarball>\n' "${0##*/}" >&2
    exit 2
fi

annovar_tarball="$1"

if [[ ! -f "$annovar_tarball" ]]; then
    printf 'ANNOVAR tarball not found: %s\n' "$annovar_tarball" >&2
    exit 1
fi

actual_hash="$(shasum -a 256 "$annovar_tarball" | awk '{print $1}')"

if [[ "$actual_hash" == "$expected_hash" ]]; then
    printf 'ANNOVAR tarball hash matches: %s\n' "$actual_hash"
else
    printf 'ANNOVAR tarball hash mismatch for %s\nExpected: %s\nActual:   %s\n' \
        "$annovar_tarball" "$expected_hash" "$actual_hash" >&2
    exit 1
fi