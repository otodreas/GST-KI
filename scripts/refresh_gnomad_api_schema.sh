#!/usr/bin/env bash

'''
use the gql cli to download the gnomAD schema from the server
'''

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd -- "$script_dir/.." && pwd)"
schema_file="$repo_root/src/otodreas_gst_ki/gnomad/gnomad_api/schema.graphql"


cd "$repo_root"
uv run gql-cli "https://gnomad.broadinstitute.org/api" --print-schema > $schema_file