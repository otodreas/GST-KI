# scripts

Shell scripts used in development. These scripts are currently not intended to be used by reviewers.

## Goals

Ultimately, I aim to rely on shell scripts as little as possible. For instance, the [`refresh_gnomad_api_schema.sh`](refresh_gnomad_api_schema.sh) currently exists because it was the easy way to download the gnomAD schema. However, I'd prefer if this was a module call in Python.