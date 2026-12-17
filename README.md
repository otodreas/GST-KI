# GST-KI

Analytical code for KI GST project. Master's thesis, Lund University MSc in Bioinformatics, 45 hp (30 weeks 100% study pace).

The start date was Monday, 2026-10-19 and the expected completion date is Friday, 2027-05-14.

# Repo structure

This repo contains the Python library [`otodreas-gst-ki/`](src/otodreas_gst_ki/), [`data/`](data), and [`tests/`](tests). Notebooks in [`notebooks/`](notebooks/) run the main analysis using the functions surfaced in the library.

# Reproducibility

## Reproduce results

Currently, the only way to reproduce the results is to install the project and run the notebooks, which is outlined in the **Audit code** section below.

I will provide a Jupyter Notebook via Colab (not published yet). It will pip install this package and let you run my analyses quickly.

## Audit code

If you prefer to audit the code, work on this repo as a developer.

### Make scripts executable

Run the command below to make useful scripts executable.

```sh
chmod +x scripts/*.sh
```

### Install required software

The repo configures a Python-only uv project and uses ANNOVAR. Required software and download links are listed below:

Dependency and download link | Version
| - | -
[uv](https://docs.astral.sh/uv/getting-started/installation/) | 0.13.16 (8787597ab 2026-12-15 aarch64-apple-darwin)
[ANNOVAR](https://annovar.openbioinformatics.org/en/latest/user-guide/startup/) | Latest version as of 2026-12-16

> **Note:** the appropriate Python version will be installed by uv if it's not already present when you initialize the environment.

Since ANNOVAR cannot be redistributed, I cannot bundle ANNOVAR in this repo, meaning you must register and install your own copy at [this link](https://www.openbioinformatics.org/annovar/annovar_download_form.php). I provide a script that you can use to confirm that your ANNOVAR tarball (`annovar.latest.tar.gz`) matches the one I used.

```sh
scripts/check_annovar_tarball_hash.sh <PATH_TO_YOUR_TARBALL>
```

### Build the environment

1. Fork the repo on GitHub
2. Clone and enter the repo
```sh
# Using SSH
git clone git@github.com:<YOUR_GITHUB_USERNAME>/GST-KI.git
cd GST-KI
```
3. Assign the location of your ANNOVAR install to a variable--specifically, the `annovar/` folder.
```sh
export ANNOVAR="path/to/annovar"
```
4. Initialize the Python environment
```sh
uv sync --locked
```

### Logging

To append package logs to a file, set `OTODREAS_GST_KI_LOG_FILE` to a path relative to the repo root:

```sh
export OTODREAS_GST_KI_LOG_FILE="logs/gst_ki.log"
```

In a Jupyter notebook, enable a live log stream in a setup cell:

```py
from otodreas_gst_ki import enable_logging

enable_logging(stream=True)
```

Jupyter kernels may not inherit environment variables exported by the shell. Set `OTODREAS_GST_KI_LOG_FILE` in the kernel before calling `enable_logging`, or pass `log_file` directly. `enable_logging` checks the current environment each time it is called.

### Run notebooks

To edit and run Jupyter notebooks, either open them in your IDE or run

```sh
uv run jupyter lab
```

And open your notebook of choice in the Jupyter frontend.

### Run tests

If proposing changes, run the test suite:

```sh
uv run pytest
```

Add at least one test for every unit added.