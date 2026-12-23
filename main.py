import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium")


@app.cell
def _():
    import argparse
    import os
    from datetime import timedelta
    from pathlib import Path

    import marimo as mo
    from graphql import OperationDefinitionNode, OperationType, parse

    from otodreas_gst_ki._logging import enable_logging
    from otodreas_gst_ki.gnomad.config import load_gnomad_config
    from otodreas_gst_ki.gnomad.fetch import DEFAULT_REQUEST_DELAY as delay

    return (
        OperationDefinitionNode,
        OperationType,
        Path,
        argparse,
        delay,
        enable_logging,
        load_gnomad_config,
        mo,
        os,
        parse,
        timedelta,
    )


@app.cell
def _(enable_logging, os):
    os.environ["OTODREAS_GST_KI_LOG_FILE"] = "logs/gst_ki.log"
    enable_logging(stream=True)


@app.cell
def _(load_gnomad_config):
    config = load_gnomad_config("config/fetch_gnomad.jsonc")
    return (config,)


@app.cell
def _(
    OperationDefinitionNode,
    OperationType,
    Path,
    config,
    delay,
    parse,
    timedelta,
):
    query_path = Path("src/otodreas_gst_ki/gnomad/gnomad_api/queries.graphql")
    query_document = parse(query_path.read_text())

    n_queries = sum(
        isinstance(d, OperationDefinitionNode) and d.operation == OperationType.QUERY
        for d in query_document.definitions
    )

    n_genes = len(config.genes)

    ESTIMATED_API_FETCH_TIME = timedelta(seconds=delay * n_queries * n_genes)
    return (ESTIMATED_API_FETCH_TIME,)


@app.cell
def _(ESTIMATED_API_FETCH_TIME, argparse, mo):
    parser = argparse.ArgumentParser(
        description=(
            "Run the thesis pipeline. By default it uses the gnomAD data "
            "committed to the repo. Slow steps are opt in."
        )
    )
    parser.add_argument(
        "--fetch",
        action="store_true",
        help=f"fetch fresh data from the gnomAD API (at least {ESTIMATED_API_FETCH_TIME})",
    )

    args = parser.parse_args(None if mo.app_meta().mode == "script" else [])
    return (args,)


@app.cell(hide_code=True)
def _(ESTIMATED_API_FETCH_TIME, mo):
    mo.md(rf"""
    # Pipeline runner for [master's thesis](https://github.com/otodreas/GST-KI), Oliver E. Todreas 2027

    This app runs the entire pipeline and generates figures used in the writeup. Slow steps are opt in, as seen below.

    To keep this marimo app running fast and to ensure reproducibility, I committed the raw data I used from gnomAD into the repo. If you'd like to fetch the raw data from the [gnomAD API](https://github.com/broadinstitute/gnomad-browser/tree/main/graphql-api), click the button below. This is how i obtained my data. While the method is the same as what I did, I cannot guarantee the gnomAD endpoint hosts the same data. Because the gnomAD API enforces rate limits, this operation will take at least {ESTIMATED_API_FETCH_TIME}.
    """)


@app.cell
def _(mo):
    run_fetch = mo.ui.run_button(label="Fetch data from gnomAD API then run pipeline")
    run_fetch
    return (run_fetch,)


@app.cell
def _(Path):
    from otodreas_gst_ki.gnomad.fetch import DATA_DIR_NAME as fetch_dir
    from otodreas_gst_ki.gnomad.fetch import fetch_genes

    data_dir = Path() / "data"
    fetch_path_cached = data_dir / fetch_dir / "latest"
    return data_dir, fetch_genes, fetch_path_cached


@app.cell
def _(args, config, data_dir, fetch_genes, fetch_path_cached, mo, run_fetch):
    source_path = fetch_path_cached
    if run_fetch.value or args.fetch:
        with mo.status.spinner(
            title="Fetching from gnomAD. Results below are from the previous run."
        ):
            source_path, _ = fetch_genes(config, output_dir=data_dir)
    source_path
    return (source_path,)


@app.cell
def _(data_dir, source_path):
    from otodreas_gst_ki.gnomad.extract import extract_gnomad_responses

    parquet_path, _ = extract_gnomad_responses(
        source_path,
        data_dir,
    )

    parquet_path
    return (parquet_path,)


@app.cell
def _(parquet_path):
    import polars as pl

    gene_data = pl.scan_parquet(parquet_path / "gene.parquet")
    snv_data = pl.scan_parquet(parquet_path / "snv.parquet")
    clinvar_data = pl.scan_parquet(parquet_path / "clinvar.parquet")
    sv_data = pl.scan_parquet(parquet_path / "sv.parquet")


if __name__ == "__main__":
    app.run()
