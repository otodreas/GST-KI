# Plotting

this module contains functions for plot generation.

the skeleton code below outlines how i think this should work

```py
# fig1.py
"""Figures for global gene variability. Plotting functions return a plot and a table of summary data for each panel to use in paper."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.axes import Axes
import polars as pl

# Pseudocode

def save_plots_and_tables(df: pl.DataFrame, out_dir: str | Path) -> None:
    """The full orchestrator thats only run in scripts, on command line, etc.
    Youre able to run the lower functions in notebooks

    there should be one top function like this that generates ALL plots, tables, and supplemental figures and tables. therefore, it will need to live in another file
    """
    
    out_dir = Path(out_dir)
    
    fig = generate_plot(df)
    fig.savefig(out_dir / ".pdf")
    plt.close(fig)

    tables = generate_summary_tables(df)
    [t[1].write_csv(out_dir / t[0]) for t in tables.items()]

def generate_summary_tables(df: pl.DataFrame) -> dict[str, pl.DataFrame]:
    """An orchestrator that generates summary tables
    """


    summary_tables = {}
    summary_tables.update({"name_1": generate_summary_table_1(df)})

    return summary_tables

def generate_plot(df: pl.DataFrame) -> Figure:
    """An orchestrator that combines panels
    """


    # Define the figure
    fig, ax = plt.subplots(1, 1)


    generate_panel(df, ax)


    fig.tight_layout()
    return fig

def generate_panel(df: pl.DataFrame, ax: Axes) -> None:
    """A function that makes a panel thats a part of a bigger plot
    """
    df.to_pandas()
    ax.bar(df["a"], df["b"])

def generate_summary_table_1(df: pl.DataFrame) -> pl.DataFrame:
    """Run some aggregation on the dataframe to make a nice summary view, and write it to csv
    """
    # do something to the df
    return df
```