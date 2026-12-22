# Plotting

This module contains the functions that generate figures.

## Structure (bottom to top)

| Function | Lives in | Job |
|---|---|---|
| `panel_*` | `figN.py` | Takes a dataframe and an `Axes`, does the matplotlib work, returns `None`. |
| `make_figure` | `figN.py` | Takes a dataframe, makes the subplots, runs the panel functions on the axes, returns a `Figure`. Runs in a notebook. |
| `save` | `figN.py` | Calls `make_figure`, then `fig.savefig(...)`, then closes the figure. |
| `save_all` | `save_all.py` (a separate file) | Runs every figure's `save`. This is what the command line runs. |

One `figN.py` per figure.

Not yet: tables of the plotted numbers. When they are added, `save` writes them
next to the PDF.

## Conventions

- **Panels return `None`.** They draw on the `Axes` they are given.
- **`make_figure` returns a `Figure`.** Never call `plt.show()` in library code.
  The caller decides whether to show or save.
- **`save` closes the figure** (`plt.close(fig)`). Figures made with `plt.subplots`
  stay registered in pyplot until closed.
- **Type hints come from `matplotlib.figure.Figure` and `matplotlib.axes.Axes`.**

## Skeleton

```py
# fig1.py
from pathlib import Path

import matplotlib.pyplot as plt
import polars as pl
from matplotlib.axes import Axes
from matplotlib.figure import Figure


def panel_a(df: pl.DataFrame, ax: Axes) -> None:
    ax.scatter(df["x"], df["y"])


def panel_b(df: pl.DataFrame, ax: Axes) -> None:
    ax.bar(df["group"], df["value"])


def make_figure(df: pl.DataFrame) -> Figure:
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(10, 4))
    panel_a(df, ax_a)
    panel_b(df, ax_b)
    fig.tight_layout()
    return fig


def save(df: pl.DataFrame, out_dir: Path) -> None:
    fig = make_figure(df)
    fig.savefig(out_dir / "fig1.pdf")
    plt.close(fig)
```

```py
# save_all.py
import sys
from pathlib import Path

import polars as pl

from plotting import fig1, fig2


def load_data(path: Path) -> pl.DataFrame:
    readers = {".csv": pl.read_csv, ".parquet": pl.read_parquet, ".xlsx": pl.read_excel}
    return readers[path.suffix](path)


def save_all(df: pl.DataFrame, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for module in (fig1, fig2):
        module.save(df, out_dir)


if __name__ == "__main__":
    data_path, out = sys.argv[1:3]
    save_all(load_data(Path(data_path)), Path(out))
```

## Running

```bash
uv run python -m plotting.save_all path/to/input out/
```

In a notebook, skip `save_all` and call `make_figure(df)` directly.

If figures get slow to build, a Snakemake rule can call the same command, or run
each `figN.save` as its own target.

## In notebooks

Do not set a backend (no `matplotlib.use()`). Jupyter configures its own inline
backend, and the figure is displayed at the end of the cell.

To show a subplot in a notebook cell, run

```py
import matplotlib.pyplot as plt
from otodreas_gst_ki.plot.fig1 import panel_b

fig, ax = plt.subplots(1, 1)
panel_b(df, ax)
plt.show()  # optional in Jupyter (the figure displays at the end of the cell anyway)
```

To show a collection of plots (the whole figure), run

```py
from otodreas_gst_ki.plot.fig1 import make_figure

fig = make_figure(df)
```

Assign the result. Do not leave `make_figure(df)` as the last line of the cell on
its own: `plt.subplots` keeps the figure open in pyplot, so Jupyter displays it
twice, once for the returned value and once for the open figure at the end of the
cell. A trailing semicolon (`make_figure(df);`) also works.

There is no need to close figures by hand in a notebook. The inline backend
closes them after each cell, so they do not pile up. Only `save` closes figures
explicitly, because scripts have no such cleanup.

## Open items

Currently, there is no labelling of (A), (B), etc in the corners of figures. that will need to be implemented later, but is out of scope now

These files should also handle table creation

these files should be able to output numbers that end up in the figure. as the scientist writing the report, i should be able to say (there were x observations of y condition) based on a table whose underlying data is identical to that of the plot. it might make sense to compile a dataframe or dictionary that has one value per plot item. the drawback to that is that working with "regular" dataframes is pretty easy with matplotlib