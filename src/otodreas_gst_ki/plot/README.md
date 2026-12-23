# Plotting

This module contains the functions that generate figures.

## Structure (bottom to top)

| Function | Lives in | Job |
|---|---|---|
| `panel_*` | `figN.py` | Takes the required Polars data and an `Axes`, does the matplotlib work, returns the same `Axes`. |
| `make_figure` | `figN.py` | Takes the required Polars data, makes the subplots, runs the panel functions on the axes, saves the figure if given `out_dir`, returns a `Figure`. Runs in a notebook. |
| `save` | `figN.py` | Calls `make_figure` with `out_dir`, then closes the figure. |
| `save_all` | `save_all.py` (a separate file) | Runs every figure's `save`. This is what the command line runs. |

One `figN.py` per figure.

`fig1.py` provides panels for variant counts by gene, variant annotations by gene, exonic-variant MAF, variant-class breakdown, exonic and other consequence breakdowns, the missense/synonymous ratio, and ClinVar variants by gene. The ClinVar panel is displayed separately and is intentionally not called by Figure 1's `make_figure`.

Not yet: tables of the plotted numbers. When they are added, `save` writes them next to the PDF.

## Conventions

- **Panels have descriptive names, figures are numbered.** Name a panel after what it shows (`panel_value_by_group`), not its position (`panel_1a`), so it can be moved between figures without renaming. Full figures stay `fig1.py`, `fig2.py` and so on.
- **Panels return the `Axes` they were given.** They draw on it in place, so callers don't need the return value. Returning it lets a marimo cell display a panel when the call is the last line.
- **`make_figure` returns a `Figure`.** Never call `plt.show()` in library code. The caller decides whether to show or save.
- **`make_figure` saves only when `out_dir` is given**, and never closes the figure, so it can still be displayed.
- **`save` closes the figure** (`plt.close(fig)`). Figures made with `plt.subplots` stay registered in pyplot until closed.
- **Sorting before plotting is required.** Row order can change how a figure looks, and Polars operations such as `group_by` do not guarantee it. Each panel sorts its data before drawing, so it also holds when the panel is called on its own. Sort by every column the panel draws from, most important first. Use `pl.Enum` for a category order that is not alphabetical.
- **Type hints come from `matplotlib.figure.Figure` and `matplotlib.axes.Axes`.**

## Skeleton

```py
# fig1.py
from pathlib import Path

import matplotlib.pyplot as plt
import polars as pl
from matplotlib.axes import Axes
from matplotlib.figure import Figure


def panel_x_vs_y(df: pl.DataFrame, ax: Axes) -> Axes:
    ordered = df.sort("x", "y")
    ax.scatter(ordered["x"], ordered["y"])
    return ax


def panel_value_by_group(df: pl.DataFrame, ax: Axes) -> Axes:
    ordered = df.sort("group", "value")
    ax.bar(ordered["group"], ordered["value"])
    return ax


def make_figure(df: pl.DataFrame, out_dir: Path | None = None) -> Figure:
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(10, 4))
    panel_x_vs_y(df, ax_a)
    panel_value_by_group(df, ax_b)
    fig.tight_layout()
    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_dir / "fig1.pdf")
    return fig


def save(df: pl.DataFrame, out_dir: Path) -> None:
    plt.close(make_figure(df, out_dir))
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

If figures get slow to build, a Snakemake rule can call the same command, or run each `figN.save` as its own target.

## In notebooks

Do not set a backend (no `matplotlib.use()`) in library code. The notebook configures its own.

### marimo

marimo displays the last expression of a cell.

```py
# one panel
fig, ax = plt.subplots()
panel_value_by_group(df, ax)
```

```py
# whole figure
make_figure(df)
```

marimo allows a variable to be defined in only one cell. This does not affect the `fig` and `ax` inside the library functions, only names assigned in the notebook. If a second cell also assigns `fig, ax`, rename them or use `_fig, _ax`, which stay local to their cell.

### Jupyter

```py
# one panel
fig, ax = plt.subplots()
ax = panel_value_by_group(df, ax)
plt.show()  # optional, the figure displays at the end of the cell anyway
```

```py
# whole figure
fig = make_figure(df)
plt.show()  # optional
```

Assign the results. A bare `make_figure(df)` as the last line displays the figure twice (once as the returned value, once because it is still open in pyplot), and a bare `panel_value_by_group(df, ax)` prints the `Axes` repr above the plot. A trailing semicolon also works.

To also write the PDF from either notebook, pass a directory, as in `make_figure(df, Path("out"))`.

The imports for the snippets above are

```py
from pathlib import Path

import matplotlib.pyplot as plt
from otodreas_gst_ki.plot.fig1 import make_figure, panel_value_by_group
```

There is no need to close figures by hand in either notebook. Only `save` closes figures explicitly, because scripts have no such cleanup.

## Open items

Currently, there is no labelling of (A), (B), etc in the corners of figures. that will need to be implemented later, but is out of scope now

These files should also handle table creation

these files should be able to output numbers that end up in the figure. as the scientist writing the report, i should be able to say (there were x observations of y condition) based on a table whose underlying data is identical to that of the plot. it might make sense to compile a dataframe or dictionary that has one value per plot item. the drawback to that is that working with "regular" dataframes is pretty easy with matplotlib