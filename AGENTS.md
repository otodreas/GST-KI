# Instructions for coding agents

## General instructions

### Prose
- Limit use of em-dashes in favor of tighter sentences
- Avoid embellishing sentences with negative comparisons (eg. "it's not X, it's Y")
- Prefer active voice over passive voice

### Code execution

- Always execute in the terminal with `uv run ...` when applicable. Examples include
  - `uv run main.py`
  - `uv run pytest`
  - `uv run pre-commit install`

### File modification
- **Always** ask before modifying, overwriting or deleting an existing file that git doesn't track, unless you created it during this task. To check, run `git ls-files --error-unmatch -- <path>`. A non-zero exit means git isn't tracking it (this includes ignored files).
  - Exception: the log file at the path in `$OTODREAS_GST_KI_LOG_FILE`. You may read it, and you may run code in development environments that appends to it. Don't edit, truncate or delete it, and don't set or change `OTODREAS_GST_KI_LOG_FILE`, without asking.

### Logging
Python logging is configured in [`__init__.py`](src/otodreas_gst_ki/__init__.py) and [`_logging.py`](src/otodreas_gst_ki/_logging.py) such that logs write to the filename set by an env variable. Ensure that you log useful information when writing Python code in the library.

### Type checking, linting, and formatting
- Use `uvx ty check` to execute type checking on Python code. There is currently no pre-commit hook configured with ty, so please run this manually when you change Python code. If I'm currently working on something manually, it might fail, which is fine, but code you write and commit should pass.
  - Since notebooks are ignored for this project according to [`pyproject.toml`](pyproject.toml), I typically only check notebooks when I'm shipping them as deliverables to outsiders. For instance, `uvx ty check notebooks/global_gst_variability.ipynb` passes since that notebook was delivered to my supervisors. Apply the same philosophy when working with notebooks: only check those that are otherwise finished and ready to present to someone other than me.
- Use `uv run ruff check --fix` for linting and `uv run ruff format` for formatting. Use those two commands and let them lint and format your work, rather than doing them as dry runs and then adjusting code yourself.
- Prefer marimo-specific functions like `uv run marimo check` for marimo notebooks before standard linting and formatting.

### Style

- When writing markdown, keep paragraphs to one line, since my editor wraps markdown text.
- Don't reassign a variable to a transformed version of itself. Give each meaningful stage its own name, or chain steps whose intermediates you won't inspect. Loop counters and accumulators are fine. Appropriate variable naming might look like the example below. When memory is a concern, use lazy frames or function scope instead of reassigning names.
```py
# 
raw_df = read_data(path_to_data)
filtered_df = filter_data(raw_df)
qc_df = qc_data(filtered_df)


```
- Always include a one-line summary string (`"""lorem ipsum"""`) at the top of a python file in the source code or tests.
- Write public functions at the top of Python files, and helpers below, and helpers to those helpers below. Files should follow the "stepdown rule".
  - As this codebase started without that rule in place, you might encounter code that reads bottom-up. Do not switch the order around unless specifically asked to.
- Prefer polars to pandas
- Typecast function arguments and returns
- Prefer Pydantic BaseModel if using Pydantic
- Prefer use of `.json`, `.graphql`, etc. files in data, config, etc. type directories inside [`otodreas_gst_ki/`](src/otodreas_gst_ki/) instead of dumping that type if information in dictionaries or text strings in Python files. Import using `importlib`
- Use modern gql syntax for variable assignment in queries
```py
# from https://gql.readthedocs.io/en/stable/usage/variables.html
query = gql(
    """
    query getContinentName ($code: ID!) {
      continent (code: $code) {
        name
      }
    }
"""
)
query.variable_values = {"code": "EU"}

# Get name of continent with code "EU"
result = client.execute(query)
print(result)

query.variable_values = {"code": "AF"}

# Get name of continent with code "AF"
result = client.execute(query)
print(result)
```
- When mentioning files in markdown, the display text should be wrapped in backticks and only reference the name of the file, not the parents. For instance, [`__init__.py`](src/otodreas_gst_ki/__init__.py). Directories should show a trailing slash [`otodreas_gst_ki/`](src/otodreas_gst_ki/). Check that the paths resolve so that the links are clickable.
- Use pathlib for filepaths instead of strings, and prefer pathlib over os where their functionality overlaps. Compatibility with Windows is important.

### Tests

- One test file per file in [`otodreas_gst_ki/`](src/otodreas_gst_ki/)
- If tests are failing at the start of an agent session, don't attempt to fix them unless explicitly instructed. Failing tests can be left intentionally by me to remind me to return to a problem later. Only focus on tests relevant to the task or tests you've written in conjunction with the task

### Backwards compatibility

- When implementing new features, do not assume that you need to keep supporting old workflows. If you find yourself making changes and also building to keep old features live, ask if you can drop support. I often use agents to test out new ideas and am not concerned with breaking support.

### Documentation

- Only write docstrings if explicitly asked to write them for a given function. Otherwise, avoid writing docstrings.
- I may ask you to produce a multi-line docstring for an outward-facing function. If I do, the focus is to write a clear description of a function in the NumPy style:
```py
def load_gnomad_config(fp: Path | str) -> GnomadConfig:
    """
    Load a JSON or JSONC file, validate it against the gnomAD config models,
    and return a GnomadConfig object.

    Parameters
    ----------
    fp : Path, str
        Path to the config file. Relative paths are resolved from the current
        working directory.

    Returns
    -------
    GnomadConfig
        The validated configuration, including the resolved source path.

    Raises
    ------
    FileNotFoundError
        If the config file does not exist.
    ValueError
        If the file extension is not JSON or JSONC.
    ConfigError
        If the file contains invalid JSON5 or fails model validation.
    """
```
- Don't write docstrings by default. When you do write them, use NumPy style. You can check your work with the command below, since bad docstrings get caught by the numpydoc pre-commit hook:

```sh
uv run numpydoc lint <file>
```

## Codebase specific instructions

### Working with gnomAD data

When working with data fetched from the gnomAD API, there will often be a timestamped folder in the repo containing a `jsonl` file with one line per api request. You should treat the most recent API pull as your source of truth when writing downstream code since I periodically rerun fetch.

### Testing

- Do not write tests for plotting functions