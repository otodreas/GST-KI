# Instructions for coding agents

## Style

- Prefer polars to pandas
- Prefer Pydantic BaseModel if using Pydantic
- Prefer use of `.json`, `.graphql`, etc. files in data, config, etc. type directories inside [otodreas_gst_ki](src/otodreas_gst_ki/) instead of dumping that type if information in dictionaries or text strings in Python files. Import using `importlib`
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
- Use pathlib for filepaths instead of strings

## Tests

- One test file per file in [otodreas_gst_ki](src/otodreas_gst_ki/)
- If tests are failing at the start of an agent session, don't attempt to fix them unless explicitly instructed. Failing tests can be left intentionally by me to remind me to return to a problem later. Only focus on tests relevant to the task or tests you've written in conjunction with the task