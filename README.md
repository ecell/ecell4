# ecell4

This provides pure Python libraries (Miscellaneous utility functions) for [E-Cell System version 4](https://github.com/ecell/ecell4-base).

See https://ecell4.e-cell.org/

## Development

Use Python 3.11 or newer. From the repository root, create a virtual environment
and install the optional dependencies and development tools used in CI.

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e '.[all]' --group dev
ty check
python -m pytest tests
```

For type checking alone, run `python -m pip install --group dev matplotlib`
in the virtual environment and run `ty check`. This works without compiling
`ecell4-base`. Running the tests requires the native extension.

Run `ty check --watch` for continuous feedback, or use the
[ty language server](https://docs.astral.sh/ty/editors/) in your editor.
The [configuration in pyproject.toml](pyproject.toml) applies to the package,
tests and samples. By default ty targets the minimum supported Python version.
CI also checks each supported interpreter with `ty check --python-version`.

## Type information

The package ships a `py.typed` marker. Application code can import typed
native classes such as `Species` and `Real3` from `ecell4.prelude`. The ty
checker is a development dependency.

The files in
[`ecell4/_stubs/ecell4_base`](ecell4/_stubs/ecell4_base) describe the subset of
the compiled `ecell4-base` API used here. Update them alongside changes to those
bindings and check the signatures against the installed extension. Optional
integrations are checked when installed. Keep the list of optional imports in
`pyproject.toml` limited to dependencies that can be absent.

Model declarations can introduce names dynamically. Declare those names inside
an `if TYPE_CHECKING:` block at module scope so ty can check their use without
creating runtime variables. See [the sample](samples/meta-sample.py) for an example.
