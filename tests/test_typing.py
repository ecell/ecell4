"""Check the shipped type information against the installed native extension."""

import ast
from importlib.resources import files

import ecell4_base


def test_native_stub_names_exist_at_runtime() -> None:
    package = files("ecell4")
    assert package.joinpath("py.typed").is_file()
    stubs = package.joinpath("_stubs", "ecell4_base")
    assert stubs.joinpath("core.pyi").is_file()
    for stub in stubs.iterdir():
        if not stub.name.endswith(".pyi") or stub.name == "__init__.pyi":
            continue
        module = getattr(ecell4_base, stub.name.removesuffix(".pyi"))
        tree = ast.parse(stub.read_text(encoding="utf-8"), filename=stub.name)
        for declaration in tree.body:
            if isinstance(declaration, (ast.ClassDef, ast.FunctionDef)):
                if declaration.name.startswith("_"):
                    continue  # Private base classes share signatures between bindings.
                binding = getattr(module, declaration.name)
                if isinstance(declaration, ast.ClassDef):
                    for member in declaration.body:
                        if isinstance(member, (ast.FunctionDef, ast.ClassDef)):
                            assert hasattr(binding, member.name), (binding, member.name)
            elif isinstance(declaration, ast.Assign):
                for target in declaration.targets:
                    if isinstance(target, ast.Name) and not target.id.startswith("_"):
                        assert hasattr(module, target.id), (module, target.id)
