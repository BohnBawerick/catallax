"""Every Python tool finds what it takes from the others.

Read from the source, not by importing: an import inside a function only fails
when that function runs, often in a job that needs OpenCASCADE and a kernel
build, and this needs neither.
"""
import ast
import functools
from pathlib import Path
import re
import subprocess
import sys
import textwrap
import unittest

ROOT = Path(__file__).resolve().parents[2]
parse = functools.lru_cache(maxsize=None)(ast.parse)
# Packages that a job installs. A module that is neither here, in the standard
# library nor in this repository is one that was removed or misspelt.
INSTALLED = {'OCP', 'cadquery', 'igl', 'mpmath', 'numpy', 'pxr', 'scipy', 'smlibpy', 'yaml'}


def tracked(*patterns):
    listed = subprocess.check_output(['git', '-C', str(ROOT), 'ls-files', '-z', *patterns], text=True)
    return [ROOT / name for name in listed.split('\0') if name and (ROOT / name).exists()]


def bound(tree):
    """The names a module defines, wherever outside a function or class it does."""
    names, pending = set(), list(tree.body)
    while pending:
        node = pending.pop()
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            names.add(node.name)
            continue
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            names |= {(alias.asname or alias.name).split('.')[0] for alias in node.names}
        elif isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store):
            names.add(node.id)
        pending += ast.iter_child_nodes(node)
    return names | {name for node in ast.walk(tree) if isinstance(node, ast.Global) for name in node.names}


def scripts():
    """(place, source) of each Python file and each script inside a workflow."""
    for path in tracked('*.py'):
        yield path.relative_to(ROOT).as_posix(), path.read_text()
    for path in tracked('.github/workflows/*.yml'):
        for found in re.finditer(r"<<'PY'[^\n]*\n(.*?)\n *PY\n", path.read_text(), re.S):
            yield path.relative_to(ROOT).as_posix(), textwrap.dedent(found[1])


def problems(sources, modules):
    """What each source takes that nothing in `modules` (stem: [names]) gives."""
    found = []
    for place, source in sources:
        try:
            tree = parse(source)
        except SyntaxError as error:
            found.append(f'{place}: {error}')
            continue
        aliases, stored = {}, {node.id for node in ast.walk(tree)
                               if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store)}
        stored |= {node.arg for node in ast.walk(tree) if isinstance(node, ast.arg)}

        def known(module, line):
            """The repository modules of that name, if it is one of them."""
            stem = module.split('.')[-1]
            if module.split('.')[0] in sys.stdlib_module_names | INSTALLED:
                return None
            if stem not in modules:
                found.append(f'{place}:{line}: no module {module}')
            return modules.get(stem)

        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and node.module:
                given = known(node.module, node.lineno)
                wanted = {alias.name for alias in node.names} - {'*'}
                if given and not any(wanted <= names for names in given):
                    missing = sorted(wanted - set().union(*given)) or sorted(wanted)
                    found.append(f'{place}:{node.lineno}: {node.module} has no {", ".join(missing)}')
            elif isinstance(node, ast.Import):
                for alias in node.names:
                    given = known(alias.name, node.lineno)
                    if given:
                        aliases[alias.asname or alias.name] = given
        for node in ast.walk(tree):
            if (isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name)
                    and node.value.id in aliases and node.value.id not in stored
                    and not node.attr.startswith('__')
                    and not any(node.attr in names for names in aliases[node.value.id])):
                found.append(f'{place}:{node.lineno}: {node.value.id} has no {node.attr}')
    return found


def repository_modules():
    modules, folders = {}, {}
    for path in tracked('*.py'):
        names = bound(parse(path.read_text()))
        folder = folders.setdefault(path.parent, set())
        if path.name == '__init__.py':
            folder |= names
        else:
            folder.add(path.stem)
            modules.setdefault(path.stem, []).append(names)
    for folder, names in folders.items():
        modules.setdefault(folder.name, []).append(names)
    return modules


class ImportTests(unittest.TestCase):
    def test_every_tool_finds_what_it_imports(self):
        found = problems(scripts(), repository_modules())
        self.assertEqual(found, [], '\n' + '\n'.join(found))

    def test_every_script_a_workflow_names_exists(self):
        missing = [f'{path.relative_to(ROOT)}: {name}'
                   for path in tracked('.github/*.yml', '.github/**/*.yml', 'ci/run', '.no-mistakes.yaml')
                   for name in re.findall(r'(?<![\w/.-])(?:tools|ci|\.claude)/[\w./-]+\.(?:py|json|jsonl)\b',
                                          path.read_text())
                   if not (ROOT / name).exists()]
        self.assertEqual(missing, [])

    def test_a_removed_name_is_found_at_any_depth(self):
        modules = {'audit': [{'measure'}]}
        for source, expected in (
                ('def late():\n    from audit import volume\n', 'x:2: audit has no volume'),
                ('import audit as a\n\ndef late():\n    return a.volume()\n', 'x:4: a has no volume'),
                ('from removed import thing\n', 'x:1: no module removed'),
                ('def broken(:\n', 'x: invalid syntax')):
            with self.subTest(source=source):
                [problem] = problems([('x', source)], modules)
                self.assertTrue(problem.startswith(expected), problem)
        self.assertEqual(problems([('x', 'import json\nfrom audit import measure\n')], modules), [])


if __name__ == '__main__':
    unittest.main()
