"""Enumerate the exact parent zero set without importing its search stack."""
import ast
from itertools import combinations_with_replacement
from pathlib import Path


def grids():
    tree = ast.parse(Path('../multiset_cubic_20261214/s4.py').read_text())
    node, = [x for x in tree.body if isinstance(x, ast.FunctionDef) and x.name == 'zeros']
    env = dict(combinations_with_replacement=combinations_with_replacement)
    exec(compile(ast.Module([node], type_ignores=[]), 's4.py', 'exec'), env)
    return [[p for _, p in env['zeros'](t)] for t in range(13)]


if __name__ == '__main__':
    for pts in grids():
        print(len(pts))
        for p in pts:
            print(*p)
