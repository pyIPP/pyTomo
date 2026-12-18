"""Replace `from pytomo.x import *` by explicit imports of the names actually used.

Names are resolved by importing the module (so names it re-exports, e.g. `np`,
are found too). Modules become `import a.b as name`.
usage: python tools/destar_internal.py FILE ...   (run with tests/ on sys.path for fake MDSplus)
"""
import ast
import builtins
import importlib
import symtable
import sys
import types


def bound(src, path):
    out = set()

    def walk(t):
        for s in t.get_symbols():
            if s.is_assigned() or s.is_imported() or s.is_parameter():
                out.add(s.get_name())
        for c in t.get_children():
            walk(c)
    walk(symtable.symtable(src, path, 'exec'))
    return out


def convert(path):
    src = open(path).read()
    tree = ast.parse(src)
    stars = [n for n in tree.body if isinstance(n, ast.ImportFrom) and n.module
             and n.module.startswith('pytomo') and n.names[0].name == '*']
    if not stars:
        return
    loads = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
    loads |= {n.value.id for n in ast.walk(tree) if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name)}
    local = bound(src, path) - {a.asname or a.name for n in stars for a in n.names}
    lines = src.splitlines(keepends=True)
    taken = set()
    for node in reversed(stars):
        mod = importlib.import_module(node.module)
        names = sorted(n for n in loads if n in vars(mod) and not n.startswith('_')
                       and n not in local and n not in taken and not hasattr(builtins, n))
        taken |= set(names)
        new = []
        objs = [n for n in names if not isinstance(vars(mod)[n], types.ModuleType)]
        for n in names:
            obj = vars(mod)[n]
            if isinstance(obj, types.ModuleType):
                new.append('import %s as %s\n' % (obj.__name__, n) if obj.__name__.split('.')[-1] != n or '.' in obj.__name__
                           else 'import %s\n' % n)
        if objs:
            new.append('from %s import %s\n' % (node.module, ', '.join(objs)))
        lines[node.lineno - 1] = ''.join(new)
        print(path, node.module, '->', names)
    open(path, 'w').write(''.join(lines))


if __name__ == '__main__':
    for p in sys.argv[1:]:
        convert(p)
