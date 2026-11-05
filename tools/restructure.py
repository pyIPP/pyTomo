"""One-off package restructuring: move modules and rewrite imports.

1. relative imports -> absolute `pytomo.` imports (in every .py of the package)
2. git mv according to MOVES
3. rewrite module names in import statements and in `pytomo.x` strings

usage: python tools/restructure.py PACKAGE_DIR [EXTRA_FILE ...]
EXTRA_FILEs (e.g. roto_tomo) get only step 3.
"""
import ast
import os
import subprocess
import sys

MOVES = {  # old module (dotted, relative to pytomo) -> new
    'geometry': 'machines',
    'prepare_data_JET': 'machines.JET.prepare_data_JET',
    'prepare_data_compass': 'machines.compass.prepare_data_compass',
    'prepare_data_golem': 'machines.golem.prepare_data_golem',
    'prepare_data_ToreSupra': 'machines.toresupra.prepare_data_ToreSupra',
    'GUI': 'gui.main_window',
    'data_preprocessing': 'gui.data_preprocessing',
    'qt': 'gui.qt',
    'zernike': 'utils.zernike',
    'tqdm': 'utils.tqdm',
    'fconf': 'utils.fconf',
    'save_ascii': 'utils.save_ascii',
    'ufiles': 'utils.ufiles',
    'linear_methods': 'core.linear_methods',
    'mat_deriv_B': 'core.mat_deriv_B',
    'annulus': 'core.annulus',
    'geom_mat_setting': 'core.geom_mat_setting',
    'graph_derivation': 'core.graph_derivation',
    'orthogonal_trans': 'core.orthogonal_trans',
    'sparse_cholesky': 'core.sparse_cholesky',
    'phantom_generator': 'core.phantom_generator',
    'asymmetries': 'analysis.asymmetries',
    'sawtooths': 'analysis.sawtooths',
    'imp_analysis': 'analysis.imp_analysis',
}
PKG = 'pytomo'


def module_of(path, root):
    rel = os.path.relpath(path, root)[:-3].replace(os.sep, '.')
    return PKG + '.' + rel[:-9] if rel.endswith('__init__') else PKG + '.' + rel


def rename(mod):
    """Apply MOVES to an absolute dotted module name."""
    if not mod.startswith(PKG + '.'):
        return mod
    rest = mod[len(PKG) + 1:]
    for old in sorted(MOVES, key=len, reverse=True):
        if rest == old or rest.startswith(old + '.'):
            return PKG + '.' + MOVES[old] + rest[len(old):]
    return mod


def edit_imports(path, func):
    """func(node) -> replacement source line(s) or None for each Import/ImportFrom."""
    src = open(path).read()
    tree = ast.parse(src)
    lines = src.splitlines(keepends=True)
    edits = []
    for node in ast.walk(tree):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            new = func(node)
            if new is not None:
                edits.append((node.lineno, node.end_lineno, node.col_offset, node.end_col_offset, new))
    for l0, l1, c0, c1, new in sorted(edits, reverse=True):
        # keep text before and after the statement (e.g. '; x = 1' or a comment)
        lines[l0 - 1:l1] = [lines[l0 - 1][:c0] + new + lines[l1 - 1][c1:]]
    open(path, 'w').write(''.join(lines))
    return len(edits)


def absolutize(path, root):
    mod = module_of(path, root)
    is_pkg = path.endswith('__init__.py')
    base = mod.split('.') if is_pkg else mod.split('.')[:-1]

    def func(node):
        if isinstance(node, ast.ImportFrom) and node.level:
            parts = base[:len(base) - node.level + 1]
            target = '.'.join(parts + ([node.module] if node.module else []))
            names = ', '.join(a.name + (' as ' + a.asname if a.asname else '') for a in node.names)
            return 'from %s import %s' % (target, names)
        return None
    return edit_imports(path, func)


def rewrite(path):
    def func(node):
        if isinstance(node, ast.ImportFrom) and node.module and rename(node.module) != node.module:
            names = ', '.join(a.name + (' as ' + a.asname if a.asname else '') for a in node.names)
            return 'from %s import %s' % (rename(node.module), names)
        if isinstance(node, ast.ImportFrom) and node.module == PKG:
            # from pytomo import GUI  ->  from pytomo.gui import main_window as GUI
            out = []
            for a in node.names:
                new = rename(PKG + '.' + a.name)
                if new == PKG + '.' + a.name:
                    out.append('from %s import %s' % (PKG, a.name + (' as ' + a.asname if a.asname else '')))
                else:
                    parent, leaf = new.rsplit('.', 1)
                    out.append('from %s import %s as %s' % (parent, leaf, a.asname or a.name))
            return '; '.join(out) if len(out) > 1 else out[0]
        if isinstance(node, ast.Import) and any(rename(a.name) != a.name for a in node.names):
            out = []
            for a in node.names:
                new = rename(a.name)
                if new != a.name and not a.asname:
                    # keep the old name bound: import pytomo.x.y as y is not equivalent, so be explicit
                    out.append('import %s' % new)
                else:
                    out.append('import %s%s' % (new, ' as ' + a.asname if a.asname else ''))
            return '; '.join(out)
        return None
    return edit_imports(path, func)


def py_files(root):
    for d, _, files in os.walk(root):
        if '__pycache__' in d or 'delaunay' in d:
            continue
        for f in files:
            if f.endswith('.py'):
                yield os.path.join(d, f)


def main(root, *extra):
    root = os.path.abspath(root)
    for p in py_files(root):
        try:
            absolutize(p, root)
        except SyntaxError as e:
            print('skip (syntax error):', p, e)
    for d in ('gui', 'utils', 'core', 'analysis'):
        os.makedirs(os.path.join(root, d), exist_ok=True)
        init = os.path.join(root, d, '__init__.py')
        if not os.path.exists(init):
            open(init, 'w').write('')
            subprocess.run(['git', 'add', init], check=True)
    for old, new in MOVES.items():
        src = os.path.join(root, *old.split('.'))
        src = src if os.path.isdir(src) else src + '.py'
        dst = os.path.join(root, *new.split('.'))
        dst = dst if os.path.isdir(src) else dst + '.py'
        subprocess.run(['git', 'mv', src, dst], check=True)
    for p in list(py_files(root)) + list(extra):
        try:
            rewrite(p)
        except SyntaxError as e:
            print('skip (syntax error):', p, e)


if __name__ == '__main__':
    main(*sys.argv[1:])
