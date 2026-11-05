#!/bin/bash
# Clean build artifacts, Python bytecode and the Numba cache

cd "$(dirname "$0")"

rm -rf build/ dist/ *.egg-info/
# compiled module of the former Cython geometry matrix generator
rm -f pytomo/geom_mat_gen_cython.c pytomo/geom_mat_gen_cython*.so pytomo/geom_mat_gen_cython*.pyd

find . -type d -name __pycache__ -exec rm -rf {} + 2>/dev/null || true
find . -name "*.pyc" -delete 2>/dev/null || true

echo "Clean complete!"
