#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Setup script for pyTomo (pure Python, the geometry matrix generator uses Numba)
"""

from setuptools import setup, find_packages

setup(
    name="pyTomo",
    version="1.0.2",
    description="Tomography reconstruction code for fusion plasmas",
    author="Tomas Odstrcil",
    packages=find_packages(),
    package_data={
        'pytomo': [
            '*.cfg',
            'geometry/**/*',
            'delaunay/**/*',
            'spqr/**/*',
            'ufiles/**/*',
        ],
    },
    zip_safe=False,
    python_requires=">=3.12",
    install_requires=[
        "numpy>=1.26",
        "scipy>=1.13",
        "numba>=0.59",
        "matplotlib>=3.8",
        "Pillow>=5.0.0",
        "netCDF4",
        "scikit-sparse>=0.4.12",
    ],
    extras_require={"gui": ["PyQt6>=6.5"], "test": ["pytest", "pytest-qt"]},
    entry_points={
        'console_scripts': [
            'pytomo=pytomo.pytomo:main',
        ],
    },
)