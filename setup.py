"""Compatibility entry point for older pip/setuptools installations.

``pyproject.toml`` remains authoritative for modern builds.  Some supported
macOS systems still ship pip 21 with setuptools 58; those versions execute
``setup.py`` without understanding PEP 621 and otherwise produce an
``UNKNOWN-0.0.0`` wheel.  Keep this deliberately small fallback in sync with
the public package identity.
"""

from pathlib import Path

from setuptools import find_packages, setup


ROOT = Path(__file__).resolve().parent


setup(
    name="arkhe-phylo",
    version="0.7.0.dev1",
    description=(
        "Project-oriented reproducible integrative taxonomy analysis framework"
    ),
    long_description=(ROOT / "README.md").read_text(encoding="utf-8"),
    long_description_content_type="text/markdown",
    author="Qi Zhong",
    license="MIT",
    packages=find_packages(include=("arkhe", "arkhe.*")),
    py_modules=("arkhe_cli",),
    include_package_data=True,
    install_requires=("biopython>=1.85,<2",),
    python_requires=">=3.9",
    entry_points={"console_scripts": ("arkhe=arkhe.main:main",)},
)
