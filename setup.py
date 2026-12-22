"""Copies the files behind the cellStudio ``?`` panels into the built package.

``cellTools/ui/server/docs.py`` serves README.md and a few files of ``docs/``; an installed wheel has no
checkout beside it, so the build puts them in ``cellTools/ui/server/_docs/`` (same layout as the checkout).
Everything else is in pyproject.toml.
"""
from pathlib import Path

from setuptools import setup
from setuptools.command.build_py import build_py

ROOT = Path(__file__).resolve().parent
PATTERNS = ["README.md", "docs/doublet_tools.md", "docs/cellstudio/*.md", "docs/cellstudio/img/*.png",
            "docs/benchmarks/*.md"]


class BuildPy(build_py):
    def run(self):
        super().run()
        dest = Path(self.build_lib) / "cellTools" / "ui" / "server" / "_docs"
        for pattern in PATTERNS:
            for src in ROOT.glob(pattern):
                target = dest / src.relative_to(ROOT)
                target.parent.mkdir(parents=True, exist_ok=True)
                self.copy_file(str(src), str(target))


setup(cmdclass={"build_py": BuildPy})
