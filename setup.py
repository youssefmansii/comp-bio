import sys

from setuptools import Extension, setup

# optional=True: without a C compiler the package still installs and uses the Python version.
setup(ext_modules=[Extension(
    "evo_sim._fast", ["src/evo_sim/_fast.c"], optional=True,
    extra_compile_args=["/O2"] if sys.platform == "win32" else ["-O3"],
)])
