"""The Python API also works when no native compiler is installed."""

import os
import shutil
import sys

from setuptools import Extension, setup

options = {}
if sys.platform == "win32" and not shutil.which("cl") and shutil.which("gcc"):
    options["build_ext"] = {"compiler": "mingw32"}

sources = ["src/biocrate/_native/_C.c", "src/biocrate/_native/processing.c",
           "src/biocrate/_native/structure.c", "src/biocrate/_native/spatial.c", "src/biocrate/_native/text.c",
           "src/biocrate/_native/components.c"]
build_native = os.environ.get("BIOCRATE_BUILD_NATIVE", "1") != "0"
extensions = [Extension("biocrate._native._C", sources, optional=True)] if build_native else []
setup(ext_modules=extensions, options=options)
