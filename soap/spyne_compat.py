"""
The latest spyne release (2.14) bundles an old six whose import hook lacks
find_spec, which Python 3.12 requires. Load that copy up front and add it.
"""
import importlib.util
import os
import sys

_NAME = "spyne.util.six"


def _load_bundled_six():
    spyne_dir = importlib.util.find_spec("spyne").submodule_search_locations[0]
    spec = importlib.util.spec_from_file_location(
        _NAME, os.path.join(spyne_dir, "util", "six.py"))
    six = importlib.util.module_from_spec(spec)
    sys.modules[_NAME] = six
    spec.loader.exec_module(six)
    return six


def _find_spec(self, fullname, path, target=None):
    if fullname in self.known_modules:
        return importlib.util.spec_from_loader(fullname, self)
    return None


if _NAME not in sys.modules:
    _importer = type(_load_bundled_six()._importer)
    if not hasattr(_importer, "find_spec"):
        _importer.find_spec = _find_spec
        _importer.create_module = lambda self, spec: self.load_module(spec.name)
        _importer.exec_module = lambda self, module: None
