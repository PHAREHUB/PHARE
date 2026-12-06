import importlib
import unittest
from pathlib import Path

import pybindlibs


class ImportAllModulesTest(unittest.TestCase):
    def test_every_simulator_module_imports(self):
        configured = Path(next(iter(pybindlibs.__path__))) / "configured_modules.txt"
        names = sorted(configured.read_text().split())
        self.assertTrue(names)
        for name in names:
            with self.subTest(module=name):
                importlib.import_module(f"pybindlibs.{name}")


if __name__ == "__main__":
    unittest.main()
