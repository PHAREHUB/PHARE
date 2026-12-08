"""res/cmake/iwyu.py against small fixtures: no include-what-you-use, clang or build needed,
a fake iwyu executable where main() itself runs.

run: python3 -m unittest discover -s res/cmake/tests
"""

import contextlib
import fcntl
import json
import os
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

HERE = Path(__file__).resolve().parent
IWYU_PY = HERE.parent / "iwyu.py"
sys.path.insert(0, str(HERE.parent))

import iwyu  # noqa: E402


class Tree:
    """a throwaway project (src/) and build directory"""

    def __init__(self):
        self.dir = tempfile.TemporaryDirectory()
        self.root = Path(self.dir.name).resolve()
        self.project = self.root / "project"
        self.build = self.root / "build"
        (self.project / "src").mkdir(parents=True)
        (self.build / "iwyu").mkdir(parents=True)
        self.reports = self.build / "iwyu"

    def write(self, rel, text=""):
        path = self.project / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return path

    def compile_commands(self, entries):
        path = self.build / "compile_commands.json"
        path.write_text(json.dumps(entries))
        return path

    def args(self, **kw):
        return SimpleNamespace(
            build=str(self.build),
            compile_commands=str(self.build / "compile_commands.json"),
            only=["src"],
            ninja="",
            **kw,
        )

    def entry(self, source, output):
        return {
            "directory": str(self.build),
            "file": str(self.project / source),
            "command": f"c++ -c {self.project / source} -o {output}",
            "output": output,
        }


class Case(unittest.TestCase):
    def tree(self):
        t = Tree()
        self.addCleanup(t.dir.cleanup)
        return t


class EntryOutput(unittest.TestCase):
    """compile_commands.json "output": relative up to CMake 4.0, absolute from 4.1"""

    def test_relative_absolute_missing(self):
        self.assertEqual(iwyu._entry_output({"output": "src/a.o"}, "/b"), "src/a.o")
        self.assertEqual(iwyu._entry_output({"output": "/b/src/a.o"}, "/b"), "src/a.o")
        self.assertEqual(iwyu._entry_output({}, "/b", "d"), "d")
        self.assertIsNone(iwyu._entry_output({}, "/b"))


class AbsoluteOutputs(Case):
    """with CMake >= 4.1 outputs, translation units are neither all skipped nor their reports
    pruned"""

    def setUp(self):
        self.t = self.tree()
        self.t.write("src/a.cpp")
        b = self.t.build
        self.t.compile_commands(
            [
                self.t.entry("src/a.cpp", str(b / "t1/a.o")),
                self.t.entry("src/a.cpp", str(b / "t2/a.o")),
            ]
        )

    def test_is_first(self):
        source = self.t.project / "src/a.cpp"
        self.assertTrue(iwyu._is_first(source, "t1/a.o", self.t.args()))
        self.assertFalse(iwyu._is_first(source, "t2/a.o", self.t.args()))

    def test_prune_keeps_reports_of_listed_units(self):
        kept = self.t.reports / iwyu._tu_report_name("t1/a.o")
        gone = self.t.reports / iwyu._tu_report_name("old/b.o")
        kept.write_text("")
        gone.write_text("")
        iwyu._prune(self.t.args(), self.t.project, self.t.reports, "t1/a.o")
        self.assertTrue(kept.exists())
        self.assertFalse(gone.exists())

    def test_flags_by_source_output_is_relative(self):
        by_source = iwyu._flags_by_source(self.t.project, self.t.args())
        self.assertEqual(by_source[self.t.project / "src/a.cpp"][2], "t1/a.o")


class MakefileOutputs(Case):
    """make compiles from the target's directory, -o relative to it, while compile_commands.json
    outputs are relative to the build directory: neither is the first command skipped nor its
    report pruned"""

    def setUp(self):
        self.t = self.tree()
        self.t.write("src/a.cpp")
        self.target = self.t.build / "sub"
        self.target.mkdir()
        self.t.compile_commands(
            [
                self.t.entry("src/a.cpp", "sub/CMakeFiles/l1.dir/a.cpp.o"),
                self.t.entry("src/a.cpp", "sub/CMakeFiles/l2.dir/a.cpp.o"),
            ]
        )

    def output(self, o, cwd):
        with contextlib.chdir(cwd):
            return iwyu._build_output(o, self.t.args().build)

    def test_build_output(self):
        made = "sub/CMakeFiles/l1.dir/a.cpp.o"
        self.assertEqual(self.output("CMakeFiles/l1.dir/a.cpp.o", self.target), made)
        self.assertEqual(self.output(made, self.t.build), made)  # ninja

    def test_is_first(self):
        source = self.t.project / "src/a.cpp"
        first = self.output("CMakeFiles/l1.dir/a.cpp.o", self.target)
        other = self.output("CMakeFiles/l2.dir/a.cpp.o", self.target)
        self.assertTrue(iwyu._is_first(source, first, self.t.args()))
        self.assertFalse(iwyu._is_first(source, other, self.t.args()))

    def test_prune_keeps_own_report(self):
        output = self.output("CMakeFiles/l1.dir/a.cpp.o", self.target)
        kept = self.t.reports / iwyu._tu_report_name(output)
        gone = self.t.reports / iwyu._tu_report_name("old/b.o")
        kept.write_text("")
        gone.write_text("")
        iwyu._prune(self.t.args(), self.t.project, self.t.reports, output)
        self.assertTrue(kept.exists())
        self.assertFalse(gone.exists())


class BuildJobs(unittest.TestCase):
    """the header pass runs as many at a time as the build that runs it"""

    def jobs(self, ancestors, makeflags=None, cores=16):
        env = {} if makeflags is None else {"MAKEFLAGS": makeflags}
        with (
            mock.patch.object(iwyu, "_ancestors", return_value=iter(ancestors)),
            mock.patch.object(iwyu, "_cores", return_value=cores),
            mock.patch.dict(os.environ, env, clear=True),
        ):
            return iwyu._build_jobs()

    def test_make(self):
        make = [("sh", ["sh"]), ("make", ["make"])]
        self.assertEqual(self.jobs(make, ""), 1)
        self.assertEqual(self.jobs(make, "s -j4 --jobserver-auth=fifo:/tmp/x"), 4)
        self.assertEqual(self.jobs(make, "-j"), 16)

    def test_ninja(self):
        ninja = lambda *a: [
            ("sh", ["sh"]),
            ("cmake", ["cmake"]),
            ("ninja", ["ninja", *a]),
        ]
        self.assertEqual(self.jobs(ninja("-j3")), 3)
        self.assertEqual(self.jobs(ninja("-C", "build", "-j", "5")), 5)
        self.assertEqual(self.jobs(ninja("-j0")), 16)
        self.assertEqual(self.jobs(ninja()), 18)  # ninja's default, cores + 2
        self.assertEqual(self.jobs(ninja(), cores=2), 3)
        self.assertEqual(self.jobs(ninja(), cores=1), 2)

    def test_nearest_build_tool_wins(self):
        nested = [("ninja", ["ninja", "-j3"]), ("make", ["make"])]
        self.assertEqual(self.jobs(nested, "-j8"), 3)

    def test_unknown_is_serial(self):
        self.assertEqual(self.jobs([("bash", ["bash"])]), 1)
        self.assertEqual(self.jobs([]), 1)


class Headers(Case):
    def setUp(self):
        self.t = self.tree()

    def report(self, rel):
        return self.t.reports / iwyu._header_report_name(Path(rel))

    def test_stale_only_when_changed_after_its_report(self):
        changed = self.t.write("src/changed.hpp")
        self.t.write("src/same.hpp")
        self.t.write("src/new.hpp")
        old = time.time() - 100
        self.report("src/changed.hpp").write_text("")
        os.utime(self.report("src/changed.hpp"), (old, old))
        self.report("src/same.hpp").write_text("")  # after the header
        stale = iwyu._stale_headers(self.t.project, ["src"], self.t.reports)
        self.assertEqual(stale, [changed])  # new.hpp: no report yet, for --headers_with

    def test_error_marker(self):
        report = self.report("src/a.hpp")
        iwyu._write_report(report, "a.hpp:1: error: x", "src/a.hpp")
        self.assertEqual(iwyu._err(report).read_text(), "src/a.hpp\n")
        iwyu._write_report(report, "(a.hpp has correct #includes/fwd-decls)", "src/a.hpp")
        self.assertFalse(iwyu._err(report).exists())


class IncludePaths(Case):
    """the project's own paths go to iwyu as -I, others as -isystem, whatever the build had"""

    def test_by_origin(self):
        t = self.tree()
        args = t.args()
        src, other = str(t.project / "src"), "/usr/include/thing"
        out = iwyu._project_paths_not_system(
            ["-isystem", src, f"-I{other}", "-isystem", str(t.project), "-O2"],
            t.project,
            args,
        )
        self.assertEqual(out, [f"-I{src}", "-isystem", other, f"-I{t.project}", "-O2"])


class SpellFromRoot(Case):
    """test headers iwyu finds through a test target's own include paths are spelled from the
    root, "tests/...", as the project does"""

    def test_added_includes_only(self):
        t = self.tree()
        t.write("src/phare_core.hpp")
        t.write("tests/a/b/param.hpp")
        t.write("tests/a/b/c/near.hpp")
        source = t.write("tests/a/b/c/test.cpp")
        before = '#include "near.hpp"\n'
        after = (
            '#include "near.hpp"\n'
            '#include "param.hpp" // IWYU pragma: keep\n'
            '#include "phare_core.hpp"\n'
            '#include "generated.hpp"\n'
            "#include <vector>\n"
        )
        self.assertEqual(
            iwyu._spell_from_root(after, before, source, t.project),
            '#include "near.hpp"\n'  # already there: not iwyu's to respell
            '#include "tests/a/b/param.hpp" // IWYU pragma: keep\n'
            '#include "phare_core.hpp"\n'  # from src/
            '#include "generated.hpp"\n'  # not in the project, e.g. the build directory
            "#include <vector>\n",
        )


class HeaderLock(Case):
    """one header pass at a time, and only a translation unit with headers to check waits for it,
    not to hold its build slot idle while the full pass runs"""

    def setUp(self):
        self.t = self.tree()
        self.source = self.t.write("src/a.cpp")
        self.t.write("src/main.cpp")
        self.header = self.t.write("src/h.hpp")
        # the headers of src/ take the flags of --headers_with, from compile_commands.json
        self.t.compile_commands([self.t.entry("src/main.cpp", "main.o")])
        fake = self.t.root / "fake_iwyu"
        fake.write_text("#!/bin/sh\necho '(fake has correct #includes/fwd-decls)'\n")
        fake.chmod(0o755)
        self.fake = fake

    def run_tu(self, timeout):
        cmd = [
            sys.executable,
            str(IWYU_PY),
            "--iwyu",
            str(self.fake),
            "--fix_include",
            "true",
            "--project",
            str(self.t.project),
            "--build",
            str(self.t.build),
            "--only",
            "src",
            "--compile_commands",
            str(self.t.build / "compile_commands.json"),
            "--headers_with",
            "src/main.cpp",
            "--jobs",
            "1",
            "--",
            "-c",
            str(self.source),
            "-o",
            "a.o",
        ]
        return subprocess.run(
            cmd, cwd=self.t.build, capture_output=True, timeout=timeout, check=False
        )

    @contextlib.contextmanager
    def hold_lock(self):
        with open(self.t.reports / ".headers.lock", "w") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            yield

    def test_no_stale_header_does_not_wait(self):
        with self.hold_lock():
            self.assertEqual(self.run_tu(timeout=20).returncode, 0)

    def test_stale_header_waits_then_checks_it(self):
        report = self.t.reports / iwyu._header_report_name(Path("src/h.hpp"))
        report.write_text("")
        old = time.time() - 100
        os.utime(report, (old, old))
        with self.hold_lock(), self.assertRaises(subprocess.TimeoutExpired):
            self.run_tu(timeout=2)
        self.assertEqual(self.run_tu(timeout=20).returncode, 0)
        self.assertIn("correct #includes", report.read_text())


if __name__ == "__main__":
    unittest.main()
