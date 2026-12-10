"""include-what-you-use for -DwithIWYU=ON, set as CMAKE_CXX_INCLUDE_WHAT_YOU_USE (res/cmake/iwyu.cmake)

CMake runs this per translation unit as: iwyu.py <options> -- <iwyu args> <compile args>
iwyu's report for the translation unit is kept in <build>/iwyu/, then all kept reports are applied
by fix_include to copies of the reported files, and <build>/iwyu.diff is the diff of those copies,
a patch for `git apply`, absent if there is nothing to change. Translation units outside --only
directories (dependencies, subprojects) are skipped, as are all but the first compile command of
a source in --compile_commands: the others are the same source with other options (e.g. the
cpp_simulator.cpp permutations) and would mostly repeat its report.

Most of src/ is headers no translation unit is named after, iwyu only reports on a translation unit
and its own header. So when the translation unit is --headers_with, every header in the --only
directories is also checked on its own (-x c++-header), as many at a time as the build runs (--jobs,
else make's or ninja's -j), one header pass at a time. Headers in the --only directory of
--headers_with take its flags, it has every include path. Other headers (tests, benches) take the
flags, from --compile_commands, of a translation unit that includes them, directly or through other
headers: their targets add include paths (gtest, benchmark, pybind11, the test's own directories).
Any other translation unit checks again the headers changed since their report, not those whose own
includes changed: --headers_with recompiling checks them all.

A translation unit or header iwyu fails on (its report has errors, and no suggestions), or a
header no compiled translation unit includes (e.g. tests of a disabled directory), is listed in
<build>/iwyu.errors, absent if there are none: an absent iwyu.diff with an iwyu.errors is no pass.
Reports of translation units no longer in --compile_commands, or of headers no longer there, are
dropped before the diff.

With --ninja, translation units the default build compiles are preferred: targets skipped at this
test level (EXCLUDE_FROM_ALL) are still in --compile_commands, without their test flags (e.g.
-DPHARE_HAS_HIGHFIVE).

iwyu spells what it finds through -I with "" and through -isystem with <>, PHARE spells its own
headers with "" and third party ones with <>. Include paths are passed to iwyu by origin, not as
the build has them: the project and build roots and the --only directories as -I (test targets
get src/ through -isystem), anything else (subprojects, highfive's -I) as -isystem.

fix_include doesn't order what it adds as the project does. --clang_format formats the #include
runs of each copy fix_include changed with the project's .clang-format (only those lines). Files
iwyu has nothing to say about are not formatted here: an unsorted but complete include list is
for the clang-format check, not this diff.
"""

import argparse
import concurrent.futures
import difflib
import fcntl
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    split = sys.argv.index("--")
    args = _parse_args(sys.argv[1:split])
    rest = sys.argv[split + 1 :]

    project = Path(args.project).resolve()
    source = Path(rest[rest.index("-c") + 1]).resolve()
    output = _build_output(rest[rest.index("-o") + 1], args.build)
    if not _is_checked(source, project, args.only):
        return 0
    if not _is_first(source, output, args):
        return 0
    rest = _project_paths_not_system(rest, project, args)

    reports = Path(args.build) / "iwyu"
    reports.mkdir(parents=True, exist_ok=True)

    report = reports / _tu_report_name(output)
    # non-zero exit when it has suggestions
    proc = subprocess.run([args.iwyu, *rest], check=False, capture_output=True, text=True)
    _write_report(report, proc.stdout + proc.stderr, str(source.relative_to(project)))

    if args.headers_with:
        # one header pass at a time, --jobs headers each: every translation unit of a parallel
        # build would otherwise check the same stale headers with --jobs of its own. Only a
        # unit with headers to check waits for the lock, not to hold its build slot idle while
        # the full pass runs; which are stale is decided again under it, the ones waiting find
        # those done
        is_headers_with = source == (project / args.headers_with).resolve()
        if is_headers_with or _stale_headers(project, args.only, reports):
            with open(reports / ".headers.lock", "w") as lock:
                fcntl.flock(lock, fcntl.LOCK_EX)
                if is_headers_with:
                    headers(args, project, reports, rest)
                else:
                    stale = _stale_headers(project, args.only, reports)
                    if stale:
                        headers(args, project, reports, rest, stale)

    # parallel builds: each translation unit wrote its report before taking the lock,
    # so the last one to take it sees every report
    with open(reports / ".lock", "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        _prune(args, project, reports, output)
        errors = "".join(sorted(e.read_text() for e in reports.glob("*.err")))
        _write_or_remove(Path(args.build) / "iwyu.errors", errors)
        _write_or_remove(Path(args.build) / "iwyu.diff", diff(args, project, reports))
    return 0  # never fail the compile, the diff is the result


def headers(args, project, reports, rest, files=None):
    """the headers through iwyu on their own, with the flags of --headers_with or of the nearest
    translation unit (module docstring): every header in the --only directories when run for
    --headers_with (files None, rest its flags), else the files given"""
    iwyu_args, compile_args = _split_iwyu_args(rest)
    headers_with = (project / args.headers_with).resolve()
    own_root = _only_root(headers_with, project, args.only)
    by_source = _flags_by_source(project, args)
    if files is None:
        own = (None, compile_args)
    else:  # None if not in --compile_commands: its headers wait for it
        own = by_source[headers_with][:2] if headers_with in by_source else None
    built = _built_sources(args, by_source)
    includers = _includers(project, args.only)
    files = sorted(files if files is not None else _headers(project, args.only))

    def check(header):
        rel = header.relative_to(project)
        report = reports / _header_report_name(rel)
        if header.is_relative_to(own_root):
            if own is None:
                return
            cwd, flags = own
        else:
            found = _includer_flags(header, built, includers) or _includer_flags(
                header, by_source, includers
            )
            if not found:
                report.unlink(missing_ok=True)
                _write(_err(report), f"{rel} (no compiled translation unit includes it)\n")
                return
            cwd, flags, _ = found
        proc = subprocess.run(  # non-zero exit when it has suggestions
            [args.iwyu, *iwyu_args, *flags, "-x", "c++-header", str(header)],
            check=False,
            capture_output=True,
            text=True,
            cwd=cwd,
        )
        _write_report(report, proc.stdout + proc.stderr, str(rel))

    with concurrent.futures.ThreadPoolExecutor(args.jobs or _build_jobs()) as pool:
        list(pool.map(check, files))


def _headers(project, only):
    return [f for o in only for f in (project / o).rglob("*") if f.suffix in (".h", ".hpp")]


def _header_report_name(rel):
    return "header__" + str(rel).replace("/", "__") + ".out"


def _cores():
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


def _ancestors():
    """(name, command line) of the processes above this one, nearest first, where /proc has them"""
    pid = os.getppid()
    while pid > 1:
        try:
            name = Path(f"/proc/{pid}/comm").read_text().strip()
            args = Path(f"/proc/{pid}/cmdline").read_bytes().decode().split("\0")
            pid = int(Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()[1])
        except (OSError, ValueError, IndexError):
            return
        yield name, args


def _build_jobs():
    """as many at a time as the build that runs this: make's -j from MAKEFLAGS (none is serial,
    a bare -j unlimited), ninja's -j from its command line (0 unlimited, none its default of
    cores + 2), else one"""
    for name, args in _ancestors():
        if name == "make" or name == "gmake":
            flags = os.environ.get("MAKEFLAGS", "").split()
            for flag in flags:
                if m := re.fullmatch(r"-j(\d*)", flag):
                    return int(m.group(1)) if m.group(1) else _cores()
            return 1
        if name == "ninja":
            for i, arg in enumerate(args):
                value = arg[2:] if arg.startswith("-j") and len(arg) > 2 else None
                if arg == "-j" and i + 1 < len(args):
                    value = args[i + 1]
                if value is not None and value.isdigit():
                    return int(value) or _cores()
            cores = _cores()
            return {0: 2, 1: 2, 2: 3}.get(cores, cores + 2)
    return 1


def _stale_headers(project, only, reports):
    """headers changed since their report, those without one wait for --headers_with"""
    stale = []
    for f in _headers(project, only):
        report = reports / _header_report_name(f.relative_to(project))
        if report.exists() and f.stat().st_mtime > report.stat().st_mtime:
            stale.append(f)
    return stale


def _prune(args, project, reports, output):
    """drop the reports (and error markers) of translation units no longer in --compile_commands
    and of headers no longer there; nothing is dropped if this translation unit's own report
    name isn't found among them (the names would not match)"""
    try:
        entries = json.loads(Path(args.compile_commands).read_text())
    except (OSError, ValueError):
        return
    keep = {_tu_report_name(_entry_output(e, args.build)) for e in entries if "output" in e}
    if _tu_report_name(output) not in keep:
        return
    keep |= {_header_report_name(f.relative_to(project)) for f in _headers(project, args.only)}
    for f in [*reports.glob("*.out"), *reports.glob("*.err")]:
        if f.with_suffix(".out").name not in keep:
            f.unlink(missing_ok=True)


def _tu_report_name(output):
    """the object file is unique per target, a source can be compiled for several"""
    return output.replace("/", "__") + ".out"


def _err(report):
    return report.with_suffix(".err")


def _write_report(report, out, name):
    """the report, and next to it an error marker naming the file if iwyu failed on it"""
    _write(report, out)
    if "error:" in out:
        _write(_err(report), name + "\n")
    else:
        _err(report).unlink(missing_ok=True)


def diff(args, project, reports):
    """all reports applied to copies of the reported files, as a patch relative to the project"""
    text = "".join(f.read_text() for f in sorted(reports.glob("*.out")))
    reported = {
        Path(m.group(1)).resolve()
        for m in re.finditer(r"^(.+) should (?:add|remove) these lines:$", text, re.M)
    }
    reported = sorted(f for f in reported if f.is_file() and _is_checked(f, project, args.only))
    if not reported:
        return ""

    with tempfile.TemporaryDirectory(dir=args.build) as tmp:
        for f in reported:
            copy = Path(tmp) / f.relative_to(project)
            copy.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(f, copy)

        # reports name files by absolute path, point them at the copies
        text = text.replace(str(project) + os.sep, tmp + os.sep)
        only_re = "^" + re.escape(tmp) + "/(" + "|".join(map(re.escape, args.only)) + ")/"
        subprocess.run(
            [args.fix_include, *args.fix_args.split(), "--only_re", only_re],
            check=False,  # non-zero exit when there are edits
            input=text,
            capture_output=True,
            text=True,
        )

        patch = []
        for f in reported:
            rel = f.relative_to(project)
            copy = Path(tmp) / rel
            before, after = f.read_text(), copy.read_text()
            if after == before:
                continue
            spelled = _spell_from_root(after, before, f, project)
            if spelled != after:
                copy.write_text(spelled)
                after = spelled
            if args.clang_format:
                after = format_includes(args.clang_format, project, copy)
            patch += difflib.unified_diff(
                before.splitlines(keepends=True),
                after.splitlines(keepends=True),
                f"a/{rel}",
                f"b/{rel}",
            )
    return "".join(patch)


def _spell_from_root(text, before, path, project):
    """the "..." includes fix_include added that resolve only next to the file or in a directory
    above it (a test target's own include paths), spelled from the project root as PHARE does:
    "tests/..." rather than a bare name. Those resolving from src/ or the root are kept"""
    kept = set(before.splitlines())
    out = []
    for line in text.splitlines(keepends=True):
        m = re.match(r'(\s*#\s*include\s*)"([^"]+)"(.*)', line, re.S)
        if m and line.rstrip("\n") not in kept:
            name = m.group(2)
            if not ((project / "src" / name).is_file() or (project / name).is_file()):
                for d in [path.parent, *path.parent.parents]:
                    if not d.is_relative_to(project):
                        break
                    if (d / name).is_file():
                        line = f'{m.group(1)}"{(d / name).relative_to(project)}"{m.group(3)}'
                        break
        out.append(line)
    return "".join(out)


def format_includes(clang_format, project, path):
    """clang-format only the #include runs of the file (blank lines inside a run included, and
    any leading blank lines fix_include leaves when it replaces the first include)"""
    lines = path.read_text().splitlines()
    ranges, i = [], 0
    while i < len(lines):
        if not _include_kind(lines[i]):
            i += 1
            continue
        start = end = i
        while i < len(lines) and (_include_kind(lines[i]) or not lines[i].strip()):
            if _include_kind(lines[i]):
                end = i
            i += 1
        ranges.append((start + 1, end + 1))
    if ranges and all(not line.strip() for line in lines[: ranges[0][0] - 1]):
        ranges[0] = (1, ranges[0][1])
    if ranges:
        style = f"--style=file:{project / '.clang-format'}"
        lines_args = [f"--lines={a}:{b}" for a, b in ranges]
        subprocess.run([clang_format, style, *lines_args, "-i", str(path)], check=True)
    return path.read_text()


def _include_kind(line):
    """'<' or '"' for an #include line, else None"""
    m = re.match(r"\s*#\s*include\s*([<\"])", line)
    return m.group(1) if m else None


def _split_iwyu_args(rest):
    """the iwyu options of the command (-Xiwyu <arg> pairs and the driver mode CMake may add),
    and the compile args without output (-o) and source (-c)"""
    iwyu_args, compile_args, i = [], [], 0
    while i < len(rest):
        if rest[i] == "-Xiwyu":
            iwyu_args += rest[i : i + 2]
            i += 2
            continue
        (iwyu_args if rest[i].startswith("--driver-mode=") else compile_args).append(rest[i])
        i += 1
    return iwyu_args, _without_output_and_source(compile_args)


def _without_output_and_source(compile_args):
    compile_args = list(compile_args)
    for opt in ("-o", "-c"):
        if opt in compile_args:
            i = compile_args.index(opt)
            del compile_args[i : i + 2]
    return compile_args


def _project_paths_not_system(compile_args, project, args):
    """-I for PHARE's own include paths, -isystem for the others (see the module docstring)"""
    build = Path(args.build).resolve()
    own = [d / o for d in (project, build) for o in args.only]

    def is_own(path):
        path = Path(path).resolve()
        return path in (project, build) or any(path.is_relative_to(d) for d in own)

    out, i = [], 0
    while i < len(compile_args):
        arg = compile_args[i]
        flag = next((f for f in ("-isystem", "-I") if arg.startswith(f)), None)
        if flag is None:
            out.append(arg)
            i += 1
            continue
        if arg == flag and i + 1 < len(compile_args):
            path, step = compile_args[i + 1], 2
        else:
            path, step = arg[len(flag) :], 1
        out += ["-I" + path] if is_own(path) else ["-isystem", path]
        i += step
    return out


def _flags_by_source(project, args):
    """{source: (working directory, compile args, output)} of the first compile command of each
    checked translation unit in --compile_commands"""
    try:
        entries = json.loads(Path(args.compile_commands).read_text())
    except (OSError, ValueError):
        return {}
    by_source = {}
    for entry in entries:
        source = Path(entry["directory"], entry["file"]).resolve()
        if source in by_source or not _is_checked(source, project, args.only):
            continue
        command = entry.get("arguments") or shlex.split(entry["command"])
        compile_args = _without_output_and_source(command[1:])  # without the compiler
        by_source[source] = (
            entry["directory"],
            _project_paths_not_system(compile_args, project, args),
            _entry_output(entry, args.build, ""),
        )
    return by_source


def _built_sources(args, by_source):
    """by_source without the translation units the default build doesn't compile, as far as
    `ninja -t inputs all` tells, all of by_source without --ninja"""
    if not args.ninja:
        return by_source
    proc = subprocess.run(
        [args.ninja, "-C", args.build, "-t", "inputs", "all"],
        check=False,
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        return by_source
    built = set(proc.stdout.split())
    return {source: v for source, v in by_source.items() if v[2] in built}


def _includers(project, only):
    """{file: files that #include it}, for the files in the --only directories, the include
    resolved next to the including file or from the project root"""
    includers = {}
    for o in only:
        for f in (project / o).rglob("*"):
            if f.suffix not in (".h", ".hpp", ".ipp", ".cpp") or not f.is_file():
                continue
            for name in re.findall(r'^\s*#\s*include\s*[<"]([^>"]+)[>"]', f.read_text(), re.M):
                for candidate in (f.parent / name, project / name):
                    if candidate.is_file():
                        includers.setdefault(candidate.resolve(), set()).add(f.resolve())
                        break
    return includers


def _includer_flags(header, by_source, includers):
    """the flags of the translation unit nearest the header in the include graph that includes
    it, directly or through other headers, preferring one in the header's directory: its target
    has the include paths the header needs (gtest, benchmark, pybind11, test directories)"""
    seen, level = {header}, [header]
    while level:
        found = sorted(f for f in level if f in by_source)
        if found:
            same_dir = [f for f in found if f.parent == header.parent]
            return by_source[(same_dir or found)[0]]
        level = sorted({i for f in level for i in includers.get(f, ()) if i not in seen})
        seen.update(level)
    return None


def _only_root(path, project, only):
    return next((project / o for o in only if path.is_relative_to(project / o)), None)


def _entry_output(entry, build, default=None):
    """the output of a compile_commands.json entry relative to the build directory, as the -o of
    the command line: CMake 4.1 and later write it absolute, 3.31 and 4.0 relative"""
    output = entry.get("output", default)
    if output is not None and os.path.isabs(output):
        output = os.path.relpath(output, os.path.abspath(build))
    return output


def _build_output(output, build):
    """-o relative to the build directory, as _entry_output gives compile_commands.json outputs:
    ninja compiles from the build directory, make from each target's own directory"""
    return os.path.relpath(Path.cwd() / output, os.path.realpath(build))


def _is_first(source, output, args):
    """whether this is the first compile command of the source, any if there is no database"""
    try:
        entries = json.loads(Path(args.compile_commands).read_text())
    except (OSError, ValueError):
        return True
    for entry in entries:
        if Path(entry["directory"], entry["file"]).resolve() == source:
            return _entry_output(entry, args.build, output) == output
    return True


def _is_checked(path, project, only):
    return any(path.is_relative_to(project / o) for o in only)


def _parse_args(argv):
    parser = argparse.ArgumentParser()
    parser.add_argument("--iwyu", required=True)
    parser.add_argument("--fix_include", required=True)
    parser.add_argument("--fix_args", default="")
    parser.add_argument("--clang_format", default="")
    parser.add_argument("--project", required=True)
    parser.add_argument("--build", required=True)
    parser.add_argument("--compile_commands", default="")
    parser.add_argument("--headers_with", default="")
    parser.add_argument("--jobs", type=int, default=0)  # 0: as many as the build, _build_jobs
    parser.add_argument("--ninja", default="")
    parser.add_argument("--only", action="append", required=True)
    return parser.parse_args(argv)


def _write(path, text):
    tmp = path.with_name(path.name + f".{os.getpid()}.tmp")
    tmp.write_text(text)
    os.replace(tmp, path)


def _write_or_remove(path, text):
    """no file rather than an empty one, also removing one left by an earlier run"""
    if text:
        _write(path, text)
    else:
        path.unlink(missing_ok=True)


if __name__ == "__main__":
    sys.exit(main())
