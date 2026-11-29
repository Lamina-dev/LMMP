#!/usr/bin/env python3
#  Copyright (C) 2026 HJimmyK (Jericho Knox)
#
#  This file is part of LMMP.
#
#  LMMP is free software: you can redistribute it and/or modify it
#  under the terms of the GNU Lesser General Public License as
#  published by the Free Software Foundation, either version 3 of
#  the License, or (at your option) any later version.
#
#  This library is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU Lesser General Public License for more details.
#
#  You should have received a copy of the GNU Lesser General Public
#  License along with this library.  If not, see
#  <https://www.gnu.org/licenses/>.
#
#  SPDX-License-Identifier: LGPL-3.0-or-later
"""Check style and complexity rules for tune programs.

The checker treats a program as migrated when it includes tune/runner.h and calls
lmmp_tune_main. Migrated programs are checked strictly. Unmigrated programs are
reported so the migration count is visible, and --require-migrated turns any
remaining unmigrated program into an error.
"""

import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
PROGRAM_GLOBS = ("src/lmmp/*/tune/*.c",)
REQUIRED_MODEL_LINES = (
    "Tune target:",
    "Dispatch:",
    "Forced paths:",
    "Equivalence:",
    "Scoring:",
    "Oracle:",
)
DIRECT_STDOUT = re.compile(r"\b(?:printf|puts|putchar)\s*\(|\bfprintf\s*\(\s*stdout\b")
FILE_WRITE = re.compile(r"\b(?:fopen|freopen|fwrite)\s*\(")
MAIN = re.compile(r"^int\s+main\s*\(", re.MULTILINE)
FUNCTION_START = re.compile(
    r"^(?:static\s+)?(?:inline\s+)?(?:void|bool|int|double|mp_size_t|mp_limb_t|row_status)\s+\w+\s*\(",
    re.MULTILINE,
)


def function_span(lines, start):
    depth = 0
    in_body = False
    for index in range(start, len(lines)):
        line = lines[index]
        if not in_body:
            signature, brace, _ = line.partition("{")
            if signature.rstrip().endswith(";"):
                return 0
            if not brace:
                continue
            in_body = True
        depth += line.count("{") - line.count("}")
        if depth == 0:
            return index - start + 1
    return len(lines) - start


def oversized_functions(text, lines):
    findings = []
    for match in FUNCTION_START.finditer(text):
        start = text[: match.start()].count("\n")
        signature = lines[start].strip()
        size = function_span(lines, start)
        if size > 120:
            findings.append((signature, size, "error"))
        elif size > 80:
            findings.append((signature, size, "warning"))
    return findings


def check_program(path, require_migrated):
    text = path.read_text(encoding="utf-8", errors="surrogateescape")
    lines = text.splitlines()
    rel = path.relative_to(ROOT).as_posix()
    errors = []
    warnings = []
    migrated = '#include "tune/runner.h"' in text and "lmmp_tune_main(" in text

    if FILE_WRITE.search(text):
        errors.append("tune programs must not write files directly; use --verbose and lmmp_tune_verbosef")
    if not migrated:
        if require_migrated:
            errors.append("program does not use tune/runner.h and lmmp_tune_main")
        else:
            warnings.append("not migrated to the common runner")
        return rel, migrated, errors, warnings

    if DIRECT_STDOUT.search(text):
        errors.append("migrated programs must not write stdout directly; use the common report API")
    if "print_info" in text or "print_current" in text:
        errors.append("metadata must come from lmmp_tune_run_spec; remove local print_info/print_current")
    if "lmmp_tune_run_spec" not in text or "lmmp_tune_app" not in text:
        errors.append("migrated program must describe itself with lmmp_tune_run_spec and lmmp_tune_app")
    for marker in REQUIRED_MODEL_LINES:
        if marker not in text:
            errors.append(f"missing model block line: {marker}")

    match = MAIN.search(text)
    if match is None:
        errors.append("migrated tune file has no main")
    else:
        start = text[: match.start()].count("\n")
        span = function_span(lines, start)
        if span > 40:
            errors.append(f"main is {span} lines; hard limit is 40")
    for signature, size, level in oversized_functions(text, lines):
        message = f"{signature} is {size} lines"
        if level == "error":
            errors.append(message + "; hard limit is 120")
        else:
            warnings.append(message + "; consider splitting")
    return rel, migrated, errors, warnings


def main(argv):
    require_migrated = "--require-migrated" in argv[1:]
    paths = []
    for pattern in PROGRAM_GLOBS:
        paths.extend(ROOT.glob(pattern))
    paths = sorted(set(paths))
    if not paths:
        print("no tune programs found", file=sys.stderr)
        return 1

    errors = 0
    warnings = 0
    migrated_count = 0
    for path in paths:
        rel, migrated, file_errors, file_warnings = check_program(path, require_migrated)
        migrated_count += int(migrated)
        for message in file_errors:
            print(f"ERROR {rel}: {message}", file=sys.stderr)
        for message in file_warnings:
            print(f"WARN  {rel}: {message}", file=sys.stderr)
        errors += len(file_errors)
        warnings += len(file_warnings)

    print(f"tune style: migrated {migrated_count}/{len(paths)}, errors={errors}, warnings={warnings}")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
