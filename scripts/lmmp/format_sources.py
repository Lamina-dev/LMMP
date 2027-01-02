#!/usr/bin/env python3
#  Copyright (C) 2026-2027 HJimmyK (Jericho Knox)
#
#  This file is part of LMMP.
#
#  LMMP is free software: you can redistribute it and/or modify it
#  under the terms of the GNU Lesser General Public License as
#  published by the Free Software Foundation; either version 3 of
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
"""LMMP source formatter.

Rules applied to every tracked/staged text file:
  1. (C/C++ only) Align the trailing '\\' of multi-line macros: every
     continuation backslash sits in the column right after the longest
     line of the macro, i.e. the longest line keeps exactly one space
     before its '\\'.  Backslashes that live inside comments are never
     touched, and comment-only lines never widen the alignment column.
     The column is counted in characters; a macro whose lines contain
     characters that do not render one column wide (full-width/CJK text,
     zero-width or combining marks) is flagged with a warning, because
     the aligned backslashes may still look off in editors.
     Reject continuations that splice tokens or cross a quoted literal.
  2. Expand indentation tabs to four spaces, except in makefiles.
     Preserve and report inline tabs.
  3. Strip trailing whitespace from every line.
  4. Ensure the file ends with a newline.
  5. Collapse trailing blank lines down to a single blank line (a file
     that ends without blank lines keeps its single final newline).
  6. Strip a leading UTF-8 byte-order mark.  No text source carries a
     BOM: the aggregate mparam.h splices each module's
     arch/<backend>/mparam.h verbatim, so a BOM lands mid-file as a
     stray U+FEFF token and breaks compilation.

  7. Normalize the LMMP license header on source files and scripts.
  8. Check copyright years against HEAD before writing any files.
     For --staged, check the index even for partially staged files.
     Existing years are never advanced automatically.

Line endings are preserved per line (LF or CRLF), the encoding is
round-tripped through utf-8 with surrogate escapes, and binary files
(containing NUL bytes) are skipped.  Files and directories listed in
EXEMPT_PATHS (repository-relative, e.g. 'COPYING') are never touched.

Usage:
  python scripts/lmmp/format_sources.py --license-only # only fix notices
  python scripts/lmmp/format_sources.py --check        # read only, exit 1 on differences
  python scripts/lmmp/format_sources.py                 # format all tracked
                                                        # files
  python scripts/lmmp/format_sources.py FILE [FILE...]  # format given files
  python scripts/lmmp/format_sources.py --staged        # format files staged
                                                        # for commit, re-stage
  python scripts/lmmp/format_sources.py --dry-run ...   # only report what
                                                        # would change
"""

import datetime
import fnmatch
import os
import re
import stat
import subprocess
import sys
import tempfile
import unicodedata

# Rule 1 applies to these extensions only.
MACRO_EXTS = {'.c', '.h', '.cpp', '.hpp', '.cc', '.cxx', '.hh', '.inl'}

# Tabs are part of the syntax in makefiles; leave them alone.
TAB_EXEMPT_NAMES = {'makefile', 'gnumakefile'}
TAB_EXEMPT_EXTS = {'.mk'}

# Bypass list: repository-relative files or directories (always written
# with forward slashes) that are never formatted.  A directory pattern
# covers everything inside it, and glob patterns ('*.md', 'dist/*') work
# as well.  Paths are matched relative to the repository root, e.g.
# 'COPYING', 'doc/', 'test/fixtures'.
EXEMPT_PATHS = {
    'COPYING',
    'COPYING.LESSER',
}

MAX_FILE_SIZE = 16 * 1024 * 1024


def is_macro_file(path):
    return os.path.splitext(path)[1].lower() in MACRO_EXTS


# 与 include/lmmp/lmmp.h 一致，汇编生成器也使用这份正文。
LICENSE_TEXT = """\
Copyright (C) {years} HJimmyK (Jericho Knox)

This file is part of LMMP.

LMMP is free software: you can redistribute it and/or modify it
under the terms of the GNU Lesser General Public License as
published by the Free Software Foundation; either version 3 of
the License, or (at your option) any later version.

This library is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU Lesser General Public License for more details.

You should have received a copy of the GNU Lesser General Public
License along with this library.  If not, see
<https://www.gnu.org/licenses/>.

SPDX-License-Identifier: LGPL-3.0-or-later"""


YEAR_LINE = re.compile(r'copyright \(c\) ([0-9]{4}(?:-[0-9]{4})?) '
                       r'hjimmyk \(jericho knox\)', re.I)


def current_year():
    return str(datetime.date.today().year)


def license_header(prefix, years=None):
    """Render the project notice without a trailing newline."""
    lines = [prefix + ('  ' + line if line else '')
             for line in LICENSE_TEXT.format(years=years or current_year()).splitlines()]
    if prefix == ' *':
        lines = ['/**'] + lines + [' */']
    return '\n'.join(lines)


def license_prefix(path):
    name = os.path.basename(path)
    if is_macro_file(path):
        return ' *'
    if name.endswith('.S'):
        return '//'
    if name.endswith(('.py', '.cmake', '.sh')) or name in (
            'CMakeLists.txt', 'lmmp_config', 'pre-commit'):
        return '#'
    if name == 'lmmp_config.cmd':
        return 'rem'


NOTICE_MARKER = re.compile(
    r'\bcopyright\b(?=\s*(?:\(c\)|©|:|\d{4}|by\b|(?-i:[A-Z])))|©|'
    r'\bspdx-(?:license-identifier|filecopyrighttext)\b|\ball rights reserved\b', re.I)


def leading_comments(body, prefix):
    """Stop before source code, including preprocessor directives."""
    marker = '//' if prefix == ' *' else prefix
    block = False
    for line in body.splitlines(keepends=True):
        part = line.lstrip()
        if not block and part.startswith('/*'):
            block = True
        if block:
            comment, end, rest = line.partition('*/')
            yield comment + end if rest.strip() else line
            if end:
                block = False
                if rest.strip():
                    break
        elif not part or part.lower().startswith(marker):
            yield line
        else:
            break


def strip_historical_notice(body, notice, prefix):
    """只剥离开头能确定边界的旧声明，保留后续正文和生成器标记。"""
    if body.lstrip().startswith('/*'):
        block, end, rest = body.partition('*/')
        if end and NOTICE_MARKER.search(block):
            return rest.lstrip('\r\n')
        return body
    marker = '//' if prefix == ' *' else prefix
    for i, line in enumerate(notice):
        if not line.lstrip().lower().startswith(marker):
            break
        if 'spdx-license-identifier:' in line.lower():
            return body[len(''.join(notice[:i + 1])):]
    # 无 SPDX 结束标志时，只移除明确的单行版权声明。
    if notice and re.match(r'^\s*' + re.escape(marker) + r'\s*copyright\b', notice[0], re.I):
        return body[len(notice[0]):]
    return body


def split_license(text, path, *, historical=False):
    """Return preamble, verified LMMP years (or None), body and line ending."""
    prefix = license_prefix(path)
    eol = '\r\n' if text.partition('\n')[0].endswith('\r') else '\n'
    lines = text.lstrip('\ufeff').splitlines(keepends=True)
    start = 0
    if lines and (lines[0].startswith('#!') or
                  (prefix == 'rem' and lines[0].strip().lower() == '@echo off')):
        start = 1
    if str(path).endswith('.py') and start < len(lines) and re.match(
            r'^\s*#.*?coding[:=]', lines[start]):
        start += 1
    lead = ''.join(lines[:start])
    if lead and not lead.endswith('\n'):
        lead += eol
    body = ''.join(lines[start:]).lstrip('\r\n')
    # 只替换已识别的项目许可头。保留生成器标记和紧随其后的文件注释。
    notice = list(leading_comments(body, prefix))
    for i, line in enumerate(notice):
        if 'spdx-license-identifier:' not in line.lower():
            continue
        if line.lstrip()[len(prefix.strip()):].strip() != LICENSE_TEXT.splitlines()[-1]:
            break
        end = i + 1
        if prefix == ' *':
            if end >= len(notice) or notice[end].strip() != '*/':
                break
            end += 1
        current = ''.join(notice[:end])
        if notice[0].strip() not in ('/**', '/*') and prefix == ' *':
            break
        content = notice[1:i + 1] if prefix == ' *' else notice[:i + 1]
        if not all(l.lstrip().startswith(prefix.strip()) for l in content):
            break
        actual = ' '.join(l.lstrip()[len(prefix.strip()):].strip() for l in content)
        match = YEAR_LINE.match(actual)
        if not match:
            break
        years = match.group(1)
        if re.sub(r'[\s,;.]+', '', actual).lower() != re.sub(
                r'[\s,;.]+', '', LICENSE_TEXT.format(years=years)).lower():
            break
        first, last = years[:4], years[-4:]
        if first == '0000' or first > last or (not historical and last > current_year()):
            if historical:
                return lead, None, body[len(current):], eol
            raise ValueError('invalid or future copyright years: ' + years)
        # HEAD 中错误的未来年份不能成为修复时的下限，只保留可信的首次年份。
        if historical and last > current_year():
            years = first if first <= current_year() else None
        elif first == last:
            years = first
        return lead, years, body[len(current):], eol
    if NOTICE_MARKER.search(''.join(notice)):
        if historical:
            return lead, None, strip_historical_notice(body, notice, prefix), eol
        raise ValueError('unrecognized license notice, review manually')
    return lead, None, body, eol


def normalized_source(parts, path):
    lead, _, body, _ = parts
    text = (lead + body.lstrip('\r\n')).replace('\r\n', '\n').replace('\r', '\n')
    # 比较时保留不安全的拼接，当前版本用完整文件检查以报告实际行号。
    return format_text(text, path, comparing=True).rstrip('\n')


def required_years(previous, parts, path):
    """Keep the first year and require the current year for substantive edits."""
    if previous is None:
        return current_year()
    old = previous[1]
    if normalized_source(previous, path) == normalized_source(parts, path):
        return old
    # 没有可信的历史年份时，允许在修复许可头时补回真实的首次年份。
    first = (old or parts[1] or current_year())[:4]
    if first == current_year():
        return current_year()
    return first + '-' + current_year()


class CopyrightYearError(ValueError):
    """A valid notice needs manual review before formatting or staging."""


def fix_license(text, path, previous=None, changed=False):
    """Check years before normalizing. Never silently advance existing years."""
    if not license_prefix(path):
        return text
    parts = split_license(text, path)
    lead, years, body, eol = parts
    old = previous[1] if previous else None
    if changed:
        expected = required_years(previous, parts, path)
        actual = years or old
        if actual and expected and (actual[:4] != expected[:4] or
                                    actual[-4:] < expected[-4:]):
            if old and actual[:4] != old[:4] and actual[-4:] > old[-4:]:
                expected = old[:4] + '-' + actual[-4:]
            raise CopyrightYearError('copyright year mismatch: found {}, expected {} '
                                     '(update the notice before staging)'.format(actual, expected))
    header = license_header(license_prefix(path), years or old).replace('\n', eol)
    return lead + header + eol + ('' if years else eol) + body


def is_tab_exempt(path):
    name = os.path.basename(path).lower()
    return (name in TAB_EXEMPT_NAMES
            or os.path.splitext(name)[1] in TAB_EXEMPT_EXTS)


def is_exempt_path(path, root=None):
    """True when ``path`` is bypassed by EXEMPT_PATHS.

    ``path`` is matched as a repository-relative, forward-slash path when
    ``root`` is given and the path lives under it; otherwise as given.
    Entries without glob characters match a file exactly or a directory
    and everything below it; glob entries use fnmatch semantics.
    """
    rel = path
    if root:
        try:
            rel = os.path.relpath(path, root)
        except ValueError:  # different drive (Windows)
            rel = path
    rel = rel.replace(os.sep, '/')
    while rel.startswith('./'):
        rel = rel[2:]
    for pattern in EXEMPT_PATHS:
        pattern = pattern.strip('/')
        if fnmatch.fnmatchcase(rel, pattern):
            return True
        if (not any(c in pattern for c in '*?[')
                and (rel == pattern or rel.startswith(pattern + '/'))):
            return True
    return False


def scan_line(line, in_block):
    """Classify each character of ``line`` as code or comment.

    Returns ``(code, in_block)`` where ``code`` is a bytearray of the same
    length as ``line`` (1 = character outside comments) and ``in_block``
    tells whether a /* ... */ comment is still open at the end of the line.
    A trailing backslash inside a quoted literal is marked with 2.
    Line comments and string/char literals are tracked so that comment
    markers inside strings are not misread as comments.
    """
    n = len(line)
    code = bytearray(n)
    i = 0
    while i < n:
        if in_block:
            if line.startswith('*/', i):
                in_block = False
                i += 2
            else:
                i += 1
            continue
        c = line[i]
        if c == '/' and line.startswith('//', i):
            break  # rest of the line is a comment
        if c == '/' and line.startswith('/*', i):
            in_block = True
            i += 2
            continue
        if c in ('"', "'"):
            quote = c
            code[i] = 1
            i += 1
            while i < n:
                if line[i] == '\\' and i + 1 < n:
                    code[i] = code[i + 1] = 2
                    i += 2
                else:
                    code[i] = 2
                    if line[i] == quote:
                        i += 1
                        break
                    i += 1
            continue
        code[i] = 1
        i += 1
    return code, in_block


def char_columns(ch):
    """Approximate the on-screen width of ``ch`` in a monospace editor.

    Returns 0 for control/format characters (zero-width spaces, BOM, ...)
    and combining marks, 2 for East-Asian wide/fullwidth characters and 1
    otherwise.  Backslash alignment counts characters, so any character
    whose width is not 1 can make an aligned column look misaligned.
    """
    if unicodedata.category(ch)[0] == 'C' or unicodedata.combining(ch):
        return 0
    if unicodedata.east_asian_width(ch) in ('W', 'F'):
        return 2
    return 1


def split_lines(text):
    """Split into (content, eol) pairs, keeping each line's own ending.

    Returns ``(lines, tail)``; ``tail`` is the unterminated trailing chunk
    ('' when the file already ends with a newline).
    """
    parts = text.split('\n')
    tail = parts.pop()
    lines = []
    for part in parts:
        if part.endswith('\r'):
            lines.append((part[:-1], '\r\n'))
        else:
            lines.append((part, '\n'))
    return lines, tail


def align_macro_backslashes(lines, *, comparing=False):
    """Rule 1: align continuation backslashes of multi-line macros.

    ``lines`` is a list of already tab-expanded, right-stripped contents.
    A macro run starts at a preprocessor directive ('#' first) that either
    splices (ends with '\\') or leaves a block comment open, and continues
    while lines splice or sit inside an unclosed block comment.  Only
    backslashes outside comments are realigned.

    Returns ``(lines, warnings)``; each warning is ``(line_number, text)``
    flagging macro runs whose aligned lines contain characters that do
    not render one column wide.
    """
    n = len(lines)
    # Comment classification for the whole file first: block comments may
    # open in one macro line and close several lines later.
    masks = []
    block_open = []
    in_block = False
    for content in lines:
        mask, in_block = scan_line(content, in_block)
        masks.append(mask)
        block_open.append(in_block)

    out = list(lines)
    warnings = []
    i = 0
    while i < n:
        stripped = lines[i].lstrip()
        starts_directive = stripped.startswith('#') and masks[i][len(lines[i]) - len(stripped)] == 1
        continues = lines[i].endswith('\\') or block_open[i]
        if starts_directive and continues:
            j = i
            while j < n and (lines[j].endswith('\\') or block_open[j]):
                j += 1
            members = range(i, j)
        elif lines[i].endswith('\\'):
            # A spliced run that does not start with '#': leave it alone.
            j = i + 1
            while j < n and lines[j].endswith('\\'):
                j += 1
            i = j
            continue
        else:
            i += 1
            continue
        # Lines whose trailing backslash is code get realigned; the others
        # (backslash inside a comment) stay as they are and do not count
        # towards the alignment column.
        contents = {}
        for k in members:
            if not lines[k].endswith('\\') or not masks[k][-1]:
                continue
            before = lines[k][:-1]
            if masks[k][-1] == 2 or not before.endswith((' ', '\t')):
                if comparing:
                    continue  # 允许提交修复历史宏的改动。
                raise ValueError('line {}: unsafe macro continuation: split literals into '
                                 'adjacent strings and separate tokens from the backslash '
                                 'with whitespace'.format(k + 1))
            contents[k] = before.rstrip()
        if contents:
            odd = {k: [ch for ch in c if char_columns(ch) != 1]
                   for k, c in contents.items()}
            odd = {k: bad for k, bad in odd.items() if bad}
            if odd:
                first = min(odd)
                sample = odd[first][0]
                warnings.append((
                    first + 1,
                    '{} character(s) that do not render one column wide '
                    '(first: {!r} U+{:04X}) in macro spanning lines '
                    '{}-{}; backslashes are aligned by character count, '
                    'so the column may look misaligned in editors'.format(
                        sum(len(bad) for bad in odd.values()),
                        sample, ord(sample), i + 1, j)))
            width = max(len(c) for c in contents.values())
            for k, c in contents.items():
                out[k] = c + ' ' * (width - len(c) + 1) + '\\'
        i = j
    return out, warnings


def format_text(text, path, warnings_out=None, *, comparing=False):
    """Apply rules 2-6 (and rule 1 for C/C++ files) to ``text``.

    Macro alignment warnings, if any, are appended to ``warnings_out``
    as ``(line_number, text)`` pairs.
    """
    # Rule 6: strip a leading BOM and never write one back.
    if text.startswith('\ufeff'):
        text = text[1:]

    expand_tabs = not is_tab_exempt(path)
    lines, tail = split_lines(text)

    def clean(content, number):
        if expand_tabs and '\t' in content:
            # 续行开头的 Tab 也可能属于跨行字符串。
            continued = number > 1 and lines[number - 2][0].endswith('\\')
            body = content if continued else content.lstrip(' \t')
            indent = content[:len(content) - len(body)]
            content = indent.replace('\t', '    ') + body
            if '\t' in body.rstrip() and warnings_out is not None:
                warnings_out.append((number, 'inline tab preserved; check whether it is intentional'))
        return content.rstrip()

    lines = [(clean(content, i), eol) for i, (content, eol) in enumerate(lines, 1)]

    # Rule 4: terminate a trailing partial line (if it is more than just
    # whitespace) with the file's dominant line ending.
    if tail:
        tail = clean(tail, len(lines) + 1)
        if tail:
            eol = lines[-1][1] if lines else '\n'
            lines.append((tail, eol))

    # Rule 5: at most one trailing blank line.
    while len(lines) > 1 and lines[-1][0] == '' and lines[-2][0] == '':
        lines.pop()

    if is_macro_file(path):
        contents, macro_warnings = align_macro_backslashes(
            [c for c, _ in lines], comparing=comparing)
        if warnings_out is not None:
            warnings_out.extend(macro_warnings)
        lines = [(c, eol) for c, (_c, eol) in zip(contents, lines)]

    return ''.join(content + eol for content, eol in lines)


def plan_file(path, license_only, staged_path, changes, rel, root):
    """Return replacement bytes, or None. Do not write during preflight."""
    if staged_path is not None:
        data = subprocess.check_output(['git', 'show', ':' + staged_path])
    else:
        with open(path, 'rb') as f:
            data = f.read()
    if b'\x00' in data or len(data) > MAX_FILE_SIZE:
        return None  # binary or oversized: leave untouched
    old = data.decode('utf-8', errors='surrogateescape')
    warnings = []
    previous = None
    if rel in changes and changes[rel] and license_prefix(path):
        source = changes[rel]
        before = git_output(['git', '-C', root, 'show', 'HEAD:' + source])
        if license_prefix(source):
            previous = split_license(before, source, historical=True)
    new = old
    if not license_only:
        new = format_text(old, path, warnings)
    elif staged_path is not None and is_macro_file(path):
        format_text(old, path)  # 暂存检查始终拒绝危险续行。
    new = fix_license(new, path, previous, rel in changes)
    for line_no, message in warnings:
        print('warning: {}:{}: {}'.format(path, line_no, message),
              file=sys.stderr)
    if new != old:
        return new.encode('utf-8', errors='surrogateescape')


def git_output(args):
    out = subprocess.run(args, capture_output=True, check=True)
    return out.stdout.decode('utf-8', errors='surrogateescape')


def repo_root(directory='.'):
    """Only a missing Git executable or a non-repository permits local fallback."""
    try:
        result = subprocess.run(['git', '-C', directory, 'rev-parse', '--show-toplevel'],
                                env=dict(os.environ, LC_ALL='C'), capture_output=True)
    except FileNotFoundError:
        return None
    if result.returncode and b'not a git repository' in result.stderr:
        # 损坏的仓库仍可能留有 .git，不得按无版本信息的源码包处理。
        parent = os.path.abspath(directory)
        while not os.path.lexists(os.path.join(parent, '.git')):
            if os.path.dirname(parent) == parent:
                if not os.environ.get('GIT_DIR'):
                    return None
                break
            parent = os.path.dirname(parent)
    if result.returncode:
        raise OSError(result.stderr.decode(errors='replace').strip())
    return os.fsdecode(result.stdout).rstrip('\r\n')


def has_head(root):
    """A symbolic HEAD pointing to an absent branch is an initial commit."""
    git = ['git', '-C', root]
    result = subprocess.run(git + ['rev-parse', '--verify', '--quiet', 'HEAD'],
                            stdout=subprocess.DEVNULL)
    if result.returncode != 1:
        result.check_returncode()
        return True
    branch = git_output(git + ['symbolic-ref', 'HEAD']).strip()
    ref = subprocess.run(git + ['show-ref', '--verify', '--quiet', branch])
    if ref.returncode == 1:
        return False
    ref.check_returncode()
    raise OSError('cannot resolve HEAD for ' + branch)


def write_if_changed(path, data):
    """Replace one file atomically, preserving its mode and skipping identical data."""
    if os.path.islink(path):
        raise OSError('refusing to replace symlink: ' + str(path))
    if os.path.exists(path):
        with open(path, 'rb') as f:
            if f.read() == data:
                return
        mode = stat.S_IMODE(os.stat(path).st_mode)
    else:
        mode = 0o644
    tmp = tempfile.NamedTemporaryFile(dir=os.path.dirname(os.path.abspath(path)), delete=False)
    try:
        with tmp:
            tmp.write(data)
        os.chmod(tmp.name, mode)
        os.replace(tmp.name, path)
    finally:
        if os.path.exists(tmp.name):
            os.unlink(tmp.name)


def changed_sources(root, staged):
    """Map new paths to HEAD paths, with None for additions and copies."""
    git = ['git', '-C', root]
    if not has_head(root):
        # 首次提交没有 HEAD。
        return dict.fromkeys(filter(None, git_output(git + ['ls-files', '-z']).split('\0')))
    cmd = git + ['diff', '--name-status', '--find-renames', '--diff-filter=ACMR', '-z']
    if staged:
        cmd.append('--cached')
    fields = iter(git_output(cmd + ['HEAD', '--']).split('\0'))
    changes = {}
    for status in fields:
        if status:
            source = next(fields)
            target = next(fields) if status[0] in 'RC' else source
            changes[target] = None if status[0] in 'AC' else source
    return changes


def main(argv):
    args = [a for a in argv if a not in ('--staged', '--dry-run', '--license-only', '--check')]
    staged = '--staged' in argv
    check = '--check' in argv
    dry_run = check or '--dry-run' in argv
    license_only = '--license-only' in argv
    failed = False
    if staged and args:
        print('error: --staged cannot be combined with file arguments',
              file=sys.stderr)
        return 2
    try:
        root = repo_root()
        changes = changed_sources(root, staged) if root else {}
        if staged or not args:
            if root is None:
                raise OSError('git rev-parse failed')
            os.chdir(root)
            paths = changes if staged else git_output(['git', 'ls-files', '-z']).split('\0')
            files = [os.path.abspath(p) for p in paths if p]
        else:
            files = args
            # 显式指定但尚未 git add 的文件也按新增处理。
            if root:
                tracked = set(git_output(['git', '-C', root, 'ls-files', '-z']).split('\0'))
                for path in files:
                    rel = os.path.relpath(path, root).replace(os.sep, '/')
                    if not rel.startswith('../') and rel not in tracked:
                        changes[rel] = None
    except (subprocess.CalledProcessError, OSError) as e:
        print('error: cannot inspect repository ({})'.format(e), file=sys.stderr)
        return 2

    # 部分暂存的文件只检查索引内容，避免重新暂存时带入工作树的其他改动。
    partial = set()
    if staged:
        partial = set(git_output(['git', 'diff', '--name-only', '-z']).split('\0'))
    changed = {}
    for path in files:
        if is_exempt_path(path, root):
            continue
        if os.path.islink(path) or (not staged and not args and not os.path.exists(path)):
            continue  # tracked file deleted locally
        try:
            rel = os.path.relpath(path, root).replace(os.sep, '/') if root else None
            data = plan_file(path, license_only, rel if staged else None, changes, rel, root)
            if data is not None:
                if staged and not dry_run:
                    if rel in partial:
                        raise ValueError('staged version needs formatting, preserve unstaged edits '
                                         'and stage the fix separately')
                    # 索引决定是否需要格式化，写回用工作树的逐行换行符。
                    checkout = plan_file(path, license_only, None, changes, rel, root)
                    if checkout is None or checkout.replace(b'\r\n', b'\n') != data.replace(b'\r\n', b'\n'):
                        raise ValueError('checkout differs from index after formatting; stage the fix separately')
                    data = checkout
                changed[path] = data
        except CopyrightYearError as e:
            print('warning: {}: {}'.format(path, e), file=sys.stderr)
            failed = True
        except (OSError, ValueError, subprocess.CalledProcessError) as e:
            print('error: {}: {}'.format(path, e), file=sys.stderr)
            failed = True
    if failed:
        print('error: checks failed; no files formatted or staged', file=sys.stderr)
        return 1
    verb = 'would format' if dry_run else 'formatted'
    for p, data in changed.items():
        if not dry_run:
            try:
                write_if_changed(p, data)
            except OSError as exc:
                print('error: {}: {}'.format(p, exc), file=sys.stderr)
                return 1
        print('{}: {}'.format(verb, p))
    print('{} {} file(s)'.format(verb, len(changed)))

    if changed and check:
        return 1
    if changed and staged and not dry_run:
        subprocess.run(['git', '--literal-pathspecs', 'add', '--'] +
                       [os.path.relpath(p, root) for p in changed],
                       check=True)
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
