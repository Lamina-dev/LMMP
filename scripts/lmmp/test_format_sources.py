#  Copyright (C) 2027 HJimmyK (Jericho Knox)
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
"""Run with python scripts/lmmp/test_format_sources.py."""

import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import format_sources as fmt
import gen_hard


YEAR = fmt.current_year()
OLD = str(int(YEAR) - 1)
SPAN = OLD + '-' + YEAR


def source(years=OLD, code='int n;'):
    return (fmt.license_header(' *', years) + '\n\n' + code + '\n').encode()


class RepositoryTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.env = {k: v for k, v in os.environ.items() if not k.startswith('GIT_')}
        self.git('init', '-q')
        self.git('config', 'core.autocrlf', 'false')
        self.git('config', 'core.hooksPath', 'disabled-hooks')
        self.file = self.root / 'a.c'

    def git(self, *args):
        return subprocess.check_output(['git', *args], cwd=self.root, env=self.env)

    def commit(self):
        self.git('add', '.')
        self.git('-c', 'user.name=Test', '-c', 'user.email=test@example.invalid',
                 '-c', 'commit.gpgsign=false', 'commit', '-qm', 'fixture')

    def check(self, *args, status=0):
        result = subprocess.run([sys.executable, '-B', fmt.__file__, *args],
                                cwd=self.root, env=self.env, capture_output=True)
        self.assertEqual(result.returncode, status, result.stdout + result.stderr)
        return result.stderr

    def test_new_and_initial_commit(self):
        self.file.write_bytes(source())
        self.check('--check', 'a.c', status=1)
        self.git('add', '.')
        self.check('--staged', status=1)
        self.file.write_bytes(b'int n;\n')
        self.git('add', '.')
        self.check('--staged')
        self.assertEqual(self.git('show', ':a.c'), source(YEAR))

    def test_partial_staging(self):
        self.file.write_bytes(source())
        self.commit()
        self.file.write_bytes(source(OLD, 'int changed;'))
        self.git('add', '.')
        self.file.write_bytes(source(SPAN, 'int changed;'))
        self.check('--check')
        self.assertIn(SPAN.encode(), self.check('--staged', status=1))
        self.git('add', '.')
        self.file.write_bytes(source(OLD, 'int local;'))
        self.check('--staged')
        self.assertEqual(self.git('show', ':a.c'), source(SPAN, 'int changed;'))
        self.assertEqual(self.file.read_bytes(), source(OLD, 'int local;'))

    def test_preflight_reports_all_before_writing(self):
        for name in ('a.c', 'b.c', 'c.c'):
            (self.root / name).write_bytes(source())
        self.commit()
        self.file.write_bytes(source(OLD, 'int n;   '))
        for name in ('b.c', 'c.c'):
            (self.root / name).write_bytes(source(OLD, '// new comment\nint n;'))
        self.git('add', '.')
        index = self.git('ls-files', '-s')
        for args in [('--staged',), ('--license-only',), ('--dry-run',), ()]:
            message = self.check(*args, status=1)
            for name in (b'b.c', b'c.c'):
                self.assertIn(name, message)
        self.assertEqual(index, self.git('ls-files', '-s'))
        self.assertEqual(self.file.read_bytes(), source(OLD, 'int n;   '))

    def test_partial_formatting_preserves_both_versions(self):
        self.file.write_bytes(source())
        self.commit()
        staged = source(SPAN, 'int changed;   ')
        local = source(SPAN, 'int local;')
        self.file.write_bytes(staged)
        self.git('add', '.')
        self.file.write_bytes(local)
        self.assertIn(b'preserve unstaged edits', self.check('--staged', status=1))
        self.assertEqual(self.git('show', ':a.c'), staged)
        self.assertEqual(self.file.read_bytes(), local)

    def test_extend_range_and_preserve_original_owner_year(self):
        first = str(int(YEAR) - 3)
        previous = first + '-' + OLD
        expected = first + '-' + YEAR
        self.file.write_bytes(source(previous))
        self.commit()
        for years in (previous, YEAR, SPAN):
            self.file.write_bytes(source(years, 'int changed;'))
            self.assertIn(expected.encode(), self.check('--check', status=1))
        self.file.write_bytes(source(expected, 'int changed;'))
        self.check('--check')

    def test_staged_formatting_preserves_checkout_endings(self):
        (self.root / '.gitattributes').write_bytes(b'*.c text eol=crlf\n')
        self.file.write_bytes(source(YEAR, 'int n;   ').replace(b'\n', b'\r\n'))
        self.git('add', '.')
        self.check('--staged')
        self.assertEqual(self.git('show', ':a.c'), source(YEAR))
        self.assertEqual(self.file.read_bytes(), source(YEAR).replace(b'\n', b'\r\n'))

    def test_repair_future_year_in_head(self):
        future = str(int(YEAR) + 1)
        self.file.write_bytes(source(OLD + '-' + future))
        other = self.root / 'b.c'
        other.write_bytes(source(future))
        self.commit()
        self.file.write_bytes(source(OLD + '-' + future, 'int changed;'))
        self.git('add', '.')
        self.assertIn(b'future copyright', self.check('--staged', status=1))
        self.file.write_bytes(source(SPAN, 'int changed;'))
        other.write_bytes(source(OLD))
        self.git('add', '.')
        self.check('--staged')
        other.write_bytes(source(SPAN, 'int changed;'))
        self.git('add', '.')
        self.check('--staged')

    def test_macro_alignment(self):
        original = '#define X(a) \\\n    ((a) + 1)'
        self.file.write_bytes(source(OLD, original))
        self.commit()
        self.file.write_bytes(source(OLD, original.replace(' \\', '       \\')))
        self.check()
        self.assertEqual(self.file.read_bytes(), source(OLD, original))

    def test_unsafe_macro_blocks_staging_but_allows_repair(self):
        for code in ('#define V 1\\\n23', '#define T "a\\\nb"',
                     '#define T(x) \\\n   "a \\\nb"', "#define C ' \\\na'"):
            with self.subTest(code=code):
                data = source(YEAR, code)
                self.file.write_bytes(data)
                self.git('add', '.')
                self.assertRaisesRegex(ValueError, 'unsafe macro', fmt.format_text, code, 'a.c')
                message = self.check('--staged', status=1)
                line = data[:data.rindex(b'\\\n')].count(b'\n') + 1
                self.assertIn(f'line {line}: unsafe macro'.encode(), message)
                self.assertEqual(self.file.read_bytes(), data)
                self.assertEqual(self.git('show', ':a.c'), data)
        self.commit()
        self.file.write_bytes(source(YEAR, '#define C 1'))
        self.git('add', '.')
        self.check('--staged')
        comment = '/*\n#define EXAMPLE 1\\\n2\n*/\n'
        self.assertEqual(fmt.format_text(comment, 'a.c'), comment)

    def test_literal_paths_only(self):
        unusual = self.root / 'a[1].c'
        other = self.root / 'a1.c'
        unusual.write_bytes(source(YEAR))
        other.write_bytes(source(OLD))
        self.commit()
        unusual.write_bytes(source(YEAR, 'int changed;   '))
        self.git('--literal-pathspecs', 'add', '--', unusual.name)
        other.write_bytes(source(OLD, 'int local;'))
        self.check('--staged')
        self.assertEqual(self.git('show', ':a1.c'), source(OLD))
        self.assertEqual(self.git('show', ':a[1].c'), source(YEAR, 'int changed;'))

    def test_inline_tabs_are_data(self):
        self.file.write_bytes(source(OLD, 'const char *s = "a    b";'))
        self.commit()
        code = 'const char *s = "a\tb";'
        self.file.write_bytes(source(OLD, code))
        self.git('add', '.')
        self.assertIn(SPAN.encode(), self.check('--staged', status=1))
        self.file.write_bytes(source(SPAN, '\t' + code))
        self.git('add', '.')
        self.assertIn(b'inline tab', self.check('--staged'))
        self.assertEqual(self.git('show', ':a.c'), source(SPAN, '    ' + code))

    def test_notice_boundaries_and_spdx(self):
        for text in ('const char *CopyrightName = "ok";', '/* Copyright settings */',
                     'int n;\n// Copyright (C) 2001 Example'):
            self.assertEqual(fmt.fix_license(text, 'a.c'), fmt.license_header(' *') + '\n\n' + text)
        for spdx in ('LGPL-30-or-later', 'LGPL-3.0.-or-later', 'GPL-3.0-only'):
            text = source().decode().replace('LGPL-3.0-or-later', spdx)
            with self.assertRaises(ValueError):
                fmt.fix_license(text, 'a.c')
        with self.assertRaises(ValueError):
            fmt.fix_license('// Copyright (C) 2001 Example\nint n;', 'a.c')
        text = source(YEAR + '-' + YEAR).decode()
        self.assertEqual(fmt.fix_license(text, 'a.c'), source(YEAR).decode())

    def test_attribution_only_notices_block_staging(self):
        notices = {
            'a.c': b'/* Copyright by Example Authors */\n',
            'b.S': b'// SPDX-FileCopyrightText: 2025 Example Authors\n',
            'c.py': b'# copyright by example authors\n',
        }
        for name, data in notices.items():
            (self.root / name).write_bytes(data)
        self.git('add', '.')
        errors = self.check('--staged', status=1)
        self.assertEqual(errors.count(b'unrecognized license notice'), len(notices))
        for name, data in notices.items():
            self.assertEqual((self.root / name).read_bytes(), data)
            self.assertEqual(self.git('show', ':' + name), data)

    def test_atomic_replacement(self):
        self.file.write_bytes(b'old')
        original = set(self.root.iterdir())
        with patch.object(os, 'replace', side_effect=OSError('write failure')):
            with self.assertRaises(OSError):
                fmt.write_if_changed(self.file, b'new')
        self.assertEqual(set(self.root.iterdir()), original)
        self.assertEqual(self.file.read_bytes(), b'old')

    def test_git_errors_are_not_new_files(self):
        broken = subprocess.CompletedProcess(['git'], 128, stderr=b'permission denied')
        with patch.object(subprocess, 'run', return_value=broken):
            with self.assertRaises(OSError):
                fmt.repo_root(self.root)
            with self.assertRaises(subprocess.CalledProcessError):
                fmt.has_head(self.root)
            broken.stderr = b'fatal: not a git repository'
            with self.assertRaises(OSError):
                fmt.repo_root(self.root)

    def test_mechanical_edits_and_rename(self):
        self.file.write_bytes(source(OLD, '    int n;'))
        self.commit()
        self.git('mv', 'a.c', 'renamed file.c')
        self.check('--staged', '--check')
        path = self.root / 'renamed file.c'
        path.write_bytes(b'\xef\xbb\xbf' + source(OLD, '\tint n;  ').replace(b'\n', b'\r\n'))
        self.check()
        self.assertEqual(path.read_bytes().replace(b'\r\n', b'\n'), source(OLD, '    int n;'))
        path.write_bytes(source(SPAN, '    int n;'))
        self.check('--check')

    def test_invalid_years_and_ownership(self):
        self.file.write_bytes(source())
        self.commit()
        for years in (YEAR, YEAR + '-' + OLD, str(int(YEAR) + 1)):
            self.file.write_bytes(source(years))
            self.check('--check', status=1)
        third_party = source().replace(b'HJimmyK', b'Other')
        self.file.write_bytes(third_party)
        self.check('--license-only', status=1)
        self.assertEqual(self.file.read_bytes(), third_party)

    def test_repair_invalid_historical_notices(self):
        marker = '\n// Generated by test\n.text\n'
        legacy = fmt.license_header('//', OLD).replace('HJimmyK', 'Legacy') + marker
        parts = fmt.split_license(legacy, 'test.S', historical=True)
        self.assertIsNone(parts[1])
        self.assertEqual(parts[2], marker.lstrip('\n'))
        cases = [
            ('a.c', source(YEAR + '-' + OLD)),
            ('b.c', source().replace(b'HJimmyK', b'Legacy')),
            ('c.c', b'/* Copyright (C) unknown */\nint n;\n'),
            ('d.c', source('0000')),
        ]
        for name, data in cases:
            (self.root / name).write_bytes(data)
            with self.assertRaises(ValueError):
                fmt.split_license(data.decode(), name)
        self.commit()
        for name, _ in cases:
            (self.root / name).write_bytes(source(OLD))
        self.git('add', '.')
        self.check('--staged', '--check')
        self.file.write_bytes(source(OLD, 'int changed;'))
        self.git('add', '.')
        self.assertIn(SPAN.encode(), self.check('--staged', status=1))

    def test_new_assembly_uses_current_year(self):
        for arch in ('arm64', 'x64'):
            (self.root / arch).mkdir()
        self.file.write_bytes(source())
        self.commit()
        with patch.dict(os.environ, self.env, clear=True):
            with patch.object(fmt, 'current_year', return_value=OLD):
                gen_hard.generate(self.root)
            self.git('add', 'x64')
            with self.assertRaisesRegex(ValueError, '--update-year'):
                gen_hard.generate(self.root)
            gen_hard.generate(self.root, update_year=True)
            for path in self.root.glob('*/*_hard.S'):
                self.assertEqual(fmt.split_license(path.read_text(encoding='utf-8'), path)[1], YEAR)

    def test_assembly_first_year_fallback(self):
        for arch in ('arm64', 'x64'):
            (self.root / arch).mkdir()
        first = str(int(YEAR) - 2)
        cases = [
            ('x64/mul_hard.S', first, first + '-' + YEAR),
            ('x64/sqr_hard.S', str(int(YEAR) + 1), SPAN),
            ('arm64/mul_hard.S', None, SPAN),
        ]
        for name, years, _ in cases:
            header = fmt.license_header('//', years) if years else ''
            (self.root / name).write_bytes((header + '\n// old body\n').encode())
        self.commit()
        for name, _, _ in cases:
            (self.root / name).write_bytes((fmt.license_header('//', OLD) + '\n// old body\n').encode())
        with patch.dict(os.environ, self.env, clear=True):
            gen_hard.generate(self.root, update_year=True)
        for name, _, expected in cases:
            with self.subTest(name=name):
                text = (self.root / name).read_text(encoding='utf-8')
                self.assertEqual(fmt.split_license(text, name)[1], expected)

    def test_assembly_history(self):
        for arch in ('arm64', 'x64'):
            (self.root / arch).mkdir()
        with patch.dict(os.environ, self.env, clear=True):
            with patch.object(fmt, 'current_year', return_value=OLD):
                gen_hard.generate(self.root)
            self.commit()
            paths = sorted(self.root.glob('*/*_hard.S'))
            original = {p: p.read_bytes() for p in paths}
            with patch.object(os, 'replace', side_effect=AssertionError('unchanged output')):
                gen_hard.generate(self.root)
            real = subprocess.check_output

            def fail_object_read(cmd, **kwargs):
                if cmd[:2] == ['git', 'show']:
                    raise subprocess.CalledProcessError(128, cmd)
                return real(cmd, **kwargs)

            with patch.object(subprocess, 'check_output', side_effect=fail_object_read):
                with self.assertRaises(subprocess.CalledProcessError):
                    gen_hard.generate(self.root, update_year=True)
            self.assertEqual(original, {p: p.read_bytes() for p in paths})
            paths[0].unlink()
            gen_hard.generate(self.root)
            self.assertEqual(original, {p: p.read_bytes() for p in paths})
            target = self.root / 'x64' / 'mul_hard.S'
            modified = gen_hard.gen_x64_mul() + '\n// changed\n'
            with patch.object(gen_hard, 'gen_x64_mul', return_value=modified):
                with self.assertRaisesRegex(ValueError, '--update-year'):
                    gen_hard.generate(self.root)
                self.assertEqual(original, {p: p.read_bytes() for p in paths})
                # 工作树正文已经是新版本，年份仍与 HEAD 一样。
                target.write_bytes((fmt.license_header('//', OLD) + modified).encode())
                self.git('add', 'x64/mul_hard.S')
                with self.assertRaisesRegex(ValueError, '--update-year'):
                    gen_hard.generate(self.root)
                gen_hard.generate(self.root, update_year=True)
                gen_hard.generate(self.root)
            for path in paths:
                if path == target:
                    self.assertIn(SPAN.encode(), path.read_bytes())
                else:
                    self.assertEqual(path.read_bytes(), original[path])


if __name__ == '__main__':
    unittest.main()
