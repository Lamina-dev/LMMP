#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#  Copyright (C) 2026 HJimmyK (Jericho Knox)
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
"""
gen_log2_exp2.py -- LMMP log2/exp2 定点常量表生成器

生成 src/lmmp/numth/log2_exp2.c 的全部常量表（纯整数运算，无外部依赖）：

  lg2_LR32[32]        L = floor(log2(1+i/32)*2^128),
                      R = (i==0 ? 2^128-1 : round(2^133/(32+i)))
  xp2_T16[16][2]      round((2^(k/16)-1)*2^128), k=0..15
  xp2_T8[8][2]        round((2^(m/128)-1)*2^128), m=0..7
  lg2_c9_64[9]        平移 Chebyshev D=9  on [0, 1/32], 半尺度 2^63, |p_m|
  lg2_c18_hi[14][2]   平移 Chebyshev D=18 on [0, 1/32], 半尺度 2^127, |p_m| (m=1..14)
  lg2_c18_lo[4]       平移 Chebyshev D=18 on [0, 1/32], 半尺度 2^63,  |p_m| (m=15..18)
  xp2_c6_64[6]        平移 Chebyshev D=6  on [0, 2^-7], 满尺度 2^64,  p_m
  xp2_c11_hi[7][2]    平移 Chebyshev D=11 on [0, 2^-7], 满尺度 2^128, p_m (m=1..7)
  xp2_c11_lo[4]       平移 Chebyshev D=11 on [0, 2^-7], 缩放尺度 2^83, p_m (m=8..11)

用法:
  python scripts/lmmp/gen_log2_exp2.py            # 校验 .c 内表与再生成一致
  python scripts/lmmp/gen_log2_exp2.py --emit     # 打印全部表（C 源码形态）
"""

import math
import re
import sys
from fractions import Fraction
from pathlib import Path

PREC = 768
GUARD = 64
MASK64 = (1 << 64) - 1
MASK128 = (1 << 128) - 1
SRC = Path(__file__).resolve().parents[2] / "src/lmmp/numth/log2_exp2.c"


def _atanh_shiftadd(num, den, prec):
    total = 0
    m = 0
    while True:
        k = 2 * m + 1
        term = num ** k * (1 << prec) // (k * den ** k)
        if term == 0 and m > 4:
            break
        total += term
        m += 1
    return 2 * total


def _expm1_shiftadd(z_num, z_den, out_bits):
    total = 0
    m = 1
    fact = 1
    while True:
        fact *= m
        term = z_num ** m * (1 << (out_bits + GUARD)) // (fact * z_den ** m)
        if term == 0 and m > 4:
            break
        total += term
        m += 1
    return total >> GUARD


LN2_FP = _atanh_shiftadd(1, 3, PREC)
LN2_FRAC = Fraction(LN2_FP, 1 << PREC)


def log2_1px_floor(p, q, out_bits):
    if p == 0:
        return 0
    ln_fp = _atanh_shiftadd(p, 2 * q + p, PREC)
    return ln_fp * (1 << out_bits) // LN2_FP


def exp2m1_round(a, b, out_bits):
    if a == 0:
        return 0
    raw = _expm1_shiftadd(a * LN2_FP, b * (1 << PREC), out_bits + GUARD)
    return (raw + (1 << (GUARD - 1))) >> GUARD


def cheb_T_poly(n):
    if n == 0:
        return [1]
    if n == 1:
        return [0, 1]
    p0, p1 = [1], [0, 1]
    for _ in range(2, n + 1):
        p2 = [0] * (len(p1) + 1)
        for i, c in enumerate(p1):
            p2[i + 1] += 2 * c
        for i, c in enumerate(p0):
            p2[i] -= c
        p0, p1 = p1, p2
    return p1


def cheb_trunc_0_to_h(taylor_c, h_frac, D, M_max=52):
    hh = h_frac / 2
    b = [Fraction(0)] * (M_max + 1)
    for m in range(1, M_max + 1):
        val = taylor_c[m] * (hh ** m)
        for k in range(m + 1):
            b[k] += val * math.comb(m, k)
    C = [Fraction(0)] * (M_max + 1)
    C[0] += b[0]
    for k in range(1, M_max + 1):
        scale = Fraction(1, 1 << (k - 1))
        for j in range(k // 2 + 1):
            n = k - 2 * j
            term = b[k] * scale * math.comb(k, j)
            if n == 0:
                term /= 2
            C[n] += term
    d = [Fraction(0)] * (D + 1)
    for n in range(D + 1):
        Tn = cheb_T_poly(n)
        for k, coeff in enumerate(Tn):
            if coeff != 0:
                d[k] += C[n] * coeff
    p = [Fraction(0)] * (D + 1)
    inv_hh = Fraction(1, 1) / hh
    for k in range(D + 1):
        for m in range(k + 1):
            p[m] += d[k] * math.comb(k, m) * ((-1) ** (k - m)) * (inv_hh ** m)
    return p


def round_frac_scaled(frac, shift):
    v = abs(frac) * (1 << shift)
    n, d = v.numerator, v.denominator
    return (n + d // 2) // d


# ---- 表值计算 ----
LOG2_TAYLOR = [Fraction(0)] + [Fraction((-1) ** (m - 1), m) / LN2_FRAC for m in range(1, 56)]
EXP2_TAYLOR = [Fraction(0)] + [(LN2_FRAC ** m) / math.factorial(m) for m in range(1, 44)]

LR32 = [
    (log2_1px_floor(i, 32, 128), MASK128 if i == 0 else ((1 << 133) + (32 + i) // 2) // (32 + i))
    for i in range(32)
]
T16 = [exp2m1_round(k, 16, 128) for k in range(16)]
T8 = [exp2m1_round(m, 128, 128) for m in range(8)]

_P_LG9 = cheb_trunc_0_to_h(LOG2_TAYLOR, Fraction(1, 32), 9, M_max=48)
_P_LG18 = cheb_trunc_0_to_h(LOG2_TAYLOR, Fraction(1, 32), 18, M_max=52)
_P_XP6 = cheb_trunc_0_to_h(EXP2_TAYLOR, Fraction(1, 128), 6, M_max=36)
_P_XP11 = cheb_trunc_0_to_h(EXP2_TAYLOR, Fraction(1, 128), 11, M_max=40)

LG2_C9_64 = [round_frac_scaled(_P_LG9[m], 63) for m in range(1, 10)]
LG2_C18_HI = [round_frac_scaled(_P_LG18[m], 127) for m in range(1, 15)]
LG2_C18_LO = [round_frac_scaled(_P_LG18[m], 63) for m in range(15, 19)]
XP2_C6_64 = [round_frac_scaled(_P_XP6[m], 64) for m in range(1, 7)]
XP2_C11_HI = [round_frac_scaled(_P_XP11[m], 128) for m in range(1, 8)]
XP2_C11_LO = [round_frac_scaled(_P_XP11[m], 83) for m in range(8, 12)]


def _fmt_u64(v):
    return f"0x{v:016x}ull"


def _fmt_u128(v):
    return f"{{0x{v & MASK64:016x}ull, 0x{(v >> 64) & MASK64:016x}ull}}"


def emit():
    out = ["_Alignas(64) static const lg2_lr_t lg2_LR32[32] = {"]
    out.append(",\n".join(f"    {{{_fmt_u128(L)}, {_fmt_u128(R)}}}" for L, R in LR32))
    out.append("};\n")
    out.append("_Alignas(64) static const uint64_t xp2_T16[16][2] = {")
    out.append(",\n".join("    " + _fmt_u128(v) for v in T16))
    out.append("};\n")
    out.append("_Alignas(64) static const uint64_t xp2_T8[8][2] = {")
    out.append(",\n".join("    " + _fmt_u128(v) for v in T8))
    out.append("};\n")
    for name, vals in [
        ("lg2_c9_64", LG2_C9_64),
        ("lg2_c18_lo", LG2_C18_LO),
        ("xp2_c6_64", XP2_C6_64),
        ("xp2_c11_lo", XP2_C11_LO),
    ]:
        out.append(f"static const uint64_t {name}[{len(vals)}] = {{")
        for i in range(0, len(vals), 3):
            suffix = "," if i + 3 < len(vals) else ""
            out.append("    " + ", ".join(_fmt_u64(v) for v in vals[i:i + 3]) + suffix)
        out.append("};\n")
    for name, vals in [("lg2_c18_hi", LG2_C18_HI), ("xp2_c11_hi", XP2_C11_HI)]:
        out.append(f"static const uint64_t {name}[{len(vals)}][2] = {{")
        out.append(",\n".join("    " + _fmt_u128(v) for v in vals))
        out.append("};\n")
    return "\n".join(out)


def _parse_int(tok):
    return int(tok.strip().rstrip("ull").rstrip("ULL"), 16)


def _parse_tables(src_text):
    tables = {}
    # 结构体表 lg2_LR32
    m = re.search(r"static const lg2_lr_t lg2_LR32\[(\d+)\]\s*=\s*\{(.*?)\n\};", src_text, re.S)
    if m:
        rows = int(m.group(1))
        vals = []
        for l0, l1, r0, r1 in re.findall(
            r"\{\s*\{([^,]+),([^}]+)\}\s*,\s*\{([^,]+),([^}]+)\}\s*\}", m.group(2)
        ):
            vals.append(((_parse_int(l1) << 64) | _parse_int(l0), (_parse_int(r1) << 64) | _parse_int(r0)))
        assert len(vals) == rows, f"lg2_LR32 count {len(vals)} != {rows}"
        tables["lg2_LR32"] = vals
    # 二维 uint64_t 表
    for m in re.finditer(
        r"static const uint64_t (\w+)\[(\d+)\]\[(\d+)\]\s*=\s*\{(.*?)\n\};", src_text, re.S
    ):
        name, rows, cols, body = m.group(1), int(m.group(2)), int(m.group(3)), m.group(4)
        vals = []
        for row in re.findall(r"\{([^}]*)\}", body):
            nums = [_parse_int(t) for t in row.split(",") if t.strip()]
            assert len(nums) == cols, (name, nums)
            v = 0
            for limb in reversed(nums):
                v = (v << 64) | limb
            vals.append(v)
        assert len(vals) == rows, name
        tables[name] = vals
    # 一维 uint64_t 表
    for m in re.finditer(
        r"static const uint64_t (\w+)\[(\d+)\]\s*=\s*\{(.*?)\n\};", src_text, re.S
    ):
        name, count, body = m.group(1), int(m.group(2)), m.group(3)
        nums = [_parse_int(t) for t in re.findall(r"0x[0-9a-fA-F]+[uU][lL][lL]", body)]
        assert len(nums) == count, f"{name}: {len(nums)} != {count}"
        tables[name] = nums
    return tables


def check():
    text = SRC.read_text(encoding="utf-8")
    got = _parse_tables(text)
    want = {
        "lg2_LR32": LR32,
        "xp2_T16": T16,
        "xp2_T8": T8,
        "lg2_c9_64": LG2_C9_64,
        "lg2_c18_hi": LG2_C18_HI,
        "lg2_c18_lo": LG2_C18_LO,
        "xp2_c6_64": XP2_C6_64,
        "xp2_c11_hi": XP2_C11_HI,
        "xp2_c11_lo": XP2_C11_LO,
    }
    ok = True
    for name, vals in want.items():
        if name not in got:
            print(f"MISS  {name}")
            ok = False
            continue
        for i, (g, w) in enumerate(zip(got[name], vals)):
            if g != w:
                print(f"DIFF  {name}[{i}]: src={g} gen={w}")
                ok = False
    print("gen_log2_exp2: " + ("all tables match" if ok else "MISMATCH"))
    return ok


if __name__ == "__main__":
    if "--emit" in sys.argv:
        print(emit())
        sys.exit(0)
    sys.exit(0 if check() else 1)
