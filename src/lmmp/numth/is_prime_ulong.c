/**
 *  Copyright (C) 2026 HJimmyK (Jericho Knox)
 *
 *  This file is part of LMMP.
 *
 *  LMMP is free software: you can redistribute it and/or modify it
 *  under the terms of the GNU Lesser General Public License as
 *  published by the Free Software Foundation; either version 3 of
 *  the License, or (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public
 *  License along with this library.  If not, see
 *  <https://www.gnu.org/licenses/>.
 *
 *  SPDX-License-Identifier: LGPL-3.0-or-later
 */

#include "impl/inlines.h"
#include "impl/longlong.h"
#include "impl/prime_table.h"
#include "impl/trialdiv.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "numth/is_prime.h"
#include "numth/redc.h"

/*
    强伪素数第二阶段检查：v = b^d（蒙域）已算出。
    one/m_1 为蒙域的 1 与 m-1。
*/
static inline int sprp_check(ulong v, ulong t, ulong m, ulong m_inv, ulong one, ulong m_1) {
    if (v == one || v == m_1) return 1;
    for (t--; t > 0; t--) {
        v = mont1_mul(v, v, m, m_inv);
        if (v == m_1) return 1;
        if (v == one) return 0;
    }
    return 0;
}

/*
    基底 2 专用幂（蒙域，LSB 链）：基底以蒙域值起步后，平方链保持
   base_j = 2^(2^j)*B 不变量，结果恒在蒙域；平方链与 v 乘链相互独立，
   乱序执行可重叠。
*/
static inline ulong powmod_base2(ulong d, ulong R2, ulong m, ulong m_inv) {
    ulong v = mont1_redc(R2, m, m_inv);
    ulong base = mont1_mul(2, R2, m, m_inv);
    while (1) {
        if (d & 1) v = mont1_mul(v, base, m, m_inv);
        d >>= 1;
        if (d == 0) break;
        base = mont1_mul(base, base, m, m_inv);
    }
    return v;
}

static void powmod_win3(ulong *pv, ulong bm, ulong d, int ebits, ulong m, ulong m_inv) {
    ulong w[8], v = bm;
    int bit = ebits - 2;
    w[1] = bm;
    w[2] = mont1_mul(bm, bm, m, m_inv);
    w[3] = mont1_mul(w[2], bm, m, m_inv);
    w[4] = mont1_mul(w[2], w[2], m, m_inv);
    w[5] = mont1_mul(w[4], bm, m, m_inv);
    w[6] = mont1_mul(w[3], w[3], m, m_inv);
    w[7] = mont1_mul(w[6], bm, m, m_inv);
    while (bit >= 2) {
        v = mont1_mul(v, v, m, m_inv);
        v = mont1_mul(v, v, m, m_inv);
        v = mont1_mul(v, v, m, m_inv);
        {
            uint idx = (uint)(d >> (bit - 2)) & 7;
            if (idx) v = mont1_mul(v, w[idx], m, m_inv);
        }
        bit -= 3;
    }
    for (; bit >= 0; bit--) {
        v = mont1_mul(v, v, m, m_inv);
        if ((d >> bit) & 1) v = mont1_mul(v, bm, m, m_inv);
    }
    *pv = v;
}

static void powmod2_win3(ulong *pv1, ulong *pv2, ulong bm1, ulong bm2, ulong d, int ebits, ulong m, ulong m_inv) {
    ulong w1[8], w2[8], v1 = bm1, v2 = bm2;
    int bit = ebits - 2;
    w1[1] = bm1;
    w1[2] = mont1_mul(bm1, bm1, m, m_inv);
    w1[3] = mont1_mul(w1[2], bm1, m, m_inv);
    w1[4] = mont1_mul(w1[2], w1[2], m, m_inv);
    w1[5] = mont1_mul(w1[4], bm1, m, m_inv);
    w1[6] = mont1_mul(w1[3], w1[3], m, m_inv);
    w1[7] = mont1_mul(w1[6], bm1, m, m_inv);
    w2[1] = bm2;
    w2[2] = mont1_mul(bm2, bm2, m, m_inv);
    w2[3] = mont1_mul(w2[2], bm2, m, m_inv);
    w2[4] = mont1_mul(w2[2], w2[2], m, m_inv);
    w2[5] = mont1_mul(w2[4], bm2, m, m_inv);
    w2[6] = mont1_mul(w2[3], w2[3], m, m_inv);
    w2[7] = mont1_mul(w2[6], bm2, m, m_inv);
    while (bit >= 2) {
        v1 = mont1_mul(v1, v1, m, m_inv);
        v2 = mont1_mul(v2, v2, m, m_inv);
        v1 = mont1_mul(v1, v1, m, m_inv);
        v2 = mont1_mul(v2, v2, m, m_inv);
        v1 = mont1_mul(v1, v1, m, m_inv);
        v2 = mont1_mul(v2, v2, m, m_inv);
        {
            uint idx = (uint)(d >> (bit - 2)) & 7;
            if (idx) {
                v1 = mont1_mul(v1, w1[idx], m, m_inv);
                v2 = mont1_mul(v2, w2[idx], m, m_inv);
            }
        }
        bit -= 3;
    }
    for (; bit >= 0; bit--) {
        v1 = mont1_mul(v1, v1, m, m_inv);
        v2 = mont1_mul(v2, v2, m, m_inv);
        if ((d >> bit) & 1) {
            v1 = mont1_mul(v1, bm1, m, m_inv);
            v2 = mont1_mul(v2, bm2, m, m_inv);
        }
    }
    *pv1 = v1;
    *pv2 = v2;
}

LMMP_NOINLINE bool lmmp_is_prime_ulong_notrial_(ulong n) {
    lmmp_param_assert(n > 2);
    if (n <= MP_UINT_MAX) {
        if (n % 2 == 0)
            return false;
        return lmmp_is_prime_uint_notrial_((uint)n);
    } else if (n < 684630005672341) {
        ushort bases[2];
        bases[0] = 2;
        bases[1] = dj_base49[((0x3AC69A35UL * n) & 0xFFFFFFFFUL) >> 21] + 3;
        if (n % bases[0] == 0)
            return false;
        if (n % bases[1] == 0)
            return false;

        ulong m_inv = lmmp_binvert_ulong_(n);
        ulong R2 = mont1_R2(n);
        ulong one = mont1_redc(R2, n, m_inv);
        ulong m_1 = mont1_mul(n - 1, R2, n, m_inv);

        ulong d;
        ulong t;
        ctz_shr_u64(d, n - 1, t);
        int eb = lmmp_limb_bits_(d);

        ulong v2 = powmod_base2(d, R2, n, m_inv);
        if (!sprp_check(v2, t, n, m_inv, one, m_1)) return false;

        ulong v;
        powmod_win3(&v, mont1_mul(bases[1], R2, n, m_inv), d, eb, n, m_inv);
        return sprp_check(v, t, n, m_inv, one, m_1);
    } else {
        ushort bases[3];
        ulong bbmask = dj_base64[((0x3AC69A35UL * n) & 0xFFFFFFFFUL) >> 18];
        bases[0] = 2;
        bases[1] = (bbmask & 0x8000) ? 26460 : 9375;
        bases[2] = (bbmask & 0x7FFF) + 3;

        if (n % bases[0] == 0)
            return false;
        if (n % bases[1] == 0)
            return false;
        if (n % bases[2] == 0)
            return n == bases[2];

        ulong m_inv = lmmp_binvert_ulong_(n);
        ulong R2 = mont1_R2(n);
        ulong one = mont1_redc(R2, n, m_inv);
        ulong m_1 = mont1_mul(n - 1, R2, n, m_inv);

        ulong d;
        ulong t;
        ctz_shr_u64(d, n - 1, t);
        int eb = lmmp_limb_bits_(d);

        ulong v2 = powmod_base2(d, R2, n, m_inv);
        if (!sprp_check(v2, t, n, m_inv, one, m_1)) return false;

        /* 双基底交错 + 3 位窗口 */
        ulong bm1 = mont1_mul(bases[1], R2, n, m_inv);
        ulong bm2 = mont1_mul(bases[2], R2, n, m_inv);
        ulong v1, v2_;
        powmod2_win3(&v1, &v2_, bm1, bm2, d, eb, n, m_inv);
        if (!sprp_check(v1, t, n, m_inv, one, m_1)) return false;
        return sprp_check(v2_, t, n, m_inv, one, m_1);
    }
}

bool lmmp_is_prime_ulong_(ulong n) {
    if (n == 2)
        return true;
    if (n % 2 == 0 || n <= 1)
        return false;
    if (n <= MP_UINT_MAX) {
        int judge = lmmp_is_prime_table_(n);
        if (judge == 0) {
            return false;
        } else if (judge == 1) {
            return true;
        }
    }
    if (trial_div35711(n))
        return false;
    return lmmp_is_prime_ulong_notrial_(n);
}

// 64位内最大的质数
#define ULONG_PRIME_MAX 0xFFFFFFFFFFFFFFC5ull
#define ULONG_PRIME_MIN 2

static inline int trial_div16(ulong n) {
    return trial_div35711(n)
        || n % 13 == 0 || n % 17 == 0 || n % 19 == 0 || n % 23 == 0
        || n % 29 == 0 || n % 31 == 0 || n % 37 == 0 || n % 41 == 0
        || n % 43 == 0 || n % 47 == 0 || n % 53 == 0 || n % 59 == 0
        || n % 61 == 0 || n % 67 == 0 || n % 71 == 0;
}

ulong lmmp_next_prime_ulong_(ulong n) {
    if (n < prime_short_table[PRIME_SHORT_TABLE_SIZE - 1]) {
        ushort idx = lmmp_prime_cnt16_(n);
        return prime_short_table[idx];
    } else if (n >= ULONG_PRIME_MAX) {
        return MP_ULONG_MAX;
    } else {
        n += (n % 2 == 0) ? 1 : 2;
        while (1) {
            if (trial_div16(n)) {
                n += 2;
            } else {
                if (lmmp_is_prime_ulong_notrial_(n)) {
                    return n;
                } else {
                    n += 2;
                }
            }
        }
    }
}

ulong lmmp_prev_prime_ulong_(ulong n) {
    if (n < ULONG_PRIME_MIN) {
        return 0;
    } else if (n < PRIME_SHORT_TABLE_N) {
        ushort idx = lmmp_prime_cnt16_(n);
        return prime_short_table[idx - 1];
    } else {
        n -= (n % 2 == 0) ? 1 : 0;
        while (1) {
            if (trial_div16(n)) {
                n -= 2;
            } else {
                if (lmmp_is_prime_ulong_notrial_(n)) {
                    return n;
                } else {
                    n -= 2;
                }
            }
        }
    }
}
