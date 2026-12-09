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

#include "impl/longlong.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "numth/powmod.h"
#include "numth/redc.h"


/* 滑窗模幂的平方依赖上一轮结果。仅在这条单链上融合平方与约减。 */
static inline u128 pow2_sqr(u128 a, u128 n, u128 ninv) {
#if defined(LMMP_ASM_X64)
    mp_limb_t d = _u128low(a), b = _u128high(a), l, m, x, y, h, k;
    __asm__(
        /* 平方积从低到高为 l、m、h、k。两条进位链各加一次交叉积。 */
        "mulxq  %[d], %[l], %[m]                   \n\t"
        "mulxq  %[b], %[x], %[y]                   \n\t"
        "movq   %[b], %[d]                         \n\t"
        "mulxq  %[b], %[h], %[k]                   \n\t"
        "xorl   %k[b], %k[b]                       \n\t"
        "adcxq  %[x], %[m]                         \n\t"
        "adoxq  %[x], %[m]                         \n\t"
        "adcxq  %[y], %[h]                         \n\t"
        "adoxq  %[y], %[h]                         \n\t"
        "adcxq  %[b], %[k]                         \n\t"
        "adoxq  %[b], %[k]                         \n\t"
        /* q = (m:l) * ninv mod B^2，q0 存入 d，q1 存入 l。 */
        "movq   %[l], %[d]                         \n\t"
        "imulq  %[i1], %[l]                        \n\t"
        "mulxq  %[i0], %[d], %[b]                  \n\t"
        "movq   %[m], %[x]                         \n\t"
        "imulq  %[i0], %[x]                        \n\t"
        "addq   %[b], %[l]                         \n\t"
        "addq   %[x], %[l]                         \n\t"
        /* 从 m 依次减去两个交叉积的低半，用借位恢复进位，省去 q0*n0。 */
        "mulxq  %[n1], %[x], %[y]                  \n\t"
        /* q = (m:l) * ninv mod B^2，q0 存入 d，q1 存入 l。 */
        "movq   %[l], %[d]                         \n\t"
        "mulxq  %[n0], %[l], %[b]                  \n\t"
        "subq   %[x], %[m]                         \n\t"
        "mulxq  %[n1], %[x], %[d]                  \n\t"
        "adcq   %[y], %[x]                         \n\t"
        "adcq   $0, %[d]                           \n\t"
        "subq   %[l], %[m]                         \n\t"
        "adcq   %[b], %[x]                         \n\t"
        "adcq   $0, %[d]                           \n\t"
        /* 从平方积高半减去 (q*n) 的高半 d:x，有借位时加回 n。 */
        "xorl   %k[l], %k[l]                       \n\t"
        "xorl   %k[y], %k[y]                       \n\t"
        "subq   %[x], %[h]                         \n\t"
        "sbbq   %[d], %[k]                         \n\t"
        "cmovcq %[n0], %[l]                        \n\t"
        "cmovcq %[n1], %[y]                        \n\t"
        "addq   %[l], %[h]                         \n\t"
        "adcq   %[y], %[k]                         \n\t"
        : [d] "+&d"(d), [b] "+&r"(b), [l] "=&r"(l), [m] "=&r"(m), [x] "=&r"(x), [y] "=&r"(y),
          [h] "=&r"(h), [k] "=&r"(k)
        : [n0] "r"(_u128low(n)), [n1] "r"(_u128high(n)),
          [i0] "r"(_u128low(ninv)), [i1] "r"(_u128high(ninv))
        : "cc");
    return ((u128)k << 64) | h;
#elif defined(LMMP_ASM_ARM64)
    mp_limb_t l, m, h, k, x, y, q0, q1, mid, hi;
    __asm__(
        /* 平方积为 k:h:m:l，交叉积累加两次。 */
        "mul    %[l], %[a0], %[a0]                 \n\t"
        "umulh  %[m], %[a0], %[a0]                 \n\t"
        "mul    %[x], %[a0], %[a1]                 \n\t"
        "umulh  %[y], %[a0], %[a1]                 \n\t"
        "mul    %[h], %[a1], %[a1]                 \n\t"
        "umulh  %[k], %[a1], %[a1]                 \n\t"
        "adds   %[m], %[m], %[x]                   \n\t"
        "adcs   %[h], %[h], %[y]                   \n\t"
        "adc    %[k], %[k], xzr                    \n\t"
        "adds   %[m], %[m], %[x]                   \n\t"
        "adcs   %[h], %[h], %[y]                   \n\t"
        "adc    %[k], %[k], xzr                    \n\t"
        /* 计算 q = (m:l) * ninv mod B^2。 */
        "mul    %[q0], %[l], %[i0]                 \n\t"
        "umulh  %[q1], %[l], %[i0]                 \n\t"
        "madd   %[q1], %[l], %[i1], %[q1]          \n\t"
        "madd   %[q1], %[m], %[i0], %[q1]          \n\t"
        /* 沿用 ARM64 的四乘积约减，两次交叉积的进位分别传入高半。 */
        "umulh  %[mid], %[q0], %[n0]               \n\t"
        "mul    %[x], %[q0], %[n1]                 \n\t"
        "umulh  %[y], %[q0], %[n1]                 \n\t"
        "mul    %[l], %[q1], %[n1]                 \n\t"
        "umulh  %[hi], %[q1], %[n1]                \n\t"
        "adds   %[mid], %[mid], %[x]               \n\t"
        "adcs   %[l], %[l], %[y]                   \n\t"
        "adc    %[hi], %[hi], xzr                  \n\t"
        "mul    %[x], %[q1], %[n0]                 \n\t"
        "umulh  %[y], %[q1], %[n0]                 \n\t"
        "cmn    %[mid], %[x]                       \n\t"
        "adcs   %[l], %[l], %[y]                   \n\t"
        "adc    %[hi], %[hi], xzr                  \n\t"
        /* 高半相减，有借位时加回模数。 */
        "subs   %[h], %[h], %[l]                   \n\t"
        "sbcs   %[k], %[k], %[hi]                  \n\t"
        "csel   %[x], xzr, %[n0], cs               \n\t"
        "csel   %[y], xzr, %[n1], cs               \n\t"
        "adds   %[h], %[h], %[x]                   \n\t"
        "adc    %[k], %[k], %[y]                   \n\t"
        : [l] "=&r"(l), [m] "=&r"(m), [h] "=&r"(h), [k] "=&r"(k), [x] "=&r"(x),
          [y] "=&r"(y), [q0] "=&r"(q0), [q1] "=&r"(q1), [mid] "=&r"(mid), [hi] "=&r"(hi)
        : [a0] "r"(_u128low(a)), [a1] "r"(_u128high(a)), [n0] "r"(_u128low(n)), [n1] "r"(_u128high(n)),
          [i0] "r"(_u128low(ninv)), [i1] "r"(_u128high(ninv))
        : "cc");
    return ((u128)k << 64) | h;
#else
    return mont2_sqr(a, n, ninv);
#endif
}

#define getbit(p, bi) ((p[(bi - 1) / LIMB_BITS] >> (bi - 1) % LIMB_BITS) & 1)

static inline mp_limb_t getbits(const mp_limb_t* p, mp_bitcnt_t bi, mp_bitcnt_t nbits) {
    mp_bitcnt_t nbits_in_r;
    mp_limb_t r;
    mp_size_t i;

    if (bi <= nbits) {
        return p[0] & (((mp_limb_t)1 << bi) - 1);
    } else {
        bi -= nbits;                     /* bit index of low bit to extract */
        i = bi / LIMB_BITS;              /* word index of low bit to extract */
        bi %= LIMB_BITS;                 /* bit index in low word */
        r = p[i] >> bi;                  /* extract (low) bits */
        nbits_in_r = LIMB_BITS - bi;     /* number of bits now in r */
        if (nbits_in_r < nbits)          /* did we get enough bits? */
            r += p[i + 1] << nbits_in_r; /* prepend bits from higher word */
        return r & (((mp_limb_t)1 << nbits) - 1);
    }
}

static inline mp_bitcnt_t count_bits(mp_srcptr p, mp_size_t n) {
    return (n - 1) * LIMB_BITS + lmmp_limb_bits_(p[n - 1]);
}

void lmmp_powmod_2_(
    mp_ptr    restrict dst,
    mp_srcptr restrict  bp,
    mp_srcptr restrict  ep,
    mp_size_t           en,
    mp_srcptr restrict mod
) {
    lmmp_param_assert(dst != NULL && bp != NULL && ep != NULL && mod != NULL);
    lmmp_param_assert(en > 0 && ep[en - 1] > 0);
    lmmp_param_assert(mod[0] % 2 == 1);
    lmmp_param_assert(mod[1] != 0);

    u128 n = _u128load(mod);
    if (_u128load(bp) == 0) {
        lmmp_zero(dst, 2);
        return;
    }
    mp_bitcnt_t ebi = count_bits(ep, en);
    /* 指数为 1：契约 [bp,2] < [mod,2]，直接拷贝即已取模 */
    if (ebi == 1) {
        lmmp_copy(dst, bp, 2);
        return;
    }

    unsigned windowsize = lmmp_powmod_win_size_(ebi);
    lmmp_debug_assert(windowsize < ebi);
    mp_limb_t inv[2];
    lmmp_binvert_2_(inv, mod);
    u128 ninv = _u128load(inv);

    /* 进蒙域：x_m = b*B^2 mod m，一次 4/2 除法（低位补两个零 limb 实现 <<B^2） */
    u128 u;
    {
        mp_limb_t num[4] = {0, 0, bp[0], bp[1]};
        mp_limb_t r[2] = {mod[0], mod[1]};
        lmmp_mod_2_(num, 4, r);
        u = _u128load(r);
    }

    mp_bitcnt_t cnt;
    unsigned this_windowsize;
    mp_limb_t expbits;
    TEMP_DECL;
    u128* restrict pp = TALLOC_TYPE((mp_size_t)1 << (windowsize - 1), u128);

    pp[0] = u;
    if (windowsize > 1) {
        u128 b2 = pow2_sqr(u, n, ninv);
        for (mp_size_t i = 1; i < ((mp_size_t)1 << (windowsize - 1)); i++)
            pp[i] = mont2_mul(pp[i - 1], b2, n, ninv);

        expbits = getbits(ep, ebi, windowsize);
        ebi -= windowsize;

        ctz_shr_u64(expbits, expbits, cnt);
        ebi += cnt;

        u = pp[expbits >> 1];
    } else {
        --ebi;
    }

    while (ebi != 0) {
        while (getbit(ep, ebi) == 0) {
            u = pow2_sqr(u, n, ninv);
            if (--ebi == 0)
                goto done;
        }

        /* The next bit of the exponent is 1.  Now extract the largest block of
           bits <= windowsize, and such that the least significant bit is 1.  */

        expbits = getbits(ep, ebi, windowsize);
        this_windowsize = LMMP_MIN(windowsize, ebi);

        ctz_shr_u64(expbits, expbits, cnt);
        this_windowsize -= cnt;
        ebi -= this_windowsize;

        while (this_windowsize > 1) {
            u = pow2_sqr(u, n, ninv);
            u = pow2_sqr(u, n, ninv);
            this_windowsize -= 2;
        }

        if (this_windowsize != 0)
            u = pow2_sqr(u, n, ninv);
        u = mont2_mul(u, pp[expbits >> 1], n, ninv);
    }

done:
    /* 出蒙域：REDC(u * 1) = u*B^(-2) mod m */
    _u128store(dst, mont2_redc(0, u, n, ninv));
    TEMP_FREE;
}
