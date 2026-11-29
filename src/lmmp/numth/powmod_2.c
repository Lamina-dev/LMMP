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

#include "impl/tmp_alloc.h"
#include "impl/longlong.h"
#include "numth/powmod.h"
#include "numth/redc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"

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
        mp_limb_t r[2];
        lmmp_div_(NULL, r, num, 4, mod, 2);
        u = _u128load(r);
    }

    mp_bitcnt_t cnt;
    unsigned this_windowsize;
    mp_limb_t expbits;
    TEMP_DECL;
    u128* restrict pp = TALLOC_TYPE((mp_size_t)1 << (windowsize - 1), u128);

    pp[0] = u;
    if (windowsize > 1) {
        u128 b2 = mont2_sqr(u, n, ninv);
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
            u = mont2_sqr(u, n, ninv);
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
            u = mont2_sqr(u, n, ninv);
            u = mont2_sqr(u, n, ninv);
            this_windowsize -= 2;
        }

        if (this_windowsize != 0)
            u = mont2_sqr(u, n, ninv);
        u = mont2_mul(u, pp[expbits >> 1], n, ninv);
    }

done:
    /* 出蒙域：REDC(u * 1) = u*B^(-2) mod m */
    _u128store(dst, mont2_redc(0, u, n, ninv));
    TEMP_FREE;
}
