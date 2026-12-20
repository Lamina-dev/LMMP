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

#ifndef __LMMP_PRIME_CTX_SMALL_H__
#define __LMMP_PRIME_CTX_SMALL_H__

#include "impl/inlines.h"
#include "impl/lmmp_macro.h"
#include "impl/longlong.h"
#include "impl/powmod.h"
#include "lmmp/lmmpn.h"
#include "prime/is_prime.h"


/* 1、2 limb 只缓存直接检验结果。基底 2 单列，其余 32 项各占一个结果位。 */
typedef struct {
    mp_limb_t bases[32];
    mp_hlimb_t passed;
    mp_byte_t count;
    signed char result, is_square, sprp2, sprp2_m1, lucas_std, lucas_bfw;
    mp_qlimb_t sieved_after, sieved_through;
    mp_ssize_t v2_nm1;
    mp_limb_t sieved_premise;
} prime_small_info_t;

static inline void prime_small_reset_(prime_small_info_t* cur, mp_limb_t premise) {
    cur->count = 0;
    cur->passed = 0;
    cur->result = LMMP_PRIME_UNKNOWN;
    cur->is_square = cur->sprp2 = cur->sprp2_m1 = LMMP_PRIME_TRUTH_UNKNOWN;
    cur->lucas_std = cur->lucas_bfw = LMMP_PRIME_TRUTH_UNKNOWN;
    cur->sieved_after = cur->sieved_through = 0;
    cur->v2_nm1 = -1;
    cur->sieved_premise = premise;
}

static inline int prime_small_query_(const prime_small_info_t* cur, mp_limb_t base, bool in_range) {
    if (base == 2) return cur->sprp2;
    for (unsigned i = 0; i < cur->count; ++i)
        if (cur->bases[i] == base) return (cur->passed >> i) & 1u;
    if (in_range && cur->sprp2 == LMMP_PRIME_TRUTH_YES && LMMP_POW2_Q(base))
        return LMMP_PRIME_TRUTH_YES;
    return LMMP_PRIME_TRUTH_UNKNOWN;
}

/* 调用方已查过缓存，只有尚未记录的基底才执行模幂。 */
static inline void prime_small_record_(prime_small_info_t* cur, mp_limb_t base, bool pass) {
    if (!pass) cur->result = LMMP_PRIME_COMPOSITE;
    if (base == 2) {
        cur->sprp2 = pass;
    } else if (cur->count < 32) {
        cur->passed |= (mp_hlimb_t)pass << cur->count;
        cur->bases[cur->count++] = base;
    }
}

#endif
