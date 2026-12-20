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

#include "impl/lmmp_macro.h"
#include "impl/lmmp_sync.h"
#include "impl/prime_table.h"
#include "impl/str_conv.h"
#include "impl/tmp_alloc.h"
#include "impl/trialdiv.h"


LMMP_STATIC_ASSERT(sizeof(void*) == 8, "64-bit architecture required");
LMMP_STATIC_ASSERT(sizeof(size_t) == 8, "size_t must be 64-bit");
LMMP_STATIC_ASSERT(sizeof(mp_limb_t) == 8 && LIMB_BITS == 64 && LIMB_BYTES == sizeof(mp_limb_t),
                   "mp_limb_t must match LIMB_BITS/LIMB_BYTES");
LMMP_STATIC_ASSERT(MP_HLIMB_BITS * 2 == LIMB_BITS && sizeof(unsigned) * 8 >= MP_HLIMB_BITS,
                   "half-limb values must fit unsigned");
LMMP_STATIC_ASSERT(sizeof(unsigned long long) * 8 == LIMB_BITS, "clzll/ctzll assume 64-bit limbs");
LMMP_STATIC_ASSERT(MP_BYTE_BITS == 8 && MP_QLIMB_BITS == 16 && MP_HLIMB_BITS == 32,
                   "narrow type bit-width assumptions");
LMMP_STATIC_ASSERT(MP_BYTE_MAX == 0xff && MP_QLIMB_MAX == 0xffff, "mp_byte_t/mp_qlimb_t must be 8/16-bit");
LMMP_STATIC_ASSERT((unsigned long)MP_QLIMB_MAX * MP_QLIMB_MAX <= MP_HLIMB_MAX,
                   "mp_qlimb_t squares must fit mp_hlimb_t");
LMMP_STATIC_ASSERT(MP_HLIMB_MAX == 0xffffffffu, "mp_hlimb_t must be 32-bit");
LMMP_STATIC_ASSERT(MP_SIZE_MAX == (mp_size_t)LIMB_MAX,
                   "mp_size_t must span a full limb");
LMMP_STATIC_ASSERT(LIMB_B_2 == ((mp_limb_t)1 << (LIMB_BITS - 1)) && LIMB_B_4 == (LIMB_B_2 >> 1)
                       && LIMB_B_8 == (LIMB_B_2 >> 2),
                   "LIMB_B_2/4/8 must equal B/2, B/4, B/8");
LMMP_STATIC_ASSERT(LMMP_BITSET_BITS == sizeof(lmmp_bitset_t) * 8 && LMMP_BITSET_BYTES == sizeof(lmmp_bitset_t),
                   "bitset macros must match lmmp_bitset_t width");

#define LMMP_TRIALDIV_PREWARM_CNT ((mp_qlimb_t)205)
#define LMMP_TRIALDIV_GM64_PREWARM_CNT ((mp_qlimb_t)256)

LMMP_STATIC_ASSERT(LMMP_TRIALDIV_PREWARM_CNT <= PRIME_SHORT_TABLE_SIZE, "trialdiv prewarm count exceeds prime table");
LMMP_STATIC_ASSERT(LMMP_TRIALDIV_GM64_PREWARM_CNT <= PRIME_SHORT_TABLE_SIZE,
                   "trialdiv gm64 prewarm count exceeds prime table");

/* 进程引用计数：三张常量表进程共享，计数归零才释放。
 * init 用线程局部标志保证每线程只计一次（幂等）；deinit 无条件减一。
 * 锁序恒为 lifecycle_lock → 各表锁。 */
static _Atomic int lifecycle_refs = 0;
static LMMP_THREAD_LOCAL bool lifecycle_counted = false;
LMMP_MUTEX_DEFINE(lifecycle_lock);

void lmmp_global_init(void) {
    lmmp_temp_init();
    if (!lifecycle_counted) {
        lifecycle_counted = true;
        atomic_fetch_add_explicit(&lifecycle_refs, 1, memory_order_acq_rel);
        /* 预热试除两表的首硬件页，消除小规模试除的首次冷启动开销。 */
        lmmp_trialdiv_extend_(LMMP_TRIALDIV_PREWARM_CNT);
        lmmp_trialdiv_gm64_extend_(LMMP_TRIALDIV_GM64_PREWARM_CNT);
    }
}

void lmmp_global_deinit(void) {
    lmmp_temp_deinit();
    /* 仅在本线程已登记时注销，使多余的 deinit 成为无操作（幂等）。 */
    if (lifecycle_counted) {
        lifecycle_counted = false;
        lmmp_mutex_lock(&lifecycle_lock);
        const int prev = atomic_fetch_sub_explicit(&lifecycle_refs, 1, memory_order_acq_rel);
        /*
        FIXME:
         考虑此处改为显式触发abort，并增加一个新的错误枚举（GLOBAL_DEINIT_UNDERFLOW），
         即此值<=0，代表过度释放
        */
        lmmp_debug_assert(prev > 0);
        if (prev == 1) {
            /* 归零：无其他持引用线程，释放三表并复位。契约要求此刻无并发库调用。 */
            lmmp_trialdiv_table_free_();
            lmmp_trialdiv_gm64_free_();
            lmmp_dec_pow_table_free_();
            lmmp_prime_int_table_free_();
        }
        lmmp_mutex_unlock(&lifecycle_lock);
    }
}
