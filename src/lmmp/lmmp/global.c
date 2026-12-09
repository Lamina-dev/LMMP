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

#include "impl/lmmp_sync.h"
#include "impl/prime_table.h"
#include "impl/str_conv.h"
#include "impl/tmp_alloc.h"
#include "impl/trialdiv.h"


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
