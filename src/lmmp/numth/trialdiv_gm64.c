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

#include "impl/trialdiv.h"
#include "impl/inlines.h"
#include "impl/lmmp_sync.h"
#include "impl/prime_table.h"
#include "impl/tmp_alloc.h"
#include "lmmp/numth.h"


typedef struct {
    lmmp_hardware_buffer_t storage;  // 仅锁内写（与 prime_short_table 同下标）
    _Atomic mp_qlimb_t ready_cnt;        // 已初始化素数计数（>=cnt 即可无锁直读）
} trialdiv_gm64_table;

static trialdiv_gm64_table G_gm64 = {
    .ready_cnt = 1, /* 下标 0 为素数 2（未打包） */
};
LMMP_MUTEX_DEFINE(trialdiv_gm64_lock);

/**
 * @brief 将 64 位 Granlund-Montgomery 试除表扩容至至少覆盖前 cnt 个素数
 * @param cnt 目标素数个数（<= PRIME_SHORT_TABLE_SIZE）
 */
static void trialdiv_gm64_extend_locked_(mp_qlimb_t cnt) {
    const mp_qlimb_t old_cnt = lmmp_load_acquire(&G_gm64.ready_cnt);
    lmmp_debug_assert(old_cnt < cnt && cnt <= PRIME_SHORT_TABLE_SIZE);
    trialdiv_gm64* gm = lmmp_grow_hardware_buffer(
        &G_gm64.storage,
        (size_t)cnt * sizeof(trialdiv_gm64),
        PRIME_SHORT_TABLE_SIZE * sizeof(trialdiv_gm64)
    );
    mp_qlimb_t j = old_cnt;
    for (; j + 8 <= cnt; j += 8) {
        mp_limb_t ps[8], invs[8];
        for (int k = 0; k < 8; ++k) ps[k] = prime_short_table[j + k];
        lmmp_binvert_ulong_x8_(invs, ps);
        for (int k = 0; k < 8; ++k) {
            gm[j + k].inv = invs[k];
            gm[j + k].bound = LIMB_MAX / ps[k];
        }
    }
    for (; j < cnt; ++j) {
        mp_limb_t p = prime_short_table[j];
        gm[j].inv = lmmp_binvert_ulong_(p);
        gm[j].bound = LIMB_MAX / p;
    }
    lmmp_store_release(&G_gm64.ready_cnt, cnt);
}

void lmmp_trialdiv_gm64_extend_(mp_qlimb_t cnt) {
    lmmp_param_assert(cnt > 1 && cnt <= PRIME_SHORT_TABLE_SIZE);
    if (lmmp_load_acquire(&G_gm64.ready_cnt) < cnt) {
        lmmp_mutex_lock(&trialdiv_gm64_lock);
        if (lmmp_load_acquire(&G_gm64.ready_cnt) < cnt)
            trialdiv_gm64_extend_locked_(cnt);
        lmmp_mutex_unlock(&trialdiv_gm64_lock);
    }
}

const trialdiv_gm64* lmmp_trialdiv_gm64_get_(mp_qlimb_t cnt) {
    lmmp_trialdiv_gm64_extend_(cnt);
    return G_gm64.storage.data;
}

void lmmp_trialdiv_gm64_free_(void) {
    lmmp_mutex_lock(&trialdiv_gm64_lock);
    lmmp_free_hardware_buffer(&G_gm64.storage);
    lmmp_store_release(&G_gm64.ready_cnt, 1);
    lmmp_mutex_unlock(&trialdiv_gm64_lock);
}
