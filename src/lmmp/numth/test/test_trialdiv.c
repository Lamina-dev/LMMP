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

#include "cases.h"
#include "impl/prime_table.h"
#include "numth/trialdiv_internal.h"


TEST_CASE("numth/trialdiv", block_prefix) {
    const trialdiv_blk* blks;
    const trialdiv_gm64* gm;
    lmmp_trialdiv_table_free_();
    lmmp_trialdiv_gm64_free_();

    /* 分次扩容，覆盖跨页、整批与不足八块的尾批。 */
    const mp_qlimb_t limits[] = {2, 168, 669, 1229, 5133, PRIME_SHORT_TABLE_SIZE};
    for (size_t i = 0; i < sizeof(limits) / sizeof(limits[0]); ++i) {
        const mp_qlimb_t cnt = limits[i];
        const mp_qlimb_t n = lmmp_trialdiv_prepare_blocks_(cnt, &blks, &gm);
        TEST_CHECK(n > 0 && blks != NULL && gm != NULL);
        if (!n || !blks || !gm) return;
        const trialdiv_blk* last = &blks[n - 1];
        TEST_CHECK(last->p0 < cnt && last->p0 + last->pn >= cnt);
        const mp_qlimb_t j = (mp_qlimb_t)(last->p0 + last->pn - 1);
        TEST_CHECK_EQ(gm[j].inv * prime_short_table[j], 1);
    }

    /* 全表已就绪。对所有短前缀检查二分边界，尤其是恰好落在块首时。 */
    const mp_qlimb_t total = lmmp_trialdiv_prepare_blocks_(PRIME_SHORT_TABLE_SIZE, &blks, &gm);
    mp_qlimb_t expected = total;
    for (mp_qlimb_t cnt = PRIME_SHORT_TABLE_SIZE; cnt > 1; --cnt) {
        while (expected && blks[expected - 1].p0 >= cnt) --expected;
        TEST_CHECK_EQ(lmmp_trialdiv_prepare_blocks_(cnt, &blks, &gm), expected);
    }
}

static void check_block_powers(void) {
    const trialdiv_blk* blks;
    const trialdiv_gm64* gm;
    const mp_qlimb_t n = lmmp_trialdiv_prepare_blocks_(PRIME_SHORT_TABLE_SIZE, &blks, &gm);
    TEST_CHECK(n > 0);

    /* 用单 limb 除法逐项核对 B^j mod t，覆盖全部块积及归一化移位量。 */
    const mp_limb_t power[LMMP_MOD_1S_4P_CPS_SIZE - 1] = {[LMMP_MOD_1S_4P_CPS_SIZE - 2] = 1};
    mp_limb_t quotient[LMMP_MOD_1S_4P_CPS_SIZE - 1];
    for (mp_qlimb_t i = 0; i < n; ++i) {
        const trialdiv_blk* b = &blks[i];
        for (mp_size_t j = 2; j < LMMP_MOD_1S_4P_CPS_SIZE; ++j) {
            mp_srcptr p = power + (LMMP_MOD_1S_4P_CPS_SIZE - 1 - j);
            TEST_CHECK_EQ(b->cps[j], lmmp_div_1_(quotient, p, j, b->t));
        }
    }
}

TEST_CASE("numth/trialdiv", block_powers) {
    const trialdiv_blk* blks;
    const trialdiv_gm64* gm;
    lmmp_trialdiv_table_free_();
    lmmp_trialdiv_prepare_blocks_(168, &blks, &gm);  // 先建 27 块，覆盖不足八块的尾批
    check_block_powers();
    lmmp_trialdiv_table_free_();
    check_block_powers();
}

TEST_CASE("numth/trialdiv", extend_and_prewarm) {
    lmmp_trialdiv_table_free_();
    lmmp_trialdiv_gm64_free_();

    /* 幂等扩展并与准备接口核对。 */
    lmmp_trialdiv_extend_(205);
    lmmp_trialdiv_extend_(205);
    lmmp_trialdiv_gm64_extend_(256);
    lmmp_trialdiv_gm64_extend_(256);

    const trialdiv_blk* blks;
    const trialdiv_gm64* gm;
    const mp_qlimb_t n = lmmp_trialdiv_prepare_blocks_(205, &blks, &gm);
    TEST_CHECK(n > 0 && blks != NULL && gm != NULL);
    if (!n || !blks || !gm) return;
    TEST_CHECK(blks[n - 1].p0 < 205 && blks[n - 1].p0 + blks[n - 1].pn >= 205);
    TEST_CHECK(blks[n - 1].p0 + blks[n - 1].pn <= 256);
    for (mp_qlimb_t j = 1; j < 256; ++j)
        TEST_CHECK_EQ(gm[j].inv * prime_short_table[j], 1);

    /* 释放并重走全局初始化，确认预热后可直接调用试除与查询。 */
    lmmp_global_deinit();
    lmmp_global_init();
    const mp_limb_t p = 1237;
    TEST_CHECK(lmmp_trialdiv_(&p, 1, 1237));
}

void test_trialdiv(void) {
    TEST_RUN("numth/trialdiv", block_prefix);
    TEST_RUN("numth/trialdiv", block_powers);
    TEST_RUN("numth/trialdiv", extend_and_prewarm);
}
