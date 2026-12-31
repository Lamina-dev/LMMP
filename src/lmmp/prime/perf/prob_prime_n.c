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

#include "prime_pool.h"


static double bench_prob_prime_n(mp_size_t n, lmmp_prime_effort_t effort, PrimePool kind, const bench_options *o) {
    int cnt = pool_cnt(n);
    mp_ptr a = pool_n(n, cnt, 0x51ce77ac01ull + (mp_limb_t)effort * 131 + n, kind);
    lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(NULL, 0, LMMP_PRIME_CTX_DEFAULT);
    lmmp_prime_n_ctx_set_effort_(ctx, effort);
    size_t idx = 0;
    double us;
    BENCH_MEASURE(us, o, bench_sink += (mp_limb_t)lmmp_prob_prime_n_(a + n * (idx++ % cnt), n, ctx););
    lmmp_prime_n_ctx_free_(ctx);
    lmmp_free(a);
    return us;
}

static double bench_prob_prime_n_notrial(mp_size_t n, lmmp_prime_effort_t effort, PrimePool kind, const bench_options *o) {
    int cnt = pool_cnt(n);
    mp_ptr a = pool_n(n, cnt, 0x51ce77ac03ull + (mp_limb_t)effort * 131 + n, kind);
    lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(NULL, 0, LMMP_PRIME_CTX_DEFAULT);
    lmmp_prime_n_ctx_set_effort_(ctx, effort);
    lmmp_prime_n_ctx_set_sieved_hint_(ctx, LIMB_MAX);
    size_t idx = 0;
    double us;
    BENCH_MEASURE(us, o, bench_sink += (mp_limb_t)lmmp_prob_prime_n_(a + n * (idx++ % cnt), n, ctx););
    lmmp_prime_n_ctx_free_(ctx);
    lmmp_free(a);
    return us;
}

/*
    MR 轮的指数为模数全长，单 op 成本随 n^3 增长（200L 已 ~1s），
    默认阶梯到 200L 止；更大尺寸用 bench_prob_prime_n(n, ...) 单点测量。
*/
static void run_prob_prime_n(void) {
    const mp_size_t SZ[] = {3, 8, 16, 32, 64, 200};
    for (size_t i = 0; i < ARRAY_SIZE(SZ); ++i) {
        mp_size_t n = SZ[i];
        report_n("prob_prime_n default coprime", n, bench_prob_prime_n(n, LMMP_PRIME_EFFORT_DEFAULT, PRIME_POOL_COPRIME, &bench_default), 0);
    }
}

/* 素数池最坏情形与强度档位扩展（素数池构造昂贵，仅取小尺寸） */
static void run_prob_prime_n_prime(void) {
    const mp_size_t SZ[] = {8, 64};
    for (size_t i = 0; i < ARRAY_SIZE(SZ); ++i) {
        mp_size_t n = SZ[i];
        report_n("prob_prime_n default prime", n, bench_prob_prime_n(n, LMMP_PRIME_EFFORT_DEFAULT, PRIME_POOL_PRIME, &bench_default), 0);
    }
}

/* coprime 池已过试除，notrial 与全函数对照差即试除阶段的纯开销 */
static void run_prob_prime_n_notrial(void) {
    const mp_size_t SZ[] = {3, 8, 16, 64};
    for (size_t i = 0; i < ARRAY_SIZE(SZ); ++i) {
        mp_size_t n = SZ[i];
        report_n("prob_prime_n_notrial default coprime", n, bench_prob_prime_n_notrial(n, LMMP_PRIME_EFFORT_DEFAULT, PRIME_POOL_COPRIME, &bench_default), 0);
    }
}

static void run_prob_prime_n_tier(void) {
    const lmmp_prime_effort_t STR[] = {
        LMMP_PRIME_EFFORT_FAST, LMMP_PRIME_EFFORT_DEFAULT, LMMP_PRIME_EFFORT_THOROUGH
    };
    for (size_t i = 0; i < ARRAY_SIZE(STR); ++i) {
        lmmp_prime_effort_t s = STR[i];
        char buf[64];
        snprintf(buf, sizeof(buf), "prob_prime_n effort=%d prime(8L)", (int)s);
        report(buf, bench_prob_prime_n(8, s, PRIME_POOL_PRIME, &bench_default), 0);
    }
}

int main(void) {
    setvbuf(stdout, NULL, _IONBF, 0);
    lmmp_global_init();
    puts("[prime/prob_prime_n]");
    run_prob_prime_n();
    puts("[prime/prob_prime_n_prime]");
    run_prob_prime_n_prime();
    puts("[prime/prob_prime_n_notrial]");
    run_prob_prime_n_notrial();
    puts("[prime/prob_prime_n_tier]");
    run_prob_prime_n_tier();
    lmmp_global_deinit();
    return 0;
}
