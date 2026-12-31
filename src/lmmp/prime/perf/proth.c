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
#include "lmmp/prime.h"
#include "support/perf.h"


/* ---- Proth 形状：N = k*2^t + 1（k<=2^32） ---- */

static mp_size_t proth_limbs(mp_ptr dst, mp_hlimb_t k, mp_hlimb_t t) {
    mp_size_t n = (mp_size_t)t / 64 + 2;
    lmmp_zero(dst, n + 1);
    mp_hlimb_t sh = t % 64;
    dst[t / 64] |= (mp_limb_t)k << sh;
    if (sh != 0) dst[t / 64 + 1] |= (mp_limb_t)k >> (64 - sh);
    dst[0] |= 1;
    while (n > 1 && dst[n - 1] == 0) n--;
    return n;
}

typedef struct {
    mp_ptr a;         /* cnt * stride，元素为 k*2^t+1 */
    mp_hlimb_t ks[8];       /* 各元素的 k */
    mp_size_t nn[8];  /* 各元素规范化 limb 数 */
    mp_size_t stride;
    int cnt;
} ProthPool;

/* want_prime：Proth 素数池（被测函数搜索）；否则试除幸存合数池 */
static ProthPool pool_proth(mp_hlimb_t t, int cnt, bool want_prime) {
    ProthPool p;
    p.stride = (mp_size_t)t / 64 + 3;
    p.cnt = cnt;
    p.a = alloc_limbs((size_t)p.stride * cnt);
    mp_hlimb_t k = 3;
    for (int i = 0; i < cnt; i++) {
        for (;;) {
            mp_size_t nn = proth_limbs(p.a + p.stride * i, k, t);
            bool ok = want_prime ? lmmp_is_proth_prime_(k, (mp_bitcnt_t)t) == 1
                                 : (!lmmp_trialdiv_k2n_pm1_(k, (mp_bitcnt_t)t, 1, 65535) &&
                                    !lmmp_trialdiv_(p.a + p.stride * i, nn, 65535));
            if (ok) break;
            k += 2;
        }
        p.ks[i] = k;
        p.nn[i] = proth_limbs(p.a + p.stride * i, k, t);
        k += 2;
    }
    return p;
}

static double bench_is_proth_prime(mp_hlimb_t t, bool prime_pool, const bench_options *o) {
    if (t < 1) t = 1;  /* is_proth_prime_ 契约 n>0 */
    ProthPool p = pool_proth(t, 8, prime_pool);
    size_t idx = 0;
    double us;
    BENCH_MEASURE(us, o, bench_sink += (mp_limb_t)lmmp_is_proth_prime_(p.ks[idx++ % p.cnt], t););
    lmmp_free(p.a);
    return us;
}

static double bench_prob_prime_n_proth(mp_hlimb_t t, lmmp_prime_effort_t effort, bool prime_pool, const bench_options *o) {
    if (t < 1) t = 1;  /* 同 bench_is_proth_prime：契约 n>0 */
    ProthPool p = pool_proth(t, 8, prime_pool);
    lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(NULL, 0, LMMP_PRIME_CTX_DEFAULT);
    lmmp_prime_n_ctx_set_effort_(ctx, effort);
    size_t idx = 0;
    double us;
    BENCH_MEASURE(us, o,
        bench_sink += (mp_limb_t)lmmp_prob_prime_n_(p.a + p.stride * (idx % p.cnt),
                                            p.nn[idx % p.cnt], ctx);
        idx++;
    );
    lmmp_prime_n_ctx_free_(ctx);
    lmmp_free(p.a);
    return us;
}

/*
    Proth 形状：lmmp_is_proth_prime_ 单梯子定理判决 vs lmmp_prob_prime_n_
    通用分档（同池对照）。素数池 = 分档全轮完整执行的最坏情形（Proth
    路径的收益所在）；合数池 = 试除幸存者，两路径都支付完整梯子，
    用于确认 Proth 路径在合数侧无回归。素数池构造昂贵，仅取 <=16 limb。
*/
static void run_proth(void) {
    const mp_hlimb_t TS[] = {480, 992};
    for (size_t i = 0; i < ARRAY_SIZE(TS); ++i) {
        mp_hlimb_t t = TS[i];
        char buf[64];
        snprintf(buf, sizeof(buf), "is_proth_prime prime(t=%u)", t);
        report(buf, bench_is_proth_prime(t, true, &bench_default), 0);
        snprintf(buf, sizeof(buf), "prob_prime_n s4 proth-prime(t=%u)", t);
        report(buf, bench_prob_prime_n_proth(t, LMMP_PRIME_EFFORT_FAST, true, &bench_default), 0);
    }
    const mp_hlimb_t TC[] = {2016, 4032};
    for (size_t i = 0; i < ARRAY_SIZE(TC); ++i) {
        mp_hlimb_t t = TC[i];
        char buf[64];
        snprintf(buf, sizeof(buf), "is_proth_prime composite(t=%u)", t);
        report(buf, bench_is_proth_prime(t, false, &bench_default), 0);
        snprintf(buf, sizeof(buf), "prob_prime_n s4 proth-composite(t=%u)", t);
        report(buf, bench_prob_prime_n_proth(t, LMMP_PRIME_EFFORT_FAST, false, &bench_default), 0);
    }
}

int main(void) {
    setvbuf(stdout, NULL, _IONBF, 0);
    lmmp_global_init();
    puts("[prime/proth]");
    run_proth();
    lmmp_global_deinit();
    return 0;
}
