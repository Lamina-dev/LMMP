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

#include "support/perf.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"

static double bench_jacobi_lehmer(mp_size_t n, const bench_options* o) {
    mp_ptr a = alloc_limbs(n), b = alloc_limbs(n);
    fill_random(a, n, 0x120bce34ba89eull + n);
    fill_random(b, n, 0x2cab5423322191ull + n * 3);
    a[n - 1] |= (mp_limb_t)1 << 63;
    b[n - 1] |= (mp_limb_t)1 << 62;
    b[0] |= 1;
    double us;
    BENCH_MEASURE(us, o, bench_sink += (mp_limb_t)lmmp_jacobi_lehmer_(a, n, b, n););
    lmmp_free(a);
    lmmp_free(b);
    return us;
}

static double bench_jacobi_hgcd(mp_size_t n, const bench_options* o) {
    mp_ptr a = alloc_limbs(n), b = alloc_limbs(n);
    fill_random(a, n, 0x120e3489bce1ull + n);
    fill_random(b, n, 0x92cab5432211ull + n * 3);
    a[n - 1] |= (mp_limb_t)1 << 63;
    b[n - 1] |= (mp_limb_t)1 << 62;
    b[0] |= 1;
    double us;
    BENCH_MEASURE(us, o, bench_sink += (mp_limb_t)lmmp_jacobi_hgcd_(a, n, b, n););
    lmmp_free(a);
    lmmp_free(b);
    return us;
}

static double bench_jacobi_dispatch(mp_size_t n, const bench_options* o) {
    mp_ptr a = alloc_limbs(n), b = alloc_limbs(n);
    fill_random(a, n, 0x31415926535897ull + n);
    fill_random(b, n, 0x27182818284590ull + n * 5);
    a[n - 1] |= (mp_limb_t)1 << 63;
    b[n - 1] |= (mp_limb_t)1 << 62;
    b[0] |= 1;
    double us;
    BENCH_MEASURE(us, o, bench_sink += (mp_limb_t)lmmp_jacobi_(a, n, b, n););
    lmmp_free(a);
    lmmp_free(b);
    return us;
}

static void run_small(void) {
    mp_limb_t a1 = 0x123456789abcdef1ULL, b1 = 0xfedcba9876543211ULL;
    mp_limb_t a2[2] = {0x123456789abcdef1ULL, 0x8000000000000001ULL};
    mp_limb_t b2[2] = {0xfedcba9876543211ULL, 0x4000000000000003ULL};
    double us;
    BENCH_MEASURE(us, &bench_default, bench_sink += (mp_limb_t)lmmp_jacobi_11_(a1, b1););
    report_n("jacobi_11", 1, us, 8.0);
    BENCH_MEASURE(us, &bench_default, bench_sink += (mp_limb_t)lmmp_jacobi_22_(a2, b2););
    report_n("jacobi_22", 2, us, 16.0);
}

static void run_lehmer(void) {
    const mp_size_t SZ[] = {4, 16, 64, 128, 256, 1000, 2000};
    for (size_t i = 0; i < ARRAY_SIZE(SZ); ++i) {
        mp_size_t n = SZ[i];
        report_n("jacobi_lehmer", n, bench_jacobi_lehmer(n, &bench_default), n * 8.0);
    }
}

static void run_hgcd(void) {
    const mp_size_t SZ[] = {64, 128, 256, 1000, 2000, 5000, 10000};
    for (size_t i = 0; i < ARRAY_SIZE(SZ); ++i) {
        mp_size_t n = SZ[i];
        report_n("jacobi_hgcd", n, bench_jacobi_hgcd(n, &bench_default), n * 8.0);
    }
}

static void run_dispatch(void) {
    const mp_size_t SZ[] = {4, 16, 64, 128, 256, 1000, 5000};
    for (size_t i = 0; i < ARRAY_SIZE(SZ); ++i) {
        mp_size_t n = SZ[i];
        report_n("jacobi", n, bench_jacobi_dispatch(n, &bench_default), n * 8.0);
    }
}

int main(void) {
    setvbuf(stdout, NULL, _IONBF, 0);
    lmmp_global_init();
    puts("[numth/jacobi/small]");
    run_small();
    puts("[numth/jacobi/lehmer]");
    run_lehmer();
    puts("[numth/jacobi/hgcd]");
    run_hgcd();
    puts("[numth/jacobi/dispatch]");
    run_dispatch();
    lmmp_global_deinit();
    return 0;
}
