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

#include "lmmp/lmmp.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "lmmp/prime.h"
#include "impl/vmem.h"
#include "cases.h"
#include "impl/prime_table.h"
#include "impl/str_conv.h"
#include "impl/tmp_alloc.h"
#include "impl/trialdiv.h"
#include "mparam.h"

#include "lmmp/mprand.h"
#include <stdatomic.h>
#include <stdlib.h>
#include <string.h>

#if defined(LMMP_WINDOWS)
#include <windows.h>
#include <process.h>
#else
#include <pthread.h>
#include <sched.h>
#endif

enum {
    BIG_N = TO_STR_BASEPOW_THRESHOLD > 64 ? TO_STR_BASEPOW_THRESHOLD : 64,
    DECIMAL_CAP = 20 * BIG_N + 8,
    FACTORIAL_N = 65537
};

static void fill_big(mp_ptr a) {
    for (mp_size_t i = 0; i < BIG_N; ++i)
        a[i] = 0x9e3779b97f4a7c15ull * (i + 1) + 0x123456789abcdefull;
    a[BIG_N - 1] |= 1;
}

static mp_size_t big_to_decimal(mp_byte_t *out, mp_srcptr a) {
    return lmmp_to_str_(out, a, BIG_N, 10);
}

static mp_ptr factorial_buffer(mp_size_t n) {
    mp_ptr buffer = calloc(n + 1, sizeof(*buffer));
    if (!buffer)
        abort();
    return buffer;
}

TEST_CASE("global/lifecycle", lifecycle_idempotent) {
    mp_limb_t a[BIG_N], dst[2 * BIG_N], dst_ref[2 * BIG_N];
    mp_byte_t before[DECIMAL_CAP], after[DECIMAL_CAP];
    fill_big(a);

    lmmp_global_init();
    lmmp_global_init();

    mp_size_t len = big_to_decimal(before, a);
    TEST_CHECK(len > BIG_N * 15);
    lmmp_mul_(dst_ref, a, BIG_N, a, BIG_N);

    mp_bitcnt_t bits = 0;
    mp_size_t rn = lmmp_factorial_size_(FACTORIAL_N, &bits);
    mp_ptr fac = factorial_buffer(rn);
    TEST_CHECK(lmmp_factorial_(fac, bits, rn + 1, FACTORIAL_N) > 0);

    lmmp_global_deinit();
    lmmp_global_deinit();
    lmmp_global_init();

    TEST_CHECK(big_to_decimal(after, a) == len && memcmp(after, before, len) == 0);
    lmmp_mul_(dst, a, BIG_N, a, BIG_N);
    TEST_CHECK(memcmp(dst, dst_ref, sizeof(dst)) == 0);

    mp_bitcnt_t bits2 = 0;
    mp_size_t rn2 = lmmp_factorial_size_(FACTORIAL_N, &bits2);
    TEST_CHECK(rn2 == rn && bits2 == bits);
    mp_ptr fac2 = factorial_buffer(rn2);
    TEST_CHECK(lmmp_factorial_(fac2, bits2, rn2 + 1, FACTORIAL_N) > 0);
    TEST_CHECK(rn == rn2 && memcmp(fac, fac2, (rn + 1) * sizeof(*fac)) == 0);
    free(fac2);
    free(fac);
}

TEST_CASE("global/lifecycle", user_allocation_ownership) {
    mp_ptr live = lmmp_alloc(2 * sizeof(*live));
    TEST_CHECK(live != NULL);
    live[0] = 87;
    live[1] = 23;
    live = lmmp_realloc(live, 3 * sizeof(*live));
    TEST_CHECK(live != NULL);
    TEST_CHECK(live[0] == 87 && live[1] == 23);

    lmmp_strong_rng_t* rng = lmmp_strong_rng_init_(2, 43);
    lmmp_strong_rng_extend_(rng, 3);
    lmmp_hgcd_matrix_t matrix;
    lmmp_hgcd_matrix_init_(&matrix, 16);
    lmmp_hgcd_matrix_free_(&matrix);
    lmmp_strong_rng_free_(rng);

    mp_limb_t a[BIG_N], dst[2 * BIG_N];
    mp_byte_t decimal[DECIMAL_CAP];
    fill_big(a);
    const mp_size_t length = big_to_decimal(decimal, a);
    lmmp_mul_(dst, a, BIG_N, a, BIG_N);

    lmmp_global_deinit();
    TEST_CHECK(live[0] == 87 && live[1] == 23);
    lmmp_free(live);
    lmmp_global_init();
    TEST_CHECK_EQ(big_to_decimal(decimal, a), length);
}

TEST_CASE("global/lifecycle", temp_pool_reuse) {
    enum { PARENT = 512 * 1024, CHILD = 192 * 1024 };
    lmmp_global_deinit();
    lmmp_global_init();

    TEMP_DECL;
    mp_byte_t* parent = TALLOC_TYPE(PARENT, mp_byte_t);
    parent[0] = 37;
    parent[PARENT - 1] = 61;

    uintptr_t first;
    {
        lmmp_temp_marker_t child_scope = {0};
        mp_byte_t* child = lmmp_temp_alloc(&child_scope, CHILD);
        first = (uintptr_t)child;
        TEST_CHECK(first >= (uintptr_t)parent + PARENT && first < (uintptr_t)parent + PARENT + 64);
        child[CHILD - 1] = 51;
        lmmp_temp_release(&child_scope);
    }
    {
        lmmp_temp_marker_t child_scope = {0};
        mp_byte_t* child = lmmp_temp_alloc(&child_scope, CHILD);
        TEST_CHECK_EQ((uintptr_t)child, first);
        child[CHILD - 1] = 71;
        lmmp_temp_release(&child_scope);
    }
    TEST_CHECK(parent[0] == 37 && parent[PARENT - 1] == 61);
    TEMP_FREE;
}

TEST_CASE("global/lifecycle", temp_pool_growth_and_shrink) {
    enum { PARENT = 4 * 1024 * 1024, CHILD = 5 * 1024 * 1024 };
    lmmp_global_deinit();
    lmmp_global_init();

    uintptr_t tail = 0;
    for (int round = 0; round < 2; ++round) {
        TEMP_DECL;
        mp_byte_t* parent = TALLOC_TYPE(PARENT, mp_byte_t);
        parent[PARENT - 1] = 47;
        {
            lmmp_temp_marker_t child_scope = {0};
            mp_byte_t* child = lmmp_temp_alloc(&child_scope, CHILD);
            const uintptr_t child_address = (uintptr_t)child;
            const uintptr_t parent_end = (uintptr_t)parent + PARENT;
            bool runs_together = child_address >= parent_end && child_address < parent_end + 64;
            TEST_CHECK_EQ(runs_together, round == 1);
            child[CHILD - 1] = 59;
            tail = (uintptr_t)(child + CHILD - 1);
            TEST_CHECK_EQ(child[CHILD - 1], 59);
            lmmp_temp_release(&child_scope);
        }
        TEST_CHECK_EQ(parent[PARENT - 1], 47);
        TEMP_FREE;
    }

    for (int round = 0; round < 32; ++round) {
        TEMP_DECL;
        mp_byte_t* small_block = TALLOC_TYPE(32, mp_byte_t);
        small_block[31] = 83;
        TEST_CHECK_EQ(small_block[31], 83);
        TEMP_FREE;
    }
#if defined(LMMP_WINDOWS)
    MEMORY_BASIC_INFORMATION info;
    TEST_CHECK(VirtualQuery((const void*)tail, &info, sizeof(info)) == sizeof(info));
    TEST_CHECK_EQ(info.State, MEM_RESERVE);
#else
    (void)tail;
#endif
    {
        TEMP_DECL;
        mp_byte_t* work = TALLOC_TYPE(PARENT + CHILD, mp_byte_t);
        work[PARENT + CHILD - 1] = 103;
        TEST_CHECK_EQ(work[PARENT + CHILD - 1], 103);
        TEMP_FREE;
    }

    lmmp_global_deinit();
    lmmp_global_init();
}

TEST_CASE("global/lifecycle", temp_overflow_reuse) {
    enum { MIB = 1024 * 1024 };
    lmmp_global_deinit();
    lmmp_global_init();

    TEMP_DECL;
    mp_byte_t* parent = TALLOC_TYPE(MIB, mp_byte_t);
    parent[MIB - 1] = 31;
    lmmp_temp_marker_t child_scope = {0};
    mp_byte_t* child = lmmp_temp_alloc(&child_scope, 8 * MIB);
    const uintptr_t child_addr = (uintptr_t)child;
    child[8 * MIB - 1] = 53;
    lmmp_temp_marker_t grandchild_scope = {0};
    mp_byte_t* grandchild = lmmp_temp_alloc(&grandchild_scope, 9 * MIB);
    const uintptr_t grandchild_addr = (uintptr_t)grandchild;
    TEST_CHECK(grandchild_addr != child_addr);
    grandchild[9 * MIB - 1] = 71;
    lmmp_temp_release(&grandchild_scope);
    TEST_CHECK_EQ(child[8 * MIB - 1], 53);
    lmmp_temp_release(&child_scope);

#if defined(LMMP_WINDOWS)
    MEMORY_BASIC_INFORMATION info;
    TEST_CHECK(VirtualQuery((const void*)child_addr, &info, sizeof(info)) == sizeof(info));
    TEST_CHECK_EQ(info.State, MEM_FREE);
    TEST_CHECK(VirtualQuery((const void*)grandchild_addr, &info, sizeof(info)) == sizeof(info));
    TEST_CHECK_EQ(info.State, MEM_COMMIT);
#endif

    mp_byte_t* independent = lmmp_temp_alloc_independent(8 * MIB);
    TEST_CHECK((uintptr_t)independent != grandchild_addr);
    lmmp_temp_free_independent(independent);

    mp_byte_t* smaller = lmmp_temp_alloc(&child_scope, 8 * MIB);
    TEST_CHECK_EQ((uintptr_t)smaller, grandchild_addr);
    smaller[8 * MIB - 1] = 83;
    lmmp_temp_release(&child_scope);
    mp_byte_t* restored = lmmp_temp_alloc(&child_scope, 9 * MIB);
    TEST_CHECK_EQ((uintptr_t)restored, grandchild_addr);
    restored[9 * MIB - 1] = 97;
    lmmp_temp_release(&child_scope);

    mp_byte_t* larger = lmmp_temp_alloc(&child_scope, 10 * MIB);
    const uintptr_t larger_addr = (uintptr_t)larger;
    larger[10 * MIB - 1] = 101;
    lmmp_temp_release(&child_scope);
    mp_byte_t* reused = lmmp_temp_alloc(&child_scope, 10 * MIB);
    TEST_CHECK_EQ((uintptr_t)reused, larger_addr);
    TEST_CHECK_EQ(parent[MIB - 1], 31);
    lmmp_temp_release(&child_scope);
    TEMP_FREE;
#if defined(LMMP_WINDOWS)
    TEST_CHECK(VirtualQuery((const void*)larger_addr, &info, sizeof(info)) == sizeof(info));
    TEST_CHECK(info.State != MEM_COMMIT);
#endif

    lmmp_global_deinit();
    lmmp_global_init();
}

TEST_CASE("global/lifecycle", small_temp_blocks_share_page) {
    unsigned char* first = lmmp_temp_alloc_independent(17);
    unsigned char* second = lmmp_temp_alloc_independent(31);
    uintptr_t start = (uintptr_t)first;
    TEST_CHECK((uintptr_t)second > start && (uintptr_t)second - start < lmmp_vmem_page_size);
    second[30] = 61;
    lmmp_temp_free_independent(first);

    unsigned char* third = lmmp_temp_alloc_independent(29);
    uintptr_t tail = (uintptr_t)third;
    lmmp_temp_free_independent(third);
    third = lmmp_temp_alloc_independent(29);
    TEST_CHECK_EQ((uintptr_t)third, tail);
    TEST_CHECK_EQ(second[30], 61);
    lmmp_temp_free_independent(second);
    lmmp_temp_free_independent(third);

    unsigned char* reused = lmmp_temp_alloc_independent(17);
    TEST_CHECK_EQ((uintptr_t)reused, start);
    lmmp_temp_free_independent(reused);

    lmmp_global_deinit();
    {
        TEMP_DECL;
        unsigned char* outer = TALLOC_TYPE(17, unsigned char);
        lmmp_temp_marker_t child = {0};
        unsigned char* inner = lmmp_temp_alloc(&child, 31);
        TEST_CHECK((uintptr_t)inner > (uintptr_t)outer &&
                   (uintptr_t)inner - (uintptr_t)outer < lmmp_vmem_page_size);
        lmmp_temp_release(&child);
        TEMP_FREE;
    }
    lmmp_global_init();

    TEMP_DECL;
    unsigned char* pooled = TALLOC_TYPE(17, unsigned char);
    pooled[16] = 83;
    TEST_CHECK_EQ(pooled[16], 83);
#if defined(LMMP_WINDOWS)
    MEMORY_BASIC_INFORMATION info;
    TEST_CHECK(VirtualQuery(pooled, &info, sizeof(info)) == sizeof(info));
    TEST_CHECK_EQ(info.State, MEM_COMMIT);
    TEST_CHECK_EQ(info.RegionSize, lmmp_vmem_page_size);
#endif
    TEMP_FREE;
}

TEST_CASE("global/lifecycle", independent_cache_reuse_and_eviction) {
    enum { KIB = 1024 };
    lmmp_global_deinit();
    lmmp_global_init();

    /* 多块并发非 LIFO 释放后按最小够用尺寸复用 */
    mp_byte_t* b0 = lmmp_temp_alloc_independent(24 * KIB);
    mp_byte_t* b1 = lmmp_temp_alloc_independent(49 * KIB);
    mp_byte_t* b2 = lmmp_temp_alloc_independent(50 * KIB);
    mp_byte_t* b3 = lmmp_temp_alloc_independent(100 * KIB);
    b0[24 * KIB - 1] = 11;
    b1[49 * KIB - 1] = 22;
    b2[50 * KIB - 1] = 33;
    b3[100 * KIB - 1] = 44;

    const uintptr_t p0 = (uintptr_t)b0;
    const uintptr_t p1 = (uintptr_t)b1;
    const uintptr_t p2 = (uintptr_t)b2;
    const uintptr_t p3 = (uintptr_t)b3;
    lmmp_temp_free_independent(b2);
    lmmp_temp_free_independent(b0);
    lmmp_temp_free_independent(b3);
    lmmp_temp_free_independent(b1);

    mp_byte_t* r0 = lmmp_temp_alloc_independent(24 * KIB);
    mp_byte_t* r1 = lmmp_temp_alloc_independent(49 * KIB);
    mp_byte_t* r2 = lmmp_temp_alloc_independent(50 * KIB);
    mp_byte_t* r3 = lmmp_temp_alloc_independent(100 * KIB);
    TEST_CHECK_EQ((uintptr_t)r0, p0);
    TEST_CHECK((uintptr_t)r1 == p1 || (uintptr_t)r1 == p2);
    TEST_CHECK((uintptr_t)r2 == p1 || (uintptr_t)r2 == p2);
    TEST_CHECK((uintptr_t)r1 != (uintptr_t)r2);
    TEST_CHECK_EQ((uintptr_t)r3, p3);
    lmmp_temp_free_independent(r0);
    lmmp_temp_free_independent(r1);
    lmmp_temp_free_independent(r2);
    lmmp_temp_free_independent(r3);

    /* 老化淘汰：连续多次不同尺寸请求后，长期未命中的大块被归还给 OS */
    mp_byte_t* big = lmmp_temp_alloc_independent(2048 * KIB);
    const uintptr_t pbig = (uintptr_t)big;
    big[2048 * KIB - 1] = 77;
    lmmp_temp_free_independent(big);
    for (int i = 0; i < 70; ++i) {
        mp_byte_t* tmp = lmmp_temp_alloc_independent(24 * KIB);
        tmp[24 * KIB - 1] = (mp_byte_t)i;
        lmmp_temp_free_independent(tmp);
    }
#if defined(LMMP_WINDOWS)
    MEMORY_BASIC_INFORMATION info;
    TEST_CHECK(VirtualQuery((const void*)pbig, &info, sizeof(info)) == sizeof(info));
    TEST_CHECK_EQ(info.State, MEM_FREE);
#else
    (void)pbig;
#endif

    lmmp_global_deinit();
#if defined(LMMP_WINDOWS)
    TEST_CHECK(VirtualQuery((const void*)p0, &info, sizeof(info)) == sizeof(info));
    TEST_CHECK_EQ(info.State, MEM_FREE);
    TEST_CHECK(VirtualQuery((const void*)p3, &info, sizeof(info)) == sizeof(info));
    TEST_CHECK_EQ(info.State, MEM_FREE);
#endif

    /* 未初始化状态下大独立块释放即归还 OS */
    mp_byte_t* uninit = lmmp_temp_alloc_independent(64 * KIB);
    uninit[64 * KIB - 1] = 99;
    lmmp_temp_free_independent(uninit);
#if defined(LMMP_WINDOWS)
    TEST_CHECK(VirtualQuery((const void*)uninit, &info, sizeof(info)) == sizeof(info));
    TEST_CHECK_EQ(info.State, MEM_FREE);
#endif
    lmmp_global_init();
}

TEST_CASE("global/lifecycle", decimal_small_layers_share_page) {
    lmmp_global_deinit();
    lmmp_global_init();

    int top;
    mp_basepow_t* pow = lmmp_dec_pow_table_(32, &top);
    TEST_CHECK_EQ(top, 5);
    mp_ptr first = pow[0].p;
    const mp_limb_t value = first[0];
    for (int i = 1; i <= top; ++i) {
        TEST_CHECK((uintptr_t)pow[i].p > (uintptr_t)pow[i - 1].p);
        TEST_CHECK((uintptr_t)pow[i].p - (uintptr_t)first < lmmp_vmem_page_size);
    }
    pow = lmmp_dec_pow_table_(1u << 13, &top);
    TEST_CHECK_EQ(top, 13);
    TEST_CHECK(pow[0].p == first && pow[0].p[0] == value);
    lmmp_global_deinit();
    lmmp_global_init();
}

typedef struct {
    mp_srcptr input;
    const mp_byte_t *decimal;
    mp_size_t len, rn;
    mp_bitcnt_t bits;
    bool pass;
    void* remote;
    mp_byte_t* remote_small;
    mp_byte_t* returned;
    mp_byte_t* returned_small;
    mp_byte_t* returned_unregistered;
} thread_case;

#if defined(LMMP_WINDOWS)
static unsigned __stdcall thread_worker(void *arg) {
#else
static void *thread_worker(void *arg) {
#endif
    thread_case *test = arg;
    lmmp_global_init();

    mp_byte_t decimal[DECIMAL_CAP];
    bool match = big_to_decimal(decimal, test->input) == test->len &&
                 memcmp(decimal, test->decimal, test->len) == 0;
    mp_bitcnt_t bits = 0;
    mp_size_t rn = lmmp_factorial_size_(FACTORIAL_N, &bits);
    mp_ptr fac = factorial_buffer(rn);
    test->pass = match && rn == test->rn && bits == test->bits &&
                 lmmp_factorial_(fac, bits, rn + 1, FACTORIAL_N) > 0;
    free(fac);
    const mp_limb_t prime = 4294967291ULL;
    lmmp_prime_int_table_init_(FACTORIAL_N + 100000);
    test->pass = test->pass && !lmmp_trialdiv_(&prime, 1, 65535) && lmmp_is_prime_table_(FACTORIAL_N) == 1;
    lmmp_free(test->remote);
    test->remote_small = lmmp_realloc(test->remote_small, 18);
    test->pass = test->pass && test->remote_small != NULL && test->remote_small[0] == 47;
    lmmp_free(test->remote_small);
    test->returned = lmmp_alloc(1024 * 1024);
    test->returned[0] = 31;
    test->returned_small = lmmp_alloc(24);
    test->returned_small[0] = 43;

    lmmp_global_deinit();
    /* 共享表：主线程仍持引用，本线程注销后表仍可读。 */
    test->pass = test->pass && lmmp_is_prime_table_(FACTORIAL_N) == 1;
    test->returned_unregistered = lmmp_alloc(12);
    test->returned_unregistered[0] = 61;
    return 0;
}

TEST_CASE("global/thread", thread_isolation) {
    enum { WORKERS = 4 };
    lmmp_global_init(); /* 主线程持引用：worker 全部注销后共享表仍存活。 */
    mp_limb_t a[BIG_N];
    mp_byte_t expected[DECIMAL_CAP], decimal[DECIMAL_CAP];
    fill_big(a);
    mp_size_t len = big_to_decimal(expected, a);
    mp_bitcnt_t bits = 0;
    mp_size_t rn = lmmp_factorial_size_(FACTORIAL_N, &bits);
    lmmp_prime_int_table_init_(FACTORIAL_N);
    thread_case cases[WORKERS];
#if defined(LMMP_WINDOWS)
    HANDLE workers[WORKERS];
#else
    pthread_t workers[WORKERS];
#endif
    size_t started = 0;
    for (; started < WORKERS; ++started) {
        cases[started] = (thread_case){
            .input = a, .decimal = expected, .len = len, .rn = rn, .bits = bits,
            .remote = lmmp_alloc(1024 * 1024),
            .remote_small = lmmp_alloc(17)
        };
        cases[started].remote_small[0] = 47;
#if defined(LMMP_WINDOWS)
        workers[started] = (HANDLE)_beginthreadex(NULL, 0, thread_worker, &cases[started], 0, NULL);
        if (!workers[started]) {
            lmmp_free(cases[started].remote);
            lmmp_free(cases[started].remote_small);
            break;
        }
#else
        if (pthread_create(&workers[started], NULL, thread_worker, &cases[started]) != 0) {
            lmmp_free(cases[started].remote);
            lmmp_free(cases[started].remote_small);
            break;
        }
#endif
    }
    TEST_CHECK_EQ(started, WORKERS);

    for (int repeat = 0; repeat < 8; ++repeat)
        TEST_CHECK(big_to_decimal(decimal, a) == len && memcmp(decimal, expected, len) == 0);

    for (size_t i = 0; i < started; ++i) {
#if defined(LMMP_WINDOWS)
        if (WaitForSingleObject(workers[i], INFINITE) != WAIT_OBJECT_0)
            abort();
        CloseHandle(workers[i]);
#else
        if (pthread_join(workers[i], NULL) != 0)
            abort();
#endif
        TEST_CHECK_MSG(cases[i].pass, "worker thread result mismatch");
        TEST_CHECK(cases[i].returned != NULL && cases[i].returned[0] == 31);
        TEST_CHECK(cases[i].returned_small != NULL && cases[i].returned_small[0] == 43);
        TEST_CHECK(cases[i].returned_unregistered != NULL && cases[i].returned_unregistered[0] == 61);
        lmmp_free(cases[i].returned);
        lmmp_free(cases[i].returned_small);
        lmmp_free(cases[i].returned_unregistered);
    }
    TEST_CHECK(lmmp_is_prime_table_(FACTORIAL_N) == 1);
    TEST_CHECK(big_to_decimal(decimal, a) == len && memcmp(decimal, expected, len) == 0);
}

/* 并发首建：多线程同时触发三表构建，锁内 double-check 保证只建一次、结果一致。 */
typedef struct {
    _Atomic unsigned ready;
    _Atomic bool released;
} concurrent_start;

typedef struct {
    mp_srcptr input;
    const mp_byte_t* decimal;
    mp_size_t len;
    concurrent_start* start;
    bool pass;
} concurrent_case;

static void yield_thread(void) {
#if defined(LMMP_WINDOWS)
    SwitchToThread();
#else
    sched_yield();
#endif
}

#if defined(LMMP_WINDOWS)
static unsigned __stdcall concurrent_worker(void* arg) {
#else
static void* concurrent_worker(void* arg) {
#endif
    concurrent_case* t = arg;
    lmmp_global_init();
    atomic_fetch_add_explicit(&t->start->ready, 1, memory_order_relaxed);
    while (!atomic_load_explicit(&t->start->released, memory_order_acquire))
        yield_thread();

    char decimal[DECIMAL_CAP];
    bool ok = lmmp_to_decimal_(decimal, t->input, BIG_N) == t->len &&
              memcmp(decimal, t->decimal, t->len) == 0;
    /* 位图：各线程竞争同一上界的首次构建。 */
    lmmp_prime_int_table_init_(FACTORIAL_N + 100000);
    ok = ok && lmmp_is_prime_table_(FACTORIAL_N) == 1;
    ok = ok && lmmp_is_prime_table_(65537) == 1;
    /* 试除：大素数不被小素数整除。 */
    const mp_limb_t prime = 4294967291ULL;
    ok = ok && !lmmp_trialdiv_(&prime, 1, 65535);
    /* 幂表：并发跨层构建。 */
    int top;
    mp_basepow_t* pow = lmmp_dec_pow_table_(1u << 13, &top);
    ok = ok && top == 13 && pow[top].p != NULL && pow[top].np == 5647 &&
         pow[top].zeros == 2432 && pow[top].digits == 155648;
    t->pass = ok;
    lmmp_global_deinit();
    return 0;
}

TEST_CASE("global/thread", concurrent_first_build) {
    enum { WORKERS = 8 };
    lmmp_global_init();
    /* 先释放共享表，使各线程从零并发首建。 */
    lmmp_global_deinit();
    lmmp_global_init();

    mp_limb_t a[BIG_N];
    mp_byte_t expected[DECIMAL_CAP];
    fill_big(a);
    mp_size_t len = big_to_decimal(expected, a);
    for (mp_size_t i = 0; i < len; ++i)
        expected[i] += '0';
    concurrent_start start = {0};
    concurrent_case cases[WORKERS];
#if defined(LMMP_WINDOWS)
    HANDLE workers[WORKERS];
#else
    pthread_t workers[WORKERS];
#endif
    size_t started = 0;
    for (; started < WORKERS; ++started) {
        cases[started] = (concurrent_case){.input = a, .decimal = expected, .len = len, .start = &start};
#if defined(LMMP_WINDOWS)
        workers[started] = (HANDLE)_beginthreadex(NULL, 0, concurrent_worker, &cases[started], 0, NULL);
        if (!workers[started]) break;
#else
        if (pthread_create(&workers[started], NULL, concurrent_worker, &cases[started]) != 0) break;
#endif
    }
    while (atomic_load_explicit(&start.ready, memory_order_relaxed) != started)
        yield_thread();
    atomic_store_explicit(&start.released, true, memory_order_release);
    for (size_t i = 0; i < started; ++i) {
#if defined(LMMP_WINDOWS)
        if (WaitForSingleObject(workers[i], INFINITE) != WAIT_OBJECT_0) abort();
        CloseHandle(workers[i]);
#else
        if (pthread_join(workers[i], NULL) != 0) abort();
#endif
        TEST_CHECK_MSG(cases[i].pass, "concurrent first build mismatch");
    }
    TEST_CHECK_EQ(started, WORKERS);
    if (started == 0) return;
    /* 主线程仍持引用，表存活且结果一致。 */
    TEST_CHECK(lmmp_is_prime_table_(FACTORIAL_N) == 1);
    char decimal[DECIMAL_CAP];
    TEST_CHECK(lmmp_to_decimal_(decimal, a, BIG_N) == len && memcmp(decimal, expected, len) == 0);
}

void test_lifecycle(void) {
    TEST_RUN("global/lifecycle", lifecycle_idempotent);
    TEST_RUN("global/lifecycle", user_allocation_ownership);
    TEST_RUN("global/lifecycle", temp_pool_reuse);
    TEST_RUN("global/lifecycle", temp_pool_growth_and_shrink);
    TEST_RUN("global/lifecycle", temp_overflow_reuse);
    TEST_RUN("global/lifecycle", small_temp_blocks_share_page);
    TEST_RUN("global/lifecycle", independent_cache_reuse_and_eviction);
    TEST_RUN("global/lifecycle", decimal_small_layers_share_page);
    TEST_RUN("global/thread", thread_isolation);
    TEST_RUN("global/thread", concurrent_first_build);
}
