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

#include <stddef.h>

#include "impl/lmmp_macro.h"
#include "impl/tmp_alloc.h"
#include "impl/vmem.h"


enum {
    TEMP_MIN_RESERVATION = 8 * 1024 * 1024,
    TEMP_SHRINK_ROUNDS = 16,
    TEMP_IND_CACHE_MAX = 8,
    TEMP_IND_IDLE_LIMIT = 64
};

typedef struct lmmp_temp_block {
    struct lmmp_temp_block* next;
    size_t bytes;
} temp_block_t;

/* temp_span 以 LMMP_MAX_ALIGN-1 作掩码向上取整，要求其为 2 的幂；
   _Alignas(LMMP_MAX_ALIGN) 的块须能容纳任意标准类型。 */
LMMP_STATIC_ASSERT(sizeof(temp_block_t) % LMMP_MAX_ALIGN == 0, "TEMP block alignment");
LMMP_STATIC_ASSERT(LMMP_MAX_ALIGN > 0 && (LMMP_MAX_ALIGN & (LMMP_MAX_ALIGN - 1)) == 0,
                   "LMMP_MAX_ALIGN must be a power of two");
LMMP_STATIC_ASSERT(LMMP_MAX_ALIGN >= _Alignof(max_align_t), "LMMP_MAX_ALIGN must cover max_align_t");

typedef struct {
    size_t capacity;
    _Alignas(LMMP_MAX_ALIGN) temp_block_t block;
} temp_mapping_t;

typedef struct {
    temp_mapping_t* mapping;
    size_t capacity;
    unsigned age;
} temp_ind_slot_t;

typedef struct {
    lmmp_vmem_t map;
    lmmp_temp_marker_t* active;
    temp_mapping_t* spare;
    size_t committed, used, spilled;
    size_t grow_to;
    mp_byte_t* small_page;
    size_t small_used, small_live;
    size_t independent_live;
    temp_ind_slot_t ind_cache[TEMP_IND_CACHE_MAX];
    unsigned ind_count;
    unsigned low_rounds;
    bool enabled, used_upper_half;
} temp_pool_t;

static LMMP_THREAD_LOCAL temp_pool_t pool;

#if LMMP_DEBUG_MEMORY_CHECK == 1
static const unsigned long long tail_tag = 0x6fc1851e9df43b7aULL;
static const size_t span_tag = 0x923ab75ee509cf1bULL;

typedef struct {
    size_t bytes;
    size_t tag;
} temp_footer_t;

#define TEMP_EXTRA (sizeof(tail_tag) + sizeof(temp_footer_t))
#else
#define TEMP_EXTRA 0
#endif

static size_t temp_add(size_t a, size_t b) {
    if (a > SIZE_MAX - b)
        lmmp_mem_oom(SIZE_MAX);
    return a + b;
}

static size_t temp_span(size_t bytes) {
    const size_t mask = LMMP_MAX_ALIGN - 1;
    return temp_add(LMMP_MAX(bytes, 1), TEMP_EXTRA + mask) & ~mask;
}

#if LMMP_DEBUG_MEMORY_CHECK == 1
static void temp_boundary_error(void) {
    lmmp_abort(LMMP_ERROR_OUT_OF_BOUNDS, "Overwritten temporary memory boundary", __func__, __LINE__);
}

static void temp_write(mp_byte_t* data, size_t bytes, size_t span) {
    memcpy(data + bytes, &tail_tag, sizeof(tail_tag));
    const temp_footer_t footer = {bytes, span ^ span_tag};
    memcpy(data + span - sizeof(footer), &footer, sizeof(footer));
}

static void temp_check(const mp_byte_t* begin, const mp_byte_t* end) {
    while (end != begin) {
        const size_t remaining = (size_t)(end - begin);
        if (remaining < TEMP_EXTRA)
            temp_boundary_error();
        temp_footer_t footer;
        memcpy(&footer, end - sizeof(footer), sizeof(footer));
        const size_t span = footer.tag ^ span_tag;
        if (span > remaining || span < TEMP_EXTRA || span % LMMP_MAX_ALIGN || footer.bytes > span - TEMP_EXTRA)
            temp_boundary_error();
        end -= span;
        unsigned long long tag;
        memcpy(&tag, end + footer.bytes, sizeof(tag));
        if (tag != tail_tag)
            temp_boundary_error();
    }
}
#endif

static size_t temp_ind_capacity(size_t needed) {
    const size_t page = lmmp_vmem_page_size;
    const size_t aligned = lmmp_vmem_page_span(needed);
    size_t pow2 = page;
    while (pow2 <= aligned >> 1)
        pow2 <<= 1;
    const size_t step = LMMP_MAX(pow2 >> 2, page);
    const size_t mask = step - 1;
    if (aligned > SIZE_MAX - mask)
        return aligned;
    return (aligned + mask) & ~mask;
}

static temp_mapping_t* temp_ind_cache_take(temp_pool_t* ctx, size_t needed) {
    if (!ctx->enabled || ctx->ind_count == 0)
        return NULL;
    const size_t slack = 4 * lmmp_vmem_page_size;
    const size_t max_fit = (needed <= (SIZE_MAX - slack) / 2) ? (2 * needed + slack) : SIZE_MAX;
    unsigned best = ctx->ind_count;
    for (unsigned i = 0; i < ctx->ind_count;) {
        temp_ind_slot_t* slot = &ctx->ind_cache[i];
        if (slot->capacity >= needed && slot->capacity <= max_fit &&
            (best == ctx->ind_count || slot->capacity < ctx->ind_cache[best].capacity)) {
            best = i;
        }
        ++i;
    }
    temp_mapping_t* result = NULL;
    if (best < ctx->ind_count) {
        result = ctx->ind_cache[best].mapping;
        ctx->ind_cache[best] = ctx->ind_cache[--ctx->ind_count];
    }
    /* 老化未命中的独立块，避免偶发大申请长期滞留。 */
    for (unsigned i = 0; i < ctx->ind_count;) {
        if (++ctx->ind_cache[i].age >= TEMP_IND_IDLE_LIMIT) {
            lmmp_free_hardware(ctx->ind_cache[i].mapping, ctx->ind_cache[i].capacity);
            ctx->ind_cache[i] = ctx->ind_cache[--ctx->ind_count];
        } else {
            ++i;
        }
    }
    return result;
}

static void temp_ind_cache_put(temp_pool_t* ctx, temp_mapping_t* mapping) {
    if (!ctx->enabled) {
        lmmp_free_hardware(mapping, mapping->capacity);
        return;
    }
    if (ctx->ind_count < TEMP_IND_CACHE_MAX) {
        ctx->ind_cache[ctx->ind_count++] = (temp_ind_slot_t){mapping, mapping->capacity, 0};
        return;
    }
    unsigned victim = 0;
    for (unsigned i = 1; i < ctx->ind_count; ++i) {
        if (ctx->ind_cache[i].age > ctx->ind_cache[victim].age ||
            (ctx->ind_cache[i].age == ctx->ind_cache[victim].age &&
             ctx->ind_cache[i].capacity < ctx->ind_cache[victim].capacity)) {
            victim = i;
        }
    }
    lmmp_free_hardware(ctx->ind_cache[victim].mapping, ctx->ind_cache[victim].capacity);
    ctx->ind_cache[victim] = (temp_ind_slot_t){mapping, mapping->capacity, 0};
}

static void temp_drop_ind_cache(temp_pool_t* ctx) {
    for (unsigned i = 0; i < ctx->ind_count; ++i)
        lmmp_free_hardware(ctx->ind_cache[i].mapping, ctx->ind_cache[i].capacity);
    ctx->ind_count = 0;
}

static temp_block_t* temp_alloc_block(temp_pool_t* ctx, size_t bytes, size_t span, bool use_spare) {
    const size_t size = temp_add(sizeof(temp_block_t), span);
    const size_t page = lmmp_vmem_page_size;
    temp_block_t* block;
    if (size <= page - ctx->small_used) {
        if (ctx->small_page == NULL)
            ctx->small_page = lmmp_alloc_hardware(page);
        block = (temp_block_t*)(ctx->small_page + ctx->small_used);
        ctx->small_used += size;
        ++ctx->small_live;
    } else {
        const size_t needed = temp_add(offsetof(temp_mapping_t, block), size);
        temp_mapping_t* mapping = NULL;
        if (use_spare) {
            mapping = ctx->spare;
            ctx->spare = NULL;
            if (mapping != NULL && mapping->capacity < needed) {
                lmmp_free_hardware(mapping, mapping->capacity);
                mapping = NULL;
            }
        } else {
            mapping = temp_ind_cache_take(ctx, needed);
        }
        if (mapping == NULL) {
            const size_t capacity = use_spare ? lmmp_vmem_page_span(needed) : temp_ind_capacity(needed);
            mapping = lmmp_alloc_hardware(capacity);
            mapping->capacity = capacity;
        }
        block = &mapping->block;
    }
    block->bytes = bytes;
#if LMMP_DEBUG_MEMORY_CHECK == 1
    temp_write((mp_byte_t*)(block + 1), bytes, span);
#endif
    return block;
}

static void temp_drop_small_page(temp_pool_t* ctx) {
    if (ctx->small_page != NULL) {
        lmmp_free_hardware(ctx->small_page, lmmp_vmem_page_size);
        ctx->small_page = NULL;
    }
}

static void temp_release_block(temp_pool_t* ctx, temp_block_t* block, bool keep_spare, bool independent) {
    const size_t span = temp_span(block->bytes);
#if LMMP_DEBUG_MEMORY_CHECK == 1
    const mp_byte_t* data = (const mp_byte_t*)(block + 1);
    temp_check(data, data + span);
#endif
    const size_t size = sizeof(*block) + span;
    const uintptr_t offset = (uintptr_t)block - (uintptr_t)ctx->small_page;
    if (ctx->small_page == NULL || offset >= lmmp_vmem_page_size) {
        temp_mapping_t* mapping = (temp_mapping_t*)((mp_byte_t*)block - offsetof(temp_mapping_t, block));
        if (independent) {
            temp_ind_cache_put(ctx, mapping);
            return;
        }
        if (keep_spare && (ctx->spare == NULL || mapping->capacity > ctx->spare->capacity)) {
            temp_mapping_t* previous = ctx->spare;
            ctx->spare = mapping;
            mapping = previous;
        }
        if (mapping != NULL)
            lmmp_free_hardware(mapping, mapping->capacity);
        return;
    }

    // 尾部可立即复用。中间留下的空隙在整页用空后一起回收。
    if (offset + size == ctx->small_used)
        ctx->small_used = offset;
    if (--ctx->small_live == 0) {
        ctx->small_used = 0;
        if (!ctx->enabled && ctx->active == NULL)
            temp_drop_small_page(ctx);
    }
}

void* lmmp_temp_alloc_independent(size_t bytes) {
    temp_block_t* block = temp_alloc_block(&pool, bytes, temp_span(bytes), false);
    ++pool.independent_live;
    return block + 1;
}

void lmmp_temp_free_independent(void* ptr) {
    if (ptr != NULL) {
        temp_release_block(&pool, (temp_block_t*)ptr - 1, false, true);
        --pool.independent_live;
    }
}

void lmmp_temp_init(void) {
    pool.enabled = true;
}

void lmmp_temp_deinit(void) {
    if (pool.active != NULL || pool.independent_live != 0)
        lmmp_abort(LMMP_ERROR_MEMORY_LEAK, "Temporary allocations are still active", __func__, __LINE__);
    if (pool.map.data != NULL)
        lmmp_vmem_release(pool.map);
    temp_drop_ind_cache(&pool);
    temp_drop_small_page(&pool);
    pool = (temp_pool_t){0};
}

/**
 * @brief 准备更大的保留区。只能在旧池没有活动内存时调用。
 */
static bool temp_reserve(temp_pool_t* ctx, size_t needed) {
    const size_t minimum = lmmp_vmem_page_span(LMMP_MAX(needed, TEMP_MIN_RESERVATION));
    const size_t old = ctx->map.reserved;
    const size_t capacity = old <= SIZE_MAX / 2 ? LMMP_MAX(minimum, old * 2) : minimum;
    lmmp_vmem_t map;
    if (!lmmp_vmem_map(&map, capacity, false) &&
        (capacity == minimum || !lmmp_vmem_map(&map, minimum, false)))
        return false;
    if (ctx->map.data != NULL)
        lmmp_vmem_release(ctx->map);
    ctx->map = map;
    ctx->committed = 0;
    ctx->low_rounds = 0;
    return true;
}

static bool temp_grow(temp_pool_t* ctx, size_t end) {
    if (end > ctx->map.reserved) {
        if (ctx->used != 0 || ctx->spilled != 0 || !temp_reserve(ctx, end))
            return false;
    }
    // 只提交到本次请求末尾所在页，不做几何超额提交。
    const size_t needed = lmmp_vmem_page_span(end);
    mp_byte_t* start = ctx->map.data + ctx->committed;
    if (!lmmp_vmem_commit(start, needed - ctx->committed))
        return false;
    ctx->committed = needed;
    ctx->used_upper_half = true;
    return true;
}

/**
 * @brief 在最外层作用域退出后调整池的容量。
 */
static void temp_idle(temp_pool_t* ctx) {
    if (ctx->grow_to > ctx->map.reserved) {
        temp_reserve(ctx, ctx->grow_to);
        ctx->low_rounds = 0;
    } else if (ctx->used_upper_half) {
        ctx->low_rounds = 0;
    } else if (ctx->committed > lmmp_vmem_page_size && ++ctx->low_rounds == TEMP_SHRINK_ROUNDS) {
        const size_t keep = lmmp_vmem_page_span(ctx->committed / 2);
        if (lmmp_vmem_decommit(ctx->map.data + keep, ctx->committed - keep)) {
            ctx->committed = keep;
        } else {
            // 去提交失败时，页的访问权限可能已经改变。此时池中已无活动内存。
            lmmp_vmem_release(ctx->map);
            ctx->map = (lmmp_vmem_t){0};
            ctx->committed = 0;
        }
        ctx->low_rounds = 0;
    }
    ctx->grow_to = 0;
    ctx->used_upper_half = false;
}

void* lmmp_temp_alloc(lmmp_temp_marker_t* marker, size_t bytes) {
    temp_pool_t* ctx = &pool;
    if (ctx->active != marker) {
        if (marker->active)
            lmmp_abort(LMMP_ERROR_MEMORY_FREE_FAILURE, "Temporary scopes are out of order", __func__, __LINE__);
        *marker = (lmmp_temp_marker_t){
            .parent = ctx->active, .used = ctx->used, .spilled = ctx->spilled, .active = true
        };
        ctx->active = marker;
    }

    const size_t span = temp_span(bytes);
    const size_t end = temp_add(ctx->used, span);
    if (end <= ctx->committed || (ctx->enabled && temp_grow(ctx, end))) {
        mp_byte_t* data = ctx->map.data + ctx->used;
        ctx->used = end;
        if (end > ctx->committed / 2)
            ctx->used_upper_half = true;
        if (ctx->spilled != 0)
            ctx->grow_to = LMMP_MAX(ctx->grow_to, temp_add(end, ctx->spilled));
#if LMMP_DEBUG_MEMORY_CHECK == 1
        temp_write(data, bytes, span);
#endif
        return data;
    }

    ctx->spilled = temp_add(ctx->spilled, span);
    if (ctx->enabled) {
        ctx->grow_to = LMMP_MAX(ctx->grow_to, temp_add(ctx->used, ctx->spilled));
        ctx->used_upper_half = true;
    }
    temp_block_t* block = temp_alloc_block(ctx, bytes, span, true);
    block->next = marker->overflow;
    marker->overflow = block;
    return block + 1;
}

void lmmp_temp_release(lmmp_temp_marker_t* marker) {
    if (!marker->active)
        return;
    temp_pool_t* ctx = &pool;
    if (ctx->active != marker)
        lmmp_abort(LMMP_ERROR_MEMORY_FREE_FAILURE, "Temporary scopes are out of order", __func__, __LINE__);

    for (temp_block_t* block = marker->overflow; block != NULL;) {
        temp_block_t* next = block->next;
        temp_release_block(ctx, block, marker->parent != NULL, false);
        block = next;
    }
#if LMMP_DEBUG_MEMORY_CHECK == 1
    if (marker->used != ctx->used)
        temp_check(ctx->map.data + marker->used, ctx->map.data + ctx->used);
#endif
    ctx->used = marker->used;
    ctx->spilled = marker->spilled;
    ctx->active = marker->parent;
    marker->active = false;
    if (ctx->active == NULL) {
        if (ctx->spare != NULL) {
            lmmp_free_hardware(ctx->spare, ctx->spare->capacity);
            ctx->spare = NULL;
        }
        if (ctx->enabled)
            temp_idle(ctx);
        else if (ctx->small_live == 0)
            temp_drop_small_page(ctx);
    }
}
