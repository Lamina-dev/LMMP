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


#include <stdio.h>

#include "impl/vmem.h"
#include "impl/tmp_alloc.h"


size_t lmmp_vmem_page_size;

/**
 * @brief 在装载时确定硬件页大小。
 */
__attribute__((constructor))
static void init_page_size(void) {
    const size_t page = lmmp_vmem_os_init();
    if (page == 0 || (page & (page - 1)) != 0)
        lmmp_abort(LMMP_ERROR_UNEXPECTED_ERROR, "Invalid system page size", __func__, __LINE__);
    lmmp_vmem_page_size = page;
}

void lmmp_mem_oom(size_t bytes) {
    char message[96];
    snprintf(message, sizeof(message), "Could not allocate %zu bytes", bytes);
    lmmp_abort(LMMP_ERROR_MEMORY_ALLOC_FAILURE, message, __func__, __LINE__);
}

size_t lmmp_vmem_page_span(size_t bytes) {
    const size_t mask = lmmp_vmem_page_size - 1;
    if (bytes > SIZE_MAX - mask)
        lmmp_mem_oom(bytes);
    return (bytes + mask) & ~mask;
}

void* lmmp_grow_hardware_buffer(lmmp_hardware_buffer_t* buffer, size_t bytes, size_t capacity) {
    lmmp_param_assert(buffer != NULL && bytes != 0 && bytes <= capacity);
    lmmp_param_assert(buffer->data == NULL || buffer->capacity == capacity);
    if (bytes <= buffer->available)
        return buffer->data;

    lmmp_vmem_t map = {0};
    mp_byte_t* data = buffer->data;
    if (data == NULL) {
        const size_t reserved = lmmp_vmem_page_span(capacity);
        if (!lmmp_vmem_map(&map, reserved, false))
            lmmp_mem_oom(reserved);
        data = map.data;
    }

    const size_t needed = lmmp_vmem_page_span(bytes);
    // 还有可增长容量时，available 必为整页长度。
    const size_t old = buffer->available;
    if (!lmmp_vmem_commit(data + old, needed - old)) {
        if (map.data != NULL)
            lmmp_vmem_release(map);
        lmmp_mem_oom(needed - old);
    }
    /* 共享表的无锁读者会读取 data，首次映射发布后保持该字段不变。 */
    if (map.data != NULL) {
        buffer->data = data;
        buffer->capacity = capacity;
    }
    buffer->available = LMMP_MIN(needed, capacity);
    return data;
}

void lmmp_free_hardware_buffer(lmmp_hardware_buffer_t* buffer) {
    lmmp_param_assert(buffer != NULL);
    if (buffer->data != NULL) {
        lmmp_free_hardware(buffer->data, buffer->capacity);
        *buffer = (lmmp_hardware_buffer_t){0};
    }
}

void* lmmp_alloc_hardware(size_t bytes) {
    lmmp_param_assert(bytes != 0);
    const size_t size = lmmp_vmem_page_span(bytes);
    lmmp_vmem_t map;
    if (!lmmp_vmem_map(&map, size, true))
        lmmp_mem_oom(size);
    return map.data;
}

void lmmp_free_hardware(void* data, size_t bytes) {
    lmmp_param_assert(data != NULL && bytes != 0);
    lmmp_vmem_release((lmmp_vmem_t){data, lmmp_vmem_page_span(bytes)});
}
