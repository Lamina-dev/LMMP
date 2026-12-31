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

#ifndef __LMMP_TMP_ALLOC_H__
#define __LMMP_TMP_ALLOC_H__

#include <stdbool.h>

#include "impl/lmmp_macro.h"
#include "lmmp/lmmp.h"

LMMP_NORETURN LMMP_IMPL void lmmp_mem_oom(size_t bytes);

static inline size_t lmmp_alloc_bytes(size_t count, size_t width) {
    if (width == 0 || count > SIZE_MAX / width)
        lmmp_mem_oom(SIZE_MAX);
    return count * width;
}

typedef struct {
    void* data;
    size_t capacity;
    size_t available;
} lmmp_hardware_buffer_t;

/**
 * @brief 为有固定上限的缓冲区提供至少 bytes 字节的可用空间。
 * @warning 首次使用前将 buffer 清零。0<bytes<=capacity。同一缓冲区的 capacity 保持固定。
 *          线程局部缓冲区的首次申请、扩容和释放均在所属线程执行；进程共享表
 *          （素数位图、试除表、十进制幂表）的申请、扩容和释放由各自的表锁串行化。
 * @return 返回缓冲区起点。扩容保留起点和已有数据，新提供的空间初始为零。
 */
LMMP_IMPL void* lmmp_grow_hardware_buffer(lmmp_hardware_buffer_t* buffer, size_t bytes, size_t capacity);

/**
 * @brief 释放整个定容缓冲区并清空状态。允许释放零初始化的缓冲区。
 */
LMMP_IMPL void lmmp_free_hardware_buffer(lmmp_hardware_buffer_t* buffer);

/**
 * @brief 直接从操作系统取得初始为零的内存。
 */
LMMP_IMPL void* lmmp_alloc_hardware(size_t bytes);

/**
 * @brief 归还 OS 直配的内存，bytes 为申请时的字节数。
 */
LMMP_IMPL void lmmp_free_hardware(void* data, size_t bytes);

struct lmmp_temp_block;

typedef struct lmmp_temp_marker {
    struct lmmp_temp_marker* parent;
    struct lmmp_temp_block* overflow;
    size_t used, spilled;
    bool active;
} lmmp_temp_marker_t;

LMMP_IMPL void lmmp_temp_init(void);
LMMP_IMPL void lmmp_temp_deinit(void);
LMMP_IMPL void* lmmp_temp_alloc(lmmp_temp_marker_t* marker, size_t bytes);
LMMP_IMPL void lmmp_temp_release(lmmp_temp_marker_t* marker);

/**
 * @brief 申请需要独立于 TEMP 作用域归还的工作区。
 * @note 工作区须由申请的线程归还。
 */
LMMP_IMPL void* lmmp_temp_alloc_independent(size_t bytes);
LMMP_IMPL void lmmp_temp_free_independent(void* ptr);

#define TEMP_INDEPENDENT_TYPE(n, type) ((type*)lmmp_temp_alloc_independent(lmmp_alloc_bytes((n), sizeof(type))))

// 作用域首次申请时入栈，退出时按嵌套顺序归还。提前返回也须归还。
#define TEMP_DECL lmmp_temp_marker_t __lmmp_marker_ = {0}
#define TALLOC_TYPE(n, type) ((type*)lmmp_temp_alloc(&__lmmp_marker_, lmmp_alloc_bytes((n), sizeof(type))))
#define TEMP_FREE lmmp_temp_release(&__lmmp_marker_)

#endif
