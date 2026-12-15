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

#include "impl/vmem.h"
#include <sys/mman.h>
#include <unistd.h>

/**
 * @brief 查询 POSIX 平台的硬件页大小。
 */
size_t lmmp_vmem_os_init(void) {
    const long page_size = sysconf(_SC_PAGESIZE);
    return page_size > 0 ? (size_t)page_size : 0;
}

/**
 * @brief 建立以硬件页对齐的匿名地址区间。
 */
bool lmmp_vmem_map(lmmp_vmem_t* map, size_t bytes, bool committed) {
    const int protection = committed ? PROT_READ | PROT_WRITE : PROT_NONE;
    const int flags = MAP_PRIVATE | MAP_ANONYMOUS | (committed ? 0 : LMMP_VMEM_RESERVE_FLAGS);
    void* base = mmap(NULL, bytes, protection, flags, -1, 0);
    if (base == MAP_FAILED)
        return false;
    *map = (lmmp_vmem_t){base, bytes};
    return true;
}

/**
 * @brief 让已保留的页可读写，物理页由系统在访问时分配。
 */
bool lmmp_vmem_commit(void* data, size_t bytes) {
    return mprotect(data, bytes, PROT_READ | PROT_WRITE) == 0;
}

/**
 * @brief 解除保留区的虚拟地址映射。
 */
void lmmp_vmem_release(lmmp_vmem_t map) {
    if (munmap(map.data, map.reserved) != 0)
        lmmp_abort(LMMP_ERROR_UNEXPECTED_ERROR, "Could not release virtual memory", __func__, __LINE__);
}
