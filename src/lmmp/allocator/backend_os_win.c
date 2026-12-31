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

#if defined(LMMP_WINDOWS)
#include <windows.h>
#endif

#include "impl/vmem.h"


#if defined(LMMP_WINDOWS)

/**
 * @brief 查询 Windows 的硬件页大小。
 */
size_t lmmp_vmem_os_init(void) {
    SYSTEM_INFO info;
    GetSystemInfo(&info);
    return info.dwPageSize;
}

/**
 * @brief 保留一段地址，可在同一次系统调用中提交。
 */
bool lmmp_vmem_map(lmmp_vmem_t* map, size_t bytes, bool committed) {
    const DWORD type = committed ? MEM_RESERVE | MEM_COMMIT : MEM_RESERVE;
    const DWORD protection = committed ? PAGE_READWRITE : PAGE_NOACCESS;
    void* base = VirtualAlloc(NULL, bytes, type, protection);
    if (base == NULL)
        return false;
    *map = (lmmp_vmem_t){base, bytes};
    return true;
}

/**
 * @brief 提交保留区中的页并允许读写。
 */
bool lmmp_vmem_commit(void* data, size_t bytes) {
    return VirtualAlloc(data, bytes, MEM_COMMIT, PAGE_READWRITE) != NULL;
}

/**
 * @brief 去提交指定范围，同时保留虚拟地址。
 * @note 再次提交时得到零页。
 */
bool lmmp_vmem_decommit(void* data, size_t bytes) {
    return VirtualFree(data, bytes, MEM_DECOMMIT) != 0;
}

/**
 * @brief 按保留区起点整体释放 Windows 映射。
 */
void lmmp_vmem_release(lmmp_vmem_t map) {
    if (!VirtualFree(map.data, 0, MEM_RELEASE))
        lmmp_abort(LMMP_ERROR_UNEXPECTED_ERROR, "Could not release virtual memory", __func__, __LINE__);
}

#endif
