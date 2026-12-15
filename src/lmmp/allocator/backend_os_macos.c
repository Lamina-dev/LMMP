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

#define _DARWIN_C_SOURCE
#include "impl/vmem.h"

#if defined(LMMP_MACOS)
#define LMMP_VMEM_RESERVE_FLAGS 0
#include "backend_os_posix.h"

/**
 * @brief 用不可访问的新匿名映射替换已经保留的范围。
 * @note 替换映射会丢弃旧内容，重新提交时读到零。
 */
bool lmmp_vmem_decommit(void* data, size_t bytes) {
    // DONTNEED 只降低活跃度。用新的匿名映射替换本分配器已经保留的一段地址。
    return mmap(data, bytes, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_FIXED, -1, 0) != MAP_FAILED;
}

#endif
