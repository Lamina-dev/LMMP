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

#define _DEFAULT_SOURCE
#include "impl/vmem.h"

#if defined(LMMP_LINUX)
#define LMMP_VMEM_RESERVE_FLAGS MAP_NORESERVE
#include "backend_os_posix.h"

/**
 * @brief 保留地址，撤销访问权限并丢弃原页内容。
 * @note 两步均成功才算去提交完成。调用方随后可以重新提交这段地址。
 */
bool lmmp_vmem_decommit(void* data, size_t bytes) {
    return mprotect(data, bytes, PROT_NONE) == 0 && madvise(data, bytes, MADV_DONTNEED) == 0;
}

#endif
