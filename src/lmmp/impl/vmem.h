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

#ifndef __LMMP_VMEM_H__
#define __LMMP_VMEM_H__

#include <stdbool.h>

#include "impl/lmmp_macro.h"
#include "lmmp/lmmp.h"

typedef struct {
    mp_byte_t* data;
    size_t reserved;
} lmmp_vmem_t;

LMMP_IMPL extern size_t lmmp_vmem_page_size;

LMMP_NORETURN LMMP_IMPL void lmmp_mem_oom(size_t bytes);
LMMP_IMPL size_t lmmp_vmem_page_span(size_t bytes);
LMMP_IMPL size_t lmmp_vmem_os_init(void);

// 范围操作以硬件页为单位。提交前先保留地址。
LMMP_IMPL bool lmmp_vmem_map(lmmp_vmem_t* map, size_t bytes, bool committed);
LMMP_IMPL bool lmmp_vmem_commit(void* data, size_t bytes);
LMMP_IMPL bool lmmp_vmem_decommit(void* data, size_t bytes);
LMMP_IMPL void lmmp_vmem_release(lmmp_vmem_t map);

#endif
