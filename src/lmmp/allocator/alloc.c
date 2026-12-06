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

#include "impl/tmp_alloc.h"
#include <stdlib.h>

void* lmmp_alloc(size_t size) {
    if (size == 0)
        lmmp_mem_oom(size);
    void* data = malloc(size);
    if (data == NULL)
        lmmp_mem_oom(size);
    return data;
}

void* lmmp_realloc(void* ptr, size_t size) {
    if (size == 0)
        lmmp_mem_oom(size);
    void* data = realloc(ptr, size);
    if (data == NULL)
        lmmp_mem_oom(size);
    return data;
}

void lmmp_free(void* ptr) {
    free(ptr);
}
