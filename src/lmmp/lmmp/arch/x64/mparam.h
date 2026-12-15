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

#define MP_BYTE_MAX (0xff)
#define MP_QLIMB_MAX (0xffff)
#define MP_HLIMB_MAX (0xffffffff)
#define MP_SIZE_MAX ((mp_size_t)0xffffffffffffffffULL)
#define MP_BYTE_BITS (8)
#define MP_QLIMB_BITS (16)
#define MP_HLIMB_BITS (32)
#define MP_BYTE_BYTES (1)
#define MP_QLIMB_BYTES (2)
#define MP_HLIMB_BYTES (4)
// B / 2
#define LIMB_B_2 (0x8000000000000000ull)
// B / 4
#define LIMB_B_4 (0x4000000000000000ull)
// B / 8
#define LIMB_B_8 (0x2000000000000000ull)
