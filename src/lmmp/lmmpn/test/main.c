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

#include "cases.h"
#include "lmmp/lmmp.h"


int main(void) {
    setvbuf(stdout, NULL, _IONBF, 0);
    lmmp_global_init();
    test_asm_boundary();
    test_asm_functions();
    test_deterministic_extra();
    test_div();
    test_low_limb();
    test_memory_layout();
    test_mul();
    test_mul_mersenne();
    test_mul_partial();
    test_mul_toom68();
    test_mul_toom93();
    test_mul_toom_contracts();
    test_str();
    test_threshold_boundaries();
    lmmp_global_deinit();
    return lmmp_test_finish();
}
