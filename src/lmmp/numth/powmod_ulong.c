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

#include "impl/inlines.h"
#include "impl/longlong.h"
#include "mparam.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "numth/redc.h"

uint lmmp_powmod_uint_odd_(uint base, ulong exp, uint mod) {
    lmmp_param_assert(mod > base);
    lmmp_param_assert(mod % 2 == 1);
    lmmp_param_assert(mod > 1);
    ulong dst = 1;
    ulong b = base;
    _udiv64_t binv = _udiv64_gen(mod);
    ulong q;
    while (1) {
        if (exp & 1) {
            dst *= b;
            q = _udiv64by64_q_preinv(dst, &binv);
            dst -= q * mod;
        }
        exp >>= 1;
        if (exp == 0)
            break;
        b *= b;
        q = _udiv64by64_q_preinv(b, &binv);
        b -= q * mod;
    }
    return dst;
}

ulong lmmp_powmod_ulong_odd_(ulong base, ulong exp, ulong mod) {
    lmmp_param_assert(mod > base);
    lmmp_param_assert(mod % 2 == 1);
    lmmp_param_assert(mod > 1);
    if (mod <= MP_UINT_MAX)
        return lmmp_powmod_uint_odd_(base, exp, mod);

    ulong R2 = mont1_R2(mod);
    ulong m_inv = lmmp_binvert_ulong_(mod);
    ulong dst = mont1_redc(R2, mod, m_inv);
    base = mont1_mul(base, R2, mod, m_inv);
    while (1) {
        if (exp & 1)
            dst = mont1_mul(dst, base, mod, m_inv);
        exp >>= 1;
        if (exp == 0)
            break;
        base = mont1_mul(base, base, mod, m_inv);
    }
    return mont1_redc(dst, mod, m_inv);
}
