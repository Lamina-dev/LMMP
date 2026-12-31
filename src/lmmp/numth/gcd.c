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

#include "impl/lmmp_macro.h"
#include "impl/tmp_alloc.h"
#include "mparam.h"
#include "numth/gcd.h"


LMMP_VECT_CONSERVATIVE

/**
 * @brief 计算 gcd([ap,an], [bp,bn])，将结果存入 dst 并返回实际长度。
 * @param dst 输出缓冲区（容量至少 bn 个 limb）
 * @param ap 较长操作数数组（长度为 an 个 limb）
 * @param an ap 的 limb 长度
 * @param bp 较短操作数数组（长度为 bn 个 limb）
 * @param bn bp 的 limb 长度
 * @param use_hgcd 为 true 且 an 超过 HGCD_RECURSE_THRESHOLD 时先用 HGCD 分治归约
 * @warning dst!=NULL, ap!=NULL, bp!=NULL, an >= bn > 0, ap[an-1]!=0, bp[bn-1]!=0, eqsep(dst,[ap|bp])
 * @return gcd 去除高位零后的实际 limb 长度（至少为 1）
 * @note 当 an >= 2*bn 时先执行取余预归约，用较短的数对决定工作缓冲区大小。
 */
static mp_size_t gcd_reduce_(
    mp_ptr         dst,
    mp_srcptr       ap,
    mp_size_t       an,
    mp_srcptr       bp,
    mp_size_t       bn,
    bool      use_hgcd
) {
    /* b 的高半为零时先取余，用较短的数对确定工作缓冲区容量。 */
    mp_ptr pre0 = NULL;
    if (an >= 2 * bn) {
        mp_size_t stride = (bn + 2) & ~(mp_size_t)1;
        pre0 = TEMP_INDEPENDENT_TYPE(2 * stride, mp_limb_t);
        mp_ptr pre1 = pre0 + stride;
        mp_srcptr up = ap, vp = bp;
        mp_size_t un = an, vn = bn;
        while (un >= 2 * vn) {
            mp_ptr rp = (vp == pre0) ? pre1 : pre0;
            lmmp_div_(NULL, rp, up, un, vp, vn);
            mp_size_t rn = lmmp_gcd_norm_(rp, vn);
            if (rn == 0) {
                lmmp_copy(dst, vp, vn);
                lmmp_temp_free_independent(pre0);
                return vn;
            }
            up = vp;
            un = vn;
            vp = rp;
            vn = rn;
        }
        ap = up; /* vp 可能指向 pre0/pre1 内部，复制进工作副本后方可释放 */
        an = un;
        bp = vp;
        bn = vn;
    }

    TEMP_DECL;
    /* 两个常驻数对分量，HGCD 递归与 Lehmer 的候选数对复用同一段。 */
    bool high = use_hgcd && an > HGCD_RECURSE_THRESHOLD;
    mp_size_t size = high ? lmmp_hgcd_scratch_size_(an) : 2 * an;
    mp_ptr buf = TALLOC_TYPE(2 * an + size, mp_limb_t);
    lmmp_hgcd_scratch_t sc = {buf + 2 * an, size};
    lmmp_gcd_pair_t pair = {buf, buf + an, an, bn};
    lmmp_copy(pair.a, ap, an);
    lmmp_copy(pair.b, bp, bn);
    lmmp_temp_free_independent(pre0);
    if (an == bn) {
        int cmp = lmmp_cmp_(pair.a, pair.b, an);
        if (cmp == 0) {
            lmmp_copy(dst, pair.a, an);
            TEMP_FREE;
            return an;
        }
        if (cmp < 0)
            LMMP_SWAP(pair.a, pair.b, mp_ptr);
    }
    if (high)
        lmmp_hgcd_reduce_(&pair, GCD_HGCD_THRESHOLD, NULL, sc);
    mp_size_t rn = lmmp_gcd_lehmer_core_(dst, &pair, sc.base);
    TEMP_FREE;
    return rn;
}

mp_size_t lmmp_gcd_hgcd_(mp_ptr dst, mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn) {
    lmmp_param_assert(dst != NULL && ap != NULL && bp != NULL);
    lmmp_param_assert(an >= bn && bn > 0);

    return gcd_reduce_(dst, ap, an, bp, bn, true);
}

mp_size_t lmmp_gcd_lehmer_(mp_ptr dst, mp_srcptr up, mp_size_t un, mp_srcptr vp, mp_size_t vn) {
    lmmp_param_assert(un > 0 && vn > 0);
    lmmp_param_assert(up != NULL && vp != NULL && dst != NULL);
    lmmp_param_assert(up[un - 1] != 0);
    lmmp_param_assert(vp[vn - 1] != 0);

    if (un < vn) {
        LMMP_SWAP(up, vp, mp_srcptr);
        LMMP_SWAP(un, vn, mp_size_t);
    }

    return gcd_reduce_(dst, up, un, vp, vn, false);
}

mp_size_t lmmp_gcd_(mp_ptr dst, mp_srcptr up, mp_size_t un, mp_srcptr vp, mp_size_t vn) {
    lmmp_param_assert(un > 0 && vn > 0);
    lmmp_param_assert(up != NULL && vp != NULL && dst != NULL);
    lmmp_param_assert(up[un - 1] != 0);
    lmmp_param_assert(vp[vn - 1] != 0);

    if (un < vn) {
        LMMP_SWAP(up, vp, mp_srcptr);
        LMMP_SWAP(un, vn, mp_size_t);
    }

    if (vn == 1) {
        dst[0] = (un == 1) ? lmmp_gcd_11_(up[0], vp[0]) : lmmp_gcd_1_(up, un, vp[0]);
        return 1;
    }
    if (vn == 2) {
        return (un == 2) ? lmmp_gcd_22_(dst, up, vp) : lmmp_gcd_2_(dst, up, un, vp);
    }
    return gcd_reduce_(dst, up, un, vp, vn, un >= GCD_HGCD_THRESHOLD);
}
