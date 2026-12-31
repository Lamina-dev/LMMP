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
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "numth/gcd.h"


LMMP_VECT_CONSERVATIVE


int lmmp_jacobi_finish_(mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn, unsigned int jbits) {
    if (bn == 0) {
        return (an == 1 && ap[0] == 1) ? lmmp_jacobi_bits_sign_(jbits) : 0;
    }
    lmmp_jacobi_bits_check_(jbits, ap[0], bp[0]);

    int j;
    if ((bp[0] & 1) == 1) {
        if (bn == 1 && bp[0] == 1)
            return lmmp_jacobi_bits_sign_(jbits);
        if (bn == 1) {
            j = (an == 1) ? lmmp_jacobi_11_(ap[0], bp[0]) : lmmp_jacobi_1_(ap, an, bp[0]);
        } else {
            if (an == 1) {
                j = lmmp_jacobi_1n_(ap[0], bp, bn);
            } else if (an == 2) {
                j = lmmp_jacobi_22_(ap, bp);
            } else {
                j = lmmp_jacobi_2_(ap, an, bp);
            }
        }
    } else {
        /* b 为偶数，a 必为大于 1 的奇数，状态 J(a, b) = (b | a) */
        j = (bn == 1) ? lmmp_jacobi_1n_(bp[0], ap, an) : lmmp_jacobi_2n_(bp, ap, an);
    }
    return (jbits & 16U) ? -j : j;
}

/**
 * @brief 计算至少一侧不超过 2 个 limb 时的 Jacobi 符号 ([ap,an] | [bp,bn])。
 * @param ap 分子数组（长度为 an 个 limb）
 * @param an 分子 limb 长度
 * @param bp 分母数组（长度为 bn 个 limb）
 * @param bn 分母 limb 长度
 * @warning an > 0, bn > 0, min(an,bn) <= 2, [bp,bn] 为大于 1 的奇数
 * @return Jacobi 符号值，取值 [-1|0|1]
 */
static inline int jacobi_small_(mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn) {
    if (bn == 1)
        return (an == 1) ? lmmp_jacobi_11_(ap[0], bp[0]) : lmmp_jacobi_1_(ap, an, bp[0]);
    if (bn == 2) {
        return (an == 1)   ? lmmp_jacobi_1n_(ap[0], bp, 2)
               : (an == 2) ? lmmp_jacobi_22_(ap, bp)
                           : lmmp_jacobi_2_(ap, an, bp);
    }
    if (an == 1)
        return lmmp_jacobi_1n_(ap[0], bp, bn);
    return lmmp_jacobi_2n_(ap, bp, bn);
}

/**
 * @brief 用取余与二次互反律预归约长度悬殊的数对，直至两数长度相差不足 2 倍或一侧降至 2 个 limb 以内。
 * @param pap 分子指针的输入输出位置
 * @param pan 分子长度的输入输出位置
 * @param pbp 分母指针的输入输出位置
 * @param pbn 分母长度的输入输出位置
 * @param pre0 第一段暂存缓冲区（容量至少 min(*pan, *pbn) + 1 个 limb）
 * @param pre1 第二段暂存缓冲区（与 pre0 等长且完全分离）
 * @param psign 累积符号状态指针（bit 1 为 1 表示翻转符号）
 * @param presult 若预归约已得出最终符号，则写入此处
 * @warning sep(pre0,pre1), sep(pap,pan,pbp,pbn,psign,presult)
 * @return 已得出最终符号时返回 1，否则更新输入数对与符号后返回 0
 */
static int jacobi_prereduce_(
    mp_srcptr* restrict     pap,
    mp_size_t* restrict     pan,
    mp_srcptr* restrict     pbp,
    mp_size_t* restrict     pbn,
    mp_ptr     restrict    pre0,
    mp_ptr     restrict    pre1,
    int*       restrict   psign,
    int*       restrict presult
) {
    mp_srcptr cur_a = *pap;
    mp_size_t na = *pan;
    mp_srcptr cur_b = *pbp;
    mp_size_t nb = *pbn;
    int sign = *psign;

    for (;;) {
        if (na <= 2 || nb <= 2) {
            int j = jacobi_small_(cur_a, na, cur_b, nb);
            *presult = (sign & 2) ? -j : j;
            return 1;
        }

        if (na >= 2 * nb) {
            mp_ptr rp = (cur_b == pre0) ? pre1 : pre0;
            lmmp_div_(NULL, rp, cur_a, na, cur_b, nb);
            mp_size_t rn = lmmp_gcd_norm_(rp, nb);
            if (rn == 0) {
                *presult = 0;
                return 1;
            }
            cur_a = rp;
            na = rn;
            continue;
        }

        if (nb >= 2 * na) {
            /* 剥离 cur_a 的全部 2 因子（整 limb 移位不改变指数奇偶性） */
            mp_size_t w = 0;
            LMMP_NOVECTOR
            while (cur_a[w] == 0) ++w;
            int tz_bits = lmmp_tailing_zeros_(cur_a[w]);
            if (tz_bits & 1) {
                sign ^= (int)(cur_b[0] ^ (cur_b[0] >> 1));
            }
            mp_ptr buf_odd = (cur_a == pre0 || cur_a == pre1) ? (mp_ptr)cur_a : ((cur_b == pre0) ? pre1 : pre0);
            mp_size_t new_na = na - w;
            if (tz_bits != 0) {
                lmmp_shr_(buf_odd, cur_a + w, new_na, (mp_size_t)tz_bits);
                if (buf_odd[new_na - 1] == 0)
                    --new_na;
            } else if (buf_odd != cur_a + w) {
                lmmp_copy(buf_odd, cur_a + w, new_na);
            }

            if (new_na == 1 && buf_odd[0] == 1) {
                *presult = 1 - (sign & 2);
                return 1;
            }
            sign ^= (int)(buf_odd[0] & cur_b[0]);
            if (new_na <= 2) {
                int j = (new_na == 1) ? lmmp_jacobi_1_(cur_b, nb, buf_odd[0]) : lmmp_jacobi_2_(cur_b, nb, buf_odd);
                *presult = (sign & 2) ? -j : j;
                return 1;
            }

            mp_ptr buf_rem = (buf_odd == pre0) ? pre1 : pre0;
            lmmp_div_(NULL, buf_rem, cur_b, nb, buf_odd, new_na);
            mp_size_t rn = lmmp_gcd_norm_(buf_rem, new_na);
            if (rn == 0) {
                *presult = 0;
                return 1;
            }
            cur_b = buf_odd;
            nb = new_na;
            cur_a = buf_rem;
            na = rn;
            continue;
        }

        *pap = cur_a;
        *pan = na;
        *pbp = cur_b;
        *pbn = nb;
        *psign = sign;
        return 0;
    }
}

/**
 * @brief 计算 Jacobi 符号 ([ap,an] | [bp,bn])，按 use_hgcd 选择是否先执行 HGCD 分治归约。
 * @param ap 分子数组（长度为 an 个 limb）
 * @param an 分子 limb 长度
 * @param bp 分母数组（长度为 bn 个 limb）
 * @param bn 分母 limb 长度
 * @param use_hgcd 为 true 且长度超过 HGCD_RECURSE_THRESHOLD 时先用 HGCD 归约
 * @warning ap!=NULL, bp!=NULL, an>0, bn>0, ap[an-1]!=0, bp[bn-1]!=0, bp[0]%2==1, (bn>1 || bp[0]>1)
 * @return Jacobi 符号值，取值 [-1|0|1]
 */
static int jacobi_reduce_(mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn, bool use_hgcd) {
    lmmp_param_assert(ap != NULL && bp != NULL);
    lmmp_param_assert(an > 0 && bn > 0);
    lmmp_param_assert(ap[an - 1] != 0 && bp[bn - 1] != 0);
    lmmp_param_assert((bp[0] & 1) == 1);
    lmmp_param_assert(bn > 1 || bp[0] > 1);

    if (an <= 2 || bn <= 2)
        return jacobi_small_(ap, an, bp, bn);

    mp_srcptr cur_a = ap, cur_b = bp;
    mp_size_t na = an, nb = bn;
    int sign = 0;
    mp_ptr pre0 = NULL;

    if (an >= 2 * bn || bn >= 2 * an) {
        mp_size_t stride = LMMP_MIN(an, bn) + 1;
        pre0 = TEMP_INDEPENDENT_TYPE(2 * stride, mp_limb_t);
        mp_ptr pre1 = pre0 + stride;
        int res = 0;
        if (jacobi_prereduce_(&cur_a, &na, &cur_b, &nb, pre0, pre1, &sign, &res)) {
            lmmp_temp_free_independent(pre0);
            return res;
        }
    }

    mp_size_t cap = LMMP_MAX(na, nb);
    bool high = use_hgcd && cap > HGCD_RECURSE_THRESHOLD;
    /* Lehmer 需两个候选分量和一个商，复用 HGCD 的递归空间。 */
    mp_size_t size = high ? lmmp_hgcd_scratch_size_(cap) : 3 * cap;
    TEMP_DECL;
    mp_ptr wa = TALLOC_TYPE(2 * cap + size, mp_limb_t);
    mp_ptr wb = wa + cap;
    lmmp_hgcd_scratch_t sc = {wb + cap, size};
    lmmp_copy(wa, cur_a, na);
    lmmp_copy(wb, cur_b, nb);
    lmmp_temp_free_independent(pre0);

    unsigned int jbits = lmmp_jacobi_bits_init_(wa[0], wb[0]) | (unsigned int)((sign & 2) << 3);
    if (na < nb) {
        LMMP_SWAP(wa, wb, mp_ptr);
        LMMP_SWAP(na, nb, mp_size_t);
        jbits = lmmp_jacobi_bits_swap_(jbits);
    } else if (na == nb) {
        int cmp = lmmp_cmp_(wa, wb, na);
        if (cmp == 0) {
            TEMP_FREE;
            return 0;
        }
        if (cmp < 0) {
            LMMP_SWAP(wa, wb, mp_ptr);
            jbits = lmmp_jacobi_bits_swap_(jbits);
        }
    }

    lmmp_gcd_pair_t pair = {wa, wb, na, nb};
    if (high)
        lmmp_hgcd_reduce_(&pair, JACOBI_HGCD_THRESHOLD, &jbits, sc);
    int res = lmmp_jacobi_lehmer_core_(&pair, jbits, sc.base);
    TEMP_FREE;
    return res;
}

int lmmp_jacobi_lehmer_(mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn) {
    return jacobi_reduce_(ap, an, bp, bn, false);
}

int lmmp_jacobi_hgcd_(mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn) {
    return jacobi_reduce_(ap, an, bp, bn, true);
}

int lmmp_jacobi_(mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn) {
    return jacobi_reduce_(ap, an, bp, bn, LMMP_MIN(an, bn) >= JACOBI_HGCD_THRESHOLD);
}
