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
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"


/**
 * @brief 归一化（要求 nq >= nb >= 3）
 * @param dstq 输出商缓冲区，长度为 na-nb
 * @param numa 输入被除数，长度为 na，运算后低 nb 个 limb 存储余数
 * @param na 被除数的 limb 长度
 * @param numb 输入除数，长度为 nb
 * @param nb 除数的 limb 长度
 * @return 商的最高位 [0|1]
 * @warning na>=2*nb, nb>=3, MSB(numb)=1, sep(dstq,numa,numb)
 */
static mp_limb_t lmmp_div_dispatch_s_(
    mp_ptr    restrict dstq,
    mp_ptr    restrict numa,
    mp_size_t            na,
    mp_srcptr restrict numb,
    mp_size_t            nb
) {
    mp_limb_t inv21 = lmmp_inv_2_1_(numb[nb - 1], numb[nb - 2]);
    if (nb < DIV_DIVIDE_THRESHOLD)
        return lmmp_div_basecase_(dstq, numa, na, numb, nb, inv21);
    if (nb < DIV_MULINV_L_THRESHOLD || na < 2 * DIV_MULINV_N_THRESHOLD)
        return lmmp_div_divide_(dstq, numa, na, numb, nb, inv21);

    TEMP_DECL;
    mp_size_t ni = lmmp_div_inv_size_(na - nb, nb);
    mp_ptr restrict invappr = TALLOC_TYPE(ni, mp_limb_t);
    lmmp_inv_prediv_(invappr, numb, nb, ni);
    mp_limb_t qh = lmmp_div_mulinv_(dstq, numa, na, numb, nb, invappr, ni);
    TEMP_FREE;
    return qh;
}

/**
 * @brief 短商大除数单趟分块除法
 * @param dstq 输出商缓冲区，长度为 na-nb
 * @param numa 输入被除数，长度为 na，运算后低 nb 个 limb 存储余数
 * @param na 被除数的 limb 长度
 * @param numb 输入除数，长度为 nb
 * @param nb 除数的 limb 长度
 * @return 商的最高位 [0|1]
 * @warning 0<na-nb<MUL_TOOM22_THRESHOLD, nb>PART_SIZE+(na-nb), MSB(numb)=1,
 *          sep(dstq,numa,numb), dstq!=NULL, numa!=NULL, numb!=NULL
 * @note 适用于商较短、除数较长的不平衡除法，单趟顺序扫过除数低段并就地减回被除数，
 *       避免申请整段 nb 长度乘积缓冲区
 */
static mp_limb_t lmmp_div_basecase_unbalance_(
    mp_ptr    restrict dstq,
    mp_ptr    restrict numa,
    mp_size_t            na,
    mp_srcptr restrict numb,
    mp_size_t            nb
) {
    mp_size_t nq = na - nb;
    lmmp_param_assert(nq > 0 && nq < MUL_TOOM22_THRESHOLD);
    lmmp_param_assert(nb > PART_SIZE + nq);
    lmmp_param_assert(numb[nb - 1] >= LIMB_B_2);

    /*
    取除数最高 nq+1 个 limb 试除被除数最高 2*nq+1 个 limb：
        [numa,na] = A_hi * B^nl + A_lo,  [numb,nb] = D_hi * B^nl + D_lo,  nl = nb - (nq + 1)
    因 D_hi >= B^(nq+1)/2，试商 q_hat = qh*B^nq + [dstq,nq] < 2*B^nq，故低段截断误差
        q_hat * D_lo < 2*B^nq * B^nl = 2*B^(nb-1) < [numb,nb]
    从而后续借位修正至多发生 1 次，且随机输入下触发概率不超过 4/B。
    */
    mp_size_t nl = nb - (nq + 1);
    mp_limb_t qh = lmmp_div_s_(dstq, numa + nl, 2 * nq + 1, numb + nl, nq + 1);

    if (nq == 1 && qh == 0) {
        mp_limb_t bw = lmmp_submul_1_(numa, numb, nl, dstq[0]);
        bw = lmmp_sub_1_(numa + nl, numa + nl, 2, bw);
        while (bw) {
            qh -= lmmp_sub_1_(dstq, dstq, 1, 1);
            bw -= lmmp_add_n_(numa, numa, numb, nb);
        }
        return qh;
    }

    TEMP_DECL;
    /* 单块分段接力申请 tmp[PART_SIZE+nq+2] 与 ov[nq+1]，兼顾 LMMP_TUNE 运行时阈值 */
    mp_ptr restrict work = TALLOC_TYPE(PART_SIZE + 2 * nq + 3, mp_limb_t);
    mp_ptr restrict tmp = work;
    mp_ptr restrict ov = work + PART_SIZE + nq + 2;

    mp_size_t j = 0;
    mp_limb_t bw = 0;
    int have_ov = 0;

    if (qh == 0) {
        while (j < nl) {
            mp_size_t part = LMMP_MIN(PART_SIZE, nl - j);
            if (part >= nq)
                lmmp_mul_basecase_(tmp, numb + j, part, dstq, nq);
            else
                lmmp_mul_basecase_(tmp, dstq, nq, numb + j, part);

            if (have_ov && lmmp_add_n_(tmp, tmp, ov, nq))
                lmmp_inc(tmp + nq);  // ov + prod <= B^part * (B^nq - 1)，进位必止于 tmp[part+nq-1] 内

            bw = lmmp_sub_nc_(numa + j, numa + j, tmp, part, bw);
            lmmp_copy(ov, tmp + part, nq);
            have_ov = 1;
            j += part;
        }
        if (have_ov) {
            mp_limb_t cy = lmmp_sub_nc_(numa + nl, numa + nl, ov, nq, bw);
            bw = lmmp_sub_1_(numa + nl + nq, numa + nl + nq, 1, cy);
        }
    } else {
        while (j < nl) {
            mp_size_t part = LMMP_MIN(PART_SIZE, nl - j);
            if (part >= nq)
                lmmp_mul_basecase_(tmp, numb + j, part, dstq, nq);
            else
                lmmp_mul_basecase_(tmp, dstq, nq, numb + j, part);

            // + B^nq * [numb+j,part]
            tmp[part + nq] = lmmp_add_n_(tmp + nq, tmp + nq, numb + j, part);

            if (have_ov && lmmp_add_n_(tmp, tmp, ov, nq + 1))
                lmmp_inc(tmp + nq + 1);  // 总和 < 2*B^(part+nq)，不会越过 tmp[part+nq]

            bw = lmmp_sub_nc_(numa + j, numa + j, tmp, part, bw);
            lmmp_copy(ov, tmp + part, nq + 1);
            have_ov = 1;
            j += part;
        }
        if (have_ov)
            bw = lmmp_sub_nc_(numa + nl, numa + nl, ov, nq + 1, bw);
    }

    while (bw) {
        qh -= lmmp_sub_1_(dstq, dstq, nq, 1);
        bw -= lmmp_add_n_(numa, numa, numb, nb);
    }

    TEMP_FREE;
    return qh;
}

mp_limb_t lmmp_div_s_(
    mp_ptr    restrict dstq,
    mp_ptr    restrict numa,
    mp_size_t            na,
    mp_srcptr restrict numb,
    mp_size_t            nb
) {
    lmmp_param_assert(na >= nb && nb > 0);
    lmmp_param_assert(numa != NULL && numb != NULL && dstq != NULL);
    lmmp_param_assert(numb[nb - 1] >= LIMB_B_2);

    mp_size_t nq = na - nb;
    if (nq == 0) {
        mp_limb_t qh = lmmp_cmp_(numa, numb, nb) >= 0;
        if (qh)
            lmmp_sub_n_(numa, numa, numb, nb);
        return qh;
    }
    if (nb == 1)
        return lmmp_div_1_s_(dstq, numa, na, *numb);
    if (nb == 2)
        return lmmp_div_2_s_(dstq, numa, na, numb);

    if (nq < nb) {
        if (nq < MUL_TOOM22_THRESHOLD && nb > PART_SIZE + nq)
            return lmmp_div_basecase_unbalance_(dstq, numa, na, numb, nb);

        TEMP_DECL;
        mp_ptr restrict tp = TALLOC_TYPE(nb, mp_limb_t);
        mp_limb_t qh, cy;

        if (nb > nq + 1) {
            mp_size_t nl = nb - (nq + 1);
            qh = lmmp_div_s_(dstq, numa + nl, 2 * nq + 1, numb + nl, nq + 1);
            if (nq > nl)
                lmmp_mul_(tp, dstq, nq, numb, nl);
            else
                lmmp_mul_(tp, numb, nl, dstq, nq);

            cy = lmmp_sub_n_(numa, numa, tp, nb - 1);
            if (qh)
                cy += lmmp_sub_n_(numa + nq, numa + nq, numb, nl);
            cy = lmmp_sub_1_(numa + nb - 1, numa + nb - 1, 1, cy);
        } else {
            qh = lmmp_div_s_(dstq, numa + 1, 2 * nq, numb + 1, nq);
            tp[nq] = lmmp_mul_1_(tp, dstq, nq, numb[0]);
            cy = lmmp_sub_n_(numa, numa, tp, nb);
            if (qh)
                cy += lmmp_sub_1_(numa + nq, numa + nq, 1, numb[0]);
        }

        while (cy) {
            qh -= lmmp_sub_1_(dstq, dstq, nq, 1);
            cy -= lmmp_add_n_(numa, numa, numb, nb);
        }

        TEMP_FREE;
        return qh;
    }

    return lmmp_div_dispatch_s_(dstq, numa, na, numb, nb);
}

/**
 * @brief 长商分支（nq >= nb）：归一化后调分派路径并还原余数
 */
static void lmmp_div_large_q_(
    mp_ptr      dstq,
    mp_ptr      dstr,
    mp_srcptr   numa,
    mp_size_t     na,
    mp_srcptr   numb,
    mp_size_t     nb,
    int       adjust,
    int          cnt
) {
    TEMP_DECL;
    mp_ptr restrict numa2 = TALLOC_TYPE(na + 1, mp_limb_t);
    mp_ptr numb2;

    if (cnt) {
        numa2[na] = lmmp_shl_(numa2, numa, na, cnt);
        numb2 = TALLOC_TYPE(nb, mp_limb_t);
        lmmp_shl_(numb2, numb, nb, cnt);
    } else {
        numa2[na] = 0;
        lmmp_copy(numa2, numa, na);
        numb2 = (mp_ptr)numb;
    }

    // adjust=1 时 numa2[na] < 2^cnt <= numb2[nb-1]，必有 qh=0
    lmmp_div_dispatch_s_(dstq, numa2, na + adjust, numb2, nb);

    if (dstr)
        lmmp_shr_(dstr, numa2, nb, cnt);  // cnt=0 时 lmmp_shr_ 内直接整段拷贝

    TEMP_FREE;
}

/**
 * @brief 短商低段单趟分块乘减：[dstr,nb] = [numa2,nr]:[numa,ni] - [numb,ni]*[dstq,nq]
 * @warning 0<nq<MUL_TOOM22_THRESHOLD, ni>PART_SIZE, ni+nr==nb, nr>=nq, sep(dstr,numb)
 */
static void lmmp_div_submul_unbalance_(
    mp_ptr     dstr,
    mp_srcptr  numa,
    mp_srcptr numa2,
    mp_size_t    nr,
    mp_srcptr  dstq,
    mp_size_t    nq,
    mp_srcptr  numb,
    mp_size_t    ni,
    mp_limb_t*  rnb
) {
    if (nq == 1) {
        mp_limb_t cy = 0;
        mp_size_t j = 0;
        TEMP_DECL;
        mp_ptr restrict tmp = TALLOC_TYPE(PART_SIZE + 1, mp_limb_t);
        mp_limb_t ov = 0;

        while (j < ni) {
            mp_size_t part = LMMP_MIN(PART_SIZE, ni - j);
            tmp[part] = lmmp_mul_1_(tmp, numb + j, part, dstq[0]);
            if (ov && lmmp_add_1_(tmp, tmp, part + 1, ov))
                lmmp_assert(0);  // ov <= B-1 且 prod <= (B^part-1)(B-1)，不会溢出 tmp[part]
            cy = lmmp_sub_nc_(dstr + j, numa + j, tmp, part, cy);
            ov = tmp[part];
            j += part;
        }
        cy = lmmp_sub_nc_(dstr + ni, numa2, &ov, 1, cy);
        if (nr > 1)
            cy = lmmp_sub_1_(dstr + ni + 1, numa2 + 1, nr - 1, cy);
        *rnb -= cy;
        TEMP_FREE;
        return;
    }

    TEMP_DECL;
    mp_ptr restrict work = TALLOC_TYPE(PART_SIZE + 2 * nq + 1, mp_limb_t);
    mp_ptr restrict tmp = work;
    mp_ptr restrict ov = work + PART_SIZE + nq + 1;

    mp_size_t j = 0;
    mp_limb_t cy = 0;
    int have_ov = 0;

    while (j < ni) {
        mp_size_t part = LMMP_MIN(PART_SIZE, ni - j);
        if (part >= nq)
            lmmp_mul_basecase_(tmp, numb + j, part, dstq, nq);
        else
            lmmp_mul_basecase_(tmp, dstq, nq, numb + j, part);

        if (have_ov && lmmp_add_n_(tmp, tmp, ov, nq))
            lmmp_inc(tmp + nq);

        cy = lmmp_sub_nc_(dstr + j, numa + j, tmp, part, cy);
        lmmp_copy(ov, tmp + part, nq);
        have_ov = 1;
        j += part;
    }

    cy = lmmp_sub_nc_(dstr + ni, numa2, ov, nq, cy);
    if (nr > nq)
        cy = lmmp_sub_1_(dstr + ni + nq, numa2 + nq, nr - nq, cy);
    *rnb -= cy;

    TEMP_FREE;
}

/**
 * @brief 短商分支（0 < nq < nb）：截断高段求试商 Q_h 后修正低段乘积
 */
static void lmmp_div_small_q_(
    mp_ptr      dstq,
    mp_ptr      dstr,
    mp_srcptr   numa,
    mp_size_t     na,
    mp_srcptr   numb,
    mp_size_t     nb,
    int       adjust,
    int          cnt
) {
    mp_size_t nq = na + adjust - nb;
    mp_size_t ni = nb - nq;

    TEMP_DECL;
    mp_ptr numa2 = TALLOC_TYPE(nq * 2 + 1, mp_limb_t);
    mp_ptr numb2;

    if (cnt) {
        numb2 = TALLOC_TYPE(nq, mp_limb_t);
        lmmp_shl_(numb2, numb + ni, nq, cnt);
        numb2[0] |= numb[ni - 1] >> (LIMB_BITS - cnt);

        mp_limb_t cy = lmmp_shl_(numa2, numa + na - 2 * nq, 2 * nq, cnt);
        if (adjust) {
            numa2[2 * nq] = cy;
            ++numa2;  // 与 numa[na-2*nq+adjust] 对齐
        } else {
            numa2[0] |= numa[na - 2 * nq - 1] >> (LIMB_BITS - cnt);
        }
    } else {
        numb2 = (mp_ptr)numb + ni;
        lmmp_copy(numa2, numa + na - 2 * nq, 2 * nq);
        if (adjust) {
            numa2[2 * nq] = 0;
            ++numa2;
        }
    }

    /*
    忽略低段相当于把被除数与除数截断至高 2*nq / nq 个归一化 limb：
        0 <= [numa2,2*nq] < B^(2*nq),  B^nq/2 <= [numb2,nq] < B^nq
    可得截断试商 Q_h = floor(numa2 / numb2) 满足 Q <= Q_h <= Q + 2。
    */
    if (nq == 1)
        lmmp_div_1_s_(dstq, numa2, 2, *numb2);
    else if (nq == 2)
        lmmp_div_2_s_(dstq, numa2, 4, numb2);
    else
        lmmp_div_dispatch_s_(dstq, numa2, 2 * nq, numb2, nq);

    // 仅看首个被忽略的除数 limb：乘积半高界若超过部分余数顶 limb，必有 Q_h >= Q + 1（可筛掉全部 Q+2）
    mp_limb_t top_ign = cnt ? ((numb[ni - 1] << cnt) | ((ni >= 2 ? numb[ni - 2] : 0) >> (LIMB_BITS - cnt)))
                            : numb[ni - 1];
    mp_limb_t h = (top_ign >> (LIMB_BITS / 2)) * (dstq[nq - 1] >> (LIMB_BITS / 2));
    mp_limb_t rnb = 0;
    mp_size_t nr = nq;

    if (h > numa2[nq - 1]) {
        lmmp_dec(dstq);
        rnb = lmmp_add_n_(numa2, numa2, numb2, nq);
    }

    // 还原部分余数移位，并扣除被截半 limb（numb[ni] 低 LIMB_BITS-cnt 位）的影响
    if (cnt) {
        numa2[nq] = rnb;
        ++nr;
        --ni;
        lmmp_shl_(numa2, numa2, nr, LIMB_BITS - cnt);
        numa2[0] |= numa[ni] & (LIMB_MAX >> cnt);
        mp_limb_t cy = lmmp_submul_1_(numa2, dstq, nq, numb[ni] & (LIMB_MAX >> cnt));
        rnb = -(numa2[nq] < cy);
        numa2[nq] -= cy;
    }

    if (ni == 0) {
        if (dstr) {
            if (rnb)
                lmmp_add_n_(dstr, numa2, numb, nr);
            else
                lmmp_copy(dstr, numa2, nr);
        }
    } else if (dstr && dstr != numb && nq < MUL_TOOM22_THRESHOLD && ni > PART_SIZE) {
        lmmp_div_submul_unbalance_(dstr, numa, numa2, nr, dstq, nq, numb, ni, &rnb);
        if (rnb)
            lmmp_add_n_(dstr, dstr, numb, nb);
    } else {
        mp_ptr tp = TALLOC_TYPE(nb, mp_limb_t);
        tp[nb - 1] = 0;
        if (ni < nq)
            lmmp_mul_(tp, dstq, nq, numb, ni);
        else
            lmmp_mul_(tp, numb, ni, dstq, nq);

        if (dstr) {
            mp_ptr remptr = (dstr == numb) ? tp : dstr;
            mp_limb_t cy = lmmp_sub_n_(remptr, numa, tp, ni);
            rnb -= lmmp_sub_nc_(remptr + ni, numa2, tp + ni, nr, cy);
            if (rnb)
                lmmp_add_n_(dstr, remptr, numb, nb);
            else if (dstr != remptr)
                lmmp_copy(dstr, remptr, nb);
        } else {
            int hcmp = lmmp_cmp_(numa2, tp + ni, nr);
            if (hcmp < 0)
                --rnb;
            else if (hcmp == 0)
                rnb -= (lmmp_cmp_(numa, tp, ni) < 0);
        }
    }

    if (rnb)
        lmmp_dec(dstq);

    TEMP_FREE;
}

void lmmp_div_(mp_ptr dstq, mp_ptr dstr, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb) {
    lmmp_param_assert(na >= nb);
    lmmp_param_assert(numa != NULL && numb != NULL && nb > 0);
    lmmp_param_assert(numb[nb - 1] > 0);

    if (nb == 1) {
        mp_limb_t rem = lmmp_div_1_(dstq, numa, na, *numb);
        if (dstr)
            *dstr = rem;
        return;
    }
    if (nb == 2) {
        mp_limb_t brem[2] = {numb[0], numb[1]};
        lmmp_div_2_(dstq, numa, na, brem);
        if (dstr) {
            dstr[0] = brem[0];
            dstr[1] = brem[1];
        }
        return;
    }
    int adjust = numa[na - 1] >= numb[nb - 1];
    mp_size_t nq = na + adjust - nb;
    if (nq == 0) {
        if (dstq)
            dstq[0] = 0;
        if (dstr && dstr != numa)
            lmmp_copy(dstr, numa, nb);
        return;
    }

    int cnt = lmmp_leading_zeros_(numb[nb - 1]);

    TEMP_DECL;
    if (!dstq)
        dstq = TALLOC_TYPE(na - nb + 1, mp_limb_t);
    dstq[na - nb] = 0;

    if (nq >= nb)
        lmmp_div_large_q_(dstq, dstr, numa, na, numb, nb, adjust, cnt);
    else
        lmmp_div_small_q_(dstq, dstr, numa, na, numb, nb, adjust, cnt);

    TEMP_FREE;
}
