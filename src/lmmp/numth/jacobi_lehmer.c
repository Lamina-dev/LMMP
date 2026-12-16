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

#include "impl/jacobi.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "numth/gcd.h"

/*
    127 位顶端对齐近似窗口 + break-before 停机，同步推进 5-bit Jacobi 状态机。
    q == 1 与 q == 2 走无除法快路径，其余走 uh / (vh + 1) 下界估计与减法校正。
*/
int lmmp_jacobi_lehmer2_(mp_limb_t* pu00, mp_limb_t* pu01, mp_limb_t* pu10, mp_limb_t* pu11,
                         unsigned int* jbits, mp_srcptr ap, mp_srcptr bp, mp_size_t n) {
    lmmp_debug_assert(n >= 3);
    lmmp_debug_assert(ap[n - 1] != 0);

    mp_limb_t xh, xl, yh, yl;
    int kz = lmmp_limb_bits_(ap[n - 1]);
    if (kz >= 64) {
        xh = ap[n - 1] >> 1;
        xl = (ap[n - 1] << 63) | (ap[n - 2] >> 1);
        yh = bp[n - 1] >> 1;
        yl = (bp[n - 1] << 63) | (bp[n - 2] >> 1);
    } else if (kz == 63) {
        xh = ap[n - 1];
        xl = ap[n - 2];
        yh = bp[n - 1];
        yl = bp[n - 2];
    } else {
        int sh = 63 - kz; /* [1, 62] */
        xh = (ap[n - 1] << sh) | (ap[n - 2] >> (64 - sh));
        xl = (ap[n - 2] << sh) | (ap[n - 3] >> (64 - sh));
        yh = (bp[n - 1] << sh) | (bp[n - 2] >> (64 - sh));
        yl = (bp[n - 2] << sh) | (bp[n - 3] >> (64 - sh));
    }
    if ((xh == yh && xl == yl) || yh < 2) return 0;

    mp_limb_t u00 = 1, u01 = 0, u10 = 0, u11 = 1;
    mp_limb_t uh = xh, ul = xl, vh = yh, vl = yl;
    unsigned int bits = *jbits;

    for (;;) {
        mp_limb_t q, rl, rh;
        rl = ul - vl;
        rh = uh - vh - (ul < vl);
        if (rh < vh || (rh == vh && rl < vl)) {
            q = 1;
        } else {
            mp_limb_t rl2 = rl - vl;
            mp_limb_t rh2 = rh - vh - (rl < vl);
            if (rh2 < vh || (rh2 == vh && rl2 < vl)) {
                q = 2;
                rl = rl2;
                rh = rh2;
            } else {
                q = uh / (vh + 1);
                mp_limb_t al, ah, bl, bh;
                _umul64to128_(q, vl, &bl, &bh);
                _umul64to128_(q, vh, &al, &ah);
                (void)ah;
                rl = ul - bl;
                rh = uh - al - bh - (ul < bl);
                while (rh > vh || (rh == vh && rl >= vl)) {
                    ++q;
                    mp_limb_t t = rl - vl;
                    int borrow = rl < vl;
                    rl = t;
                    rh = rh - vh - borrow;
                }
            }
        }
        if (rh < 2) break; /* break-before：终态保证 v >= 2^65 */
        bits = lmmp_jacobi_bits_step_(bits, q);
        mp_limb_t a00 = u00, a10 = u10;
        u00 = q * a00 + u01;
        u10 = q * a10 + u11;
        u01 = a00;
        u11 = a10;
        uh = vh;
        ul = vl;
        vh = rh;
        vl = rl;
    }

    if (u00 == 1 && u01 == 0 && u10 == 0 && u11 == 1) return 0;
    *pu00 = u00;
    *pu01 = u01;
    *pu10 = u10;
    *pu11 = u11;
    *jbits = bits;
    return 1;
}

/*
    将已归约至 bn <= 2 且 an >= bn 的数对收尾计算 Jacobi 符号。
    允许 bp 为偶数（此时 ap 必为奇数且 ap > bp >= 2）。
*/
int lmmp_jacobi_finish_(mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn, unsigned int jbits) {
    if (bn == 0) {
        return (an == 1 && ap[0] == 1) ? lmmp_jacobi_bits_sign_(jbits) : 0;
    }
    lmmp_jacobi_bits_check_(jbits, ap[0], bp[0]);

    int j;
    if ((bp[0] & 1) == 1) {
        if (bn == 1 && bp[0] == 1) return lmmp_jacobi_bits_sign_(jbits);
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

/*
    不平衡预归约：在进入 Lehmer 或 HGCD 前，将悬殊比例（>= 2x）快速拉近至
    平衡范围，或直接求得结果（返回 1 并写入 *presult）。
    入口满足：cur_b > 1 为奇数，pre0/pre1 容量各 >= min(an, bn) + 1。
*/
int lmmp_jacobi_prereduce_(mp_srcptr* pap, mp_size_t* pan, mp_srcptr* pbp, mp_size_t* pbn,
                           mp_ptr pre0, mp_ptr pre1, int* psign, int* presult) {
    mp_srcptr cur_a = *pap;
    mp_size_t na = *pan;
    mp_srcptr cur_b = *pbp;
    mp_size_t nb = *pbn;
    int sign = *psign;

    for (;;) {
        if (nb == 1) {
            int j = (na == 1) ? lmmp_jacobi_11_(cur_a[0], cur_b[0]) : lmmp_jacobi_1_(cur_a, na, cur_b[0]);
            *presult = (sign & 2) ? -j : j;
            return 1;
        }
        if (nb == 2) {
            int j = (na == 1) ? lmmp_jacobi_1n_(cur_a[0], cur_b, 2)
                    : (na == 2) ? lmmp_jacobi_22_(cur_a, cur_b)
                                : lmmp_jacobi_2_(cur_a, na, cur_b);
            *presult = (sign & 2) ? -j : j;
            return 1;
        }
        if (na == 1) {
            int j = lmmp_jacobi_1n_(cur_a[0], cur_b, nb);
            *presult = (sign & 2) ? -j : j;
            return 1;
        }
        if (na == 2) {
            int j = lmmp_jacobi_2n_(cur_a, cur_b, nb);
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
            while (cur_a[w] == 0) ++w;
            int tz_bits = lmmp_tailing_zeros_(cur_a[w]);
            if (tz_bits & 1) {
                sign ^= (int)(cur_b[0] ^ (cur_b[0] >> 1));
            }
            mp_ptr buf_odd = (cur_a == pre0 || cur_a == pre1) ? (mp_ptr)cur_a : ((cur_b == pre0) ? pre1 : pre0);
            mp_size_t new_na = na - w;
            if (tz_bits != 0) {
                lmmp_shr_(buf_odd, cur_a + w, new_na, (mp_size_t)tz_bits);
                if (buf_odd[new_na - 1] == 0) --new_na;
            } else if (buf_odd != cur_a + w) {
                lmmp_copy(buf_odd, cur_a + w, new_na);
            }

            if (new_na == 1 && buf_odd[0] == 1) {
                *presult = 1 - (sign & 2);
                return 1;
            }
            sign ^= (int)(buf_odd[0] & cur_b[0]);
            if (new_na <= 2) {
                int j = (new_na == 1) ? lmmp_jacobi_1_(cur_b, nb, buf_odd[0])
                                      : lmmp_jacobi_2_(cur_b, nb, buf_odd);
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

/*
    Lehmer 主循环：入口要求 an >= bn >= 3，[wa,an] > [wb,bn]，
    (wa[0] | wb[0]) & 1 == 1（任意一方可为偶），wa/wb 容量各 >= an + 1。
*/
int lmmp_jacobi_lehmer_core_(mp_ptr wa, mp_size_t an, mp_ptr wb, mp_size_t bn, unsigned int jbits) {
    lmmp_debug_assert(an >= bn && bn >= 3);
    lmmp_debug_assert(wa[an - 1] != 0 && wb[bn - 1] != 0);
    lmmp_debug_assert(((wa[0] | wb[0]) & 1) == 1);
    lmmp_jacobi_bits_check_(jbits, wa[0], wb[0]);

    TEMP_DECL;
    mp_ptr buf = TALLOC_TYPE(2 * (an + 1) + (an + 2), mp_limb_t);
    mp_ptr t0 = buf;
    mp_ptr t3 = buf + (an + 1);
    mp_ptr q = buf + 2 * (an + 1);

    lmmp_zero(wb + bn, an - bn);
    mp_size_t n = an;

    while (bn > 2) {
        mp_limb_t u00, u01, u10, u11;
        unsigned int step_bits = jbits;
        if (lmmp_jacobi_lehmer2_(&u00, &u01, &u10, &u11, &step_bits, wa, wb, n)) {
            mp_limb_t dlo, dhi, elo, ehi;
            _umul64to128_(u00, u11, &dlo, &dhi);
            _umul64to128_(u01, u10, &elo, &ehi);
            int det = (dhi > ehi || (dhi == ehi && dlo >= elo)) ? 1 : -1;
            mp_limb_t h0, h1;
            if (det > 0) {
                h0 = lmmp_mul_1_(t0, wa, n, u11);
                h1 = lmmp_submul_1_(t0, wb, n, u01);
                lmmp_debug_assert(h0 == h1);
                h0 = lmmp_mul_1_(t3, wb, n, u00);
                h1 = lmmp_submul_1_(t3, wa, n, u10);
                lmmp_debug_assert(h0 == h1);
            } else {
                h0 = lmmp_mul_1_(t0, wb, n, u01);
                h1 = lmmp_submul_1_(t0, wa, n, u11);
                lmmp_debug_assert(h0 == h1);
                h0 = lmmp_mul_1_(t3, wa, n, u10);
                h1 = lmmp_submul_1_(t3, wb, n, u00);
                lmmp_debug_assert(h0 == h1);
            }
            (void)h0;
            (void)h1;

            mp_size_t new_an = lmmp_gcd_norm_(t0, n);
            mp_size_t new_bn = lmmp_gcd_norm_(t3, n);
            jbits = step_bits;
            if (new_an < new_bn || (new_an == new_bn && lmmp_cmp_(t0, t3, new_an) < 0)) {
                LMMP_SWAP(t0, t3, mp_ptr);
                LMMP_SWAP(new_an, new_bn, mp_size_t);
                jbits = lmmp_jacobi_bits_swap_(jbits);
            }
            lmmp_zero(t3 + new_bn, new_an - new_bn);
            LMMP_SWAP(wa, t0, mp_ptr);
            LMMP_SWAP(wb, t3, mp_ptr);
            an = new_an;
            bn = new_bn;
            n = an;
            if (bn > 0) {
                lmmp_jacobi_bits_check_(jbits, wa[0], wb[0]);
            }
        } else {
            lmmp_div_(q, t0, wa, an, wb, bn);
            mp_size_t rn = lmmp_gcd_norm_(t0, bn);
            if (rn == 0) {
                int res = (bn == 1 && wb[0] == 1) ? lmmp_jacobi_bits_sign_(jbits) : 0;
                TEMP_FREE;
                return res;
            }
            jbits = lmmp_jacobi_bits_step_(jbits, q[0]);
            lmmp_zero(t0 + rn, bn - rn);
            mp_ptr old_wa = wa;
            wa = wb;
            wb = t0;
            t0 = old_wa;
            an = bn;
            bn = rn;
            n = an;
            lmmp_jacobi_bits_check_(jbits, wa[0], wb[0]);
        }
    }

    int res = lmmp_jacobi_finish_(wa, an, wb, bn, jbits);
    TEMP_FREE;
    return res;
}

int lmmp_jacobi_lehmer_(mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn) {
    lmmp_param_assert(ap != NULL && bp != NULL);
    lmmp_param_assert(an > 0 && bn > 0);
    lmmp_param_assert(ap[an - 1] != 0 && bp[bn - 1] != 0);
    lmmp_param_assert((bp[0] & 1) == 1);
    lmmp_param_assert(bn > 1 || bp[0] > 1);

    if (bn == 1) return (an == 1) ? lmmp_jacobi_11_(ap[0], bp[0]) : lmmp_jacobi_1_(ap, an, bp[0]);
    if (bn == 2) {
        return (an == 1) ? lmmp_jacobi_1n_(ap[0], bp, 2)
             : (an == 2) ? lmmp_jacobi_22_(ap, bp)
                         : lmmp_jacobi_2_(ap, an, bp);
    }
    if (an == 1) return lmmp_jacobi_1n_(ap[0], bp, bn);
    if (an == 2) return lmmp_jacobi_2n_(ap, bp, bn);

    TEMP_DECL;
    mp_srcptr cur_a = ap, cur_b = bp;
    mp_size_t na = an, nb = bn;
    int sign = 0;

    if (an >= 2 * bn || bn >= 2 * an) {
        mp_size_t stride = LMMP_MIN(an, bn) + 1;
        mp_ptr pre0 = TALLOC_TYPE(2 * stride, mp_limb_t);
        mp_ptr pre1 = pre0 + stride;
        int res = 0;
        if (lmmp_jacobi_prereduce_(&cur_a, &na, &cur_b, &nb, pre0, pre1, &sign, &res)) {
            TEMP_FREE;
            return res;
        }
    }

    mp_size_t cap = LMMP_MAX(na, nb) + 1;
    mp_ptr wa = TALLOC_TYPE(2 * cap, mp_limb_t);
    mp_ptr wb = wa + cap;
    lmmp_copy(wa, cur_a, na);
    lmmp_copy(wb, cur_b, nb);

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

    int res = lmmp_jacobi_lehmer_core_(wa, na, wb, nb, jbits);
    TEMP_FREE;
    return res;
}
