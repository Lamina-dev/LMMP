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
#include "impl/lmmp_macro.h"
#include "impl/longlong.h"
#include "impl/powmod.h"
#include "impl/rand_state.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/mprand.h"
#include "lmmp/numth.h"
#include "lmmp/prime.h"
#include "prime/prime_ctx_n.h"


/* 蒙域加倍 x+x-m。值 < 2m：进位回绕（2x >= B^n）时 B^n 与 m 的差额由
   减法借位在 B^n 下恰巧抵消，回绕结果即 2x-m（见 prob_prime_2.c mont2_dbl）*/
static inline void ipn_mont_dbl_(mp_ptr dst, mp_srcptr x, const lmmp_mont_t* restrict mc) {
    mp_limb_t c = lmmp_add_n_(dst, x, x, mc->n);
    if (c)
        (void)lmmp_sub_n_(dst, dst, mc->m, mc->n);
    else if (lmmp_cmp_(dst, mc->m, mc->n) >= 0)
        lmmp_sub_n_(dst, dst, mc->m, mc->n);
}

/* 蒙域模减 a-b（a,b < m）：借位回绕由加 m 补偿，结果 < m */
static inline void ipn_mont_sub_(mp_ptr dst, mp_srcptr a, mp_srcptr b, const lmmp_mont_t* restrict mc) {
    mp_limb_t bo = lmmp_sub_n_(dst, a, b, mc->n);
    if (bo)
        (void)lmmp_add_n_(dst, dst, mc->m, mc->n);
}

/* 蒙域取负 m-x（x != 0，结果 < m） */
static inline void ipn_mont_neg_(mp_ptr dst, mp_srcptr x, const lmmp_mont_t* restrict mc) {
    (void)lmmp_sub_n_(dst, mc->m, x, mc->n);
}

/* 蒙域模加 a+b（a,b < m）。和 < 2m < B^n+m：进位回绕（和 >= B^n）时
   回绕值 < m，随后减 m 的借位在 B^n 下恰好补回，回绕结果即 a+b-m */
static inline void ipn_mont_add_(mp_ptr dst, mp_srcptr a, mp_srcptr b, const lmmp_mont_t* restrict mc) {
    mp_limb_t c = lmmp_add_n_(dst, a, b, mc->n);
    if (c)
        (void)lmmp_sub_n_(dst, dst, mc->m, mc->n);
    else if (lmmp_cmp_(dst, mc->m, mc->n) >= 0)
        lmmp_sub_n_(dst, dst, mc->m, mc->n);
}

/* 蒙域值模 n 折半 x <- x/2 mod n（n 奇：x 偶直接移位；x 奇先加 n 再移，
   加法进位跨 limb 并入移位高位，B^n 回绕无损：真值 < 2n < 2B^n 且折半
   后 < B^n 可表示） */
static inline void ipn_mont_half_(mp_ptr x, const lmmp_mont_t* restrict mc) {
    mp_size_t n = mc->n;
    mp_limb_t c = (x[0] & 1) ? lmmp_add_n_(x, x, mc->m, n) : 0;
    lmmp_shr_(x, x, n, 1);
    x[n - 1] |= c << (LIMB_BITS - 1);
}

/* d 低位起 0 的个数；调用前应保证 [dp,n] != 0 */
static inline mp_bitcnt_t ipn_ctz_(mp_srcptr dp) {
    mp_size_t z = 0;
    while (dp[z] == 0) z++;
    return (mp_bitcnt_t)z * LIMB_BITS + lmmp_tailing_zeros_(dp[z]);
}

static inline mp_size_t ipn_norm_(mp_srcptr dp, mp_size_t dn) {
    while (dn > 0 && dp[dn - 1] == 0) dn--;
    return dn;
}

/* 只在长模幂结束时分派探测方式，逐位内核不访问 ctx。 */
static inline void ipn_prefix2_(lmmp_mont_t* restrict mc, mp_srcptr d, mp_bitcnt_t dbits,
                                mp_ptr u, mp_ptr restrict prod) {
    mp_size_t nn = mc->n;

    /* 蒙域初值 one+one = 蒙域 2，逐位平方 + bit=1 倍加 */
    ipn_mont_dbl_(u, mc->one, mc);
    for (mp_bitcnt_t i = dbits - 1; i-- > 0;) {
        lmmp_sqr_(prod, u, nn);
        lmmp_mont_redc_(u, prod, mc);
        if ((d[i / LIMB_BITS] >> (i % LIMB_BITS)) & 1)
            ipn_mont_dbl_(u, u, mc);
    }
}

static inline int ipn_tail_(lmmp_mont_t* mc, mp_bitcnt_t t, mp_ptr u, mp_ptr prod) {
    if (!lmmp_cmp_(u, mc->one, mc->n) || !lmmp_cmp_(u, mc->m1, mc->n)) return 1;
    for (; t > 1; --t) {
        lmmp_sqr_(prod, u, mc->n);
        lmmp_mont_redc_(u, prod, mc);
        if (!lmmp_cmp_(u, mc->m1, mc->n)) return 1;
    }
    return 0;
}

static int ipn_sprp_base2_(lmmp_mont_t* mc, mp_srcptr d, mp_bitcnt_t dbits,
                           mp_bitcnt_t t, mp_ptr u, mp_ptr prod) {
    ipn_prefix2_(mc, d, dbits, u, prod);
    return ipn_tail_(mc, t, u, prod);
}

/* 方法 A 的 |D| 和 |Q| 均非零。qabs 为 0 时使用已入蒙域的多 limb 参数。 */
static void ipn_mont_mul_param_(
    mp_ptr    restrict  dst,
    mp_srcptr restrict    x,
    mp_limb_t          qabs,
    int                qneg,
    lmmp_mont_t*         mc,
    const ipn_sdiv_t*    sd,
    mp_srcptr          wide,
    mp_ptr             prod
) {
    if (qabs == 0) {
        lmmp_mul_n_(prod, x, wide, mc->n);
        lmmp_mont_redc_(dst, prod, mc);
    } else {
        lmmp_copy(dst, x, mc->n);
        if (qabs >= 3) ipn_sdiv_mul1_(dst, qabs, sd);
        else if (qabs == 2) ipn_mont_dbl_(dst, dst, mc);
    }
    if (qneg && !lmmp_zero_q_(dst, mc->n))
        ipn_mont_neg_(dst, dst, mc);
}

static inline void ipn_prefix1_(lmmp_mont_t* restrict mc, const ipn_sdiv_t* sd,
                                mp_limb_t a, mp_srcptr d, mp_bitcnt_t dbits,
                                mp_ptr u, mp_ptr restrict prod) {
    mp_size_t nn = mc->n;

    /* 梯子初值 u = a*B^nn mod n = one*a：复用同一乘底内核，免去基底入蒙域的
       全宽 redcify 除法 */
    lmmp_copy(u, mc->one, nn);
    ipn_sdiv_mul1_(u, a, sd);

    for (mp_bitcnt_t i = dbits - 1; i-- > 0;) {
        lmmp_sqr_(prod, u, nn);
        lmmp_mont_redc_(u, prod, mc);
        if ((d[i / LIMB_BITS] >> (i % LIMB_BITS)) & 1)
            ipn_sdiv_mul1_(u, a, sd);
    }
}

static int ipn_sprp_1_(lmmp_mont_t* mc, const ipn_sdiv_t* sd, mp_limb_t a,
                       mp_srcptr d, mp_bitcnt_t dbits, mp_bitcnt_t t, mp_ptr u, mp_ptr prod) {
    ipn_prefix1_(mc, sd, a, d, dbits, u, prod);
    return ipn_tail_(mc, t, u, prod);
}

/* 清缓存后旧组的指数仍有效。除 0 和所有在用编号外至少留一个空位。 */
LMMP_STATIC_ASSERT(PRIME_CTX_SPRP1_CAP + 2 < LIMB_BITS, "root group mask");
static mp_byte_t ipn_new_group_(const prime_ctx_info_t* cur) {
    mp_limb_t used = 1 | ((mp_limb_t)1 << cur->two.group);
    for (unsigned i = 0; i < cur->sprp1_cnt; ++i)
        used |= (mp_limb_t)1 << cur->sprp1[i].group;
    return (mp_byte_t)lmmp_tailing_zeros_(~used);
}

/* 低 limb 只排除不匹配。比较负号时 prod 已结束 REDC，可临时容纳 n-root。 */
static int ipn_match_root_(prime_ctx_cachen_t* cn, mp_srcptr y, mp_srcptr root) {
    if (y[0] == root[0]) return lmmp_cmp_(y, root, cn->nn) == 0;
    if (y[0] != cn->mc.m[0] - root[0]) return 0;
    lmmp_sub_n_(cn->prod, cn->mc.m, root, cn->nn);
    return lmmp_cmp_(y, cn->prod, cn->nn) == 0 ? -1 : 0;
}

/* 命中 ±C 时 y^2=-1，prev 为前一项（若有）。已有 G 时前一步已排除
   ±G 和已有的 ±D。只在尚无 D 且方向相反时用一次蒙乘换掉末次平方。 */
static mp_byte_t ipn_quartic_hit_(lmmp_prime_n_ctx_t* ctx, mp_ptr y, mp_ptr prev, int sc) {
    prime_ctx_cachen_t* cn = &ctx->cache;
    if (!prev) return sc > 0 ? 2 : 6;
    if (cn->roots == 1) {
        cn->u = y;
        cn->bs = cn->root_g;
        cn->root_g = prev;
        cn->roots = 2;
        cn->phase = sc > 0 ? 1 : 7;
        return cn->phase;
    }
    if (cn->roots == 2 && ((sc > 0) != (cn->phase == 1))) {
        lmmp_mul_n_(cn->prod, cn->root_g, cn->root_c, cn->nn);
        lmmp_mont_redc_(cn->b2, cn->prod, &cn->mc);
        cn->roots = 3;
        int sd = ipn_match_root_(cn, prev, cn->b2);
        if (sd) return (mp_byte_t)((cn->phase + 2 + (sd < 0 ? 4 : 0)) & 7);
    }
    prime_ctx_record_composite_(ctx);
    return PRIME_TAG_UNKNOWN;
}

/* x_j = a^(d*2^j)。仅在还允许平方的位置测试已知根，不能越过 x_(t-1)。
   无 C 时保留三项；取得 C 后只需前一项，b2 可永久存 D。 */
static prime_ctx_sprp1_entry_t ipn_observe_(lmmp_prime_n_ctx_t* ctx, mp_limb_t a) {
    prime_ctx_cachen_t* cn = &ctx->cache;
    mp_ptr y = cn->u, prev = cn->bs, old = cn->b2;
    mp_size_t nn = cn->nn;
    for (mp_bitcnt_t j = 0; j < cn->t; ++j) {
        if (y[0] == cn->mc.one[0] && !lmmp_cmp_(y, cn->mc.one, nn))
            return prime_fact_(a, j == 0, j);
        if (y[0] == cn->mc.m1[0] && !lmmp_cmp_(y, cn->mc.m1, nn)) {
            prime_ctx_sprp1_entry_t e = prime_fact_(a, 1, j + 1);
            if (!j) return e;
            if (cn->roots) {
                /* 前一步已排除 ±C，另一对四次根证明合数，本项本身仍通过。 */
                prime_ctx_record_composite_(ctx);
                return e;
            }
            cn->group = ipn_new_group_(&ctx->current);
            cn->u = y;
            cn->bs = cn->root_c;
            cn->root_c = prev;
            cn->roots = 1;
            cn->b2 = old;
            e.tag = 2;
            if (j >= 2) {
                cn->b2 = cn->root_g;
                cn->root_g = old;
                cn->roots = 2;
                cn->phase = e.tag = 1;
            }
            e.group = cn->group;
            return e;
        }
        if (j + 1 == cn->t) break;
        if (cn->roots) {
            int sc = ipn_match_root_(cn, y, cn->root_c);
            if (sc) {
                prime_ctx_sprp1_entry_t e = prime_fact_(a, 1, j + 2);
                e.tag = ipn_quartic_hit_(ctx, y, j ? prev : NULL, sc);
                if (e.tag != PRIME_TAG_UNKNOWN) e.group = cn->group;
                return e;
            }
            if (cn->roots >= 2 && j + 2 < cn->t) {
                int sg = ipn_match_root_(cn, y, cn->root_g);
                int sd = !sg && cn->roots == 3 ? ipn_match_root_(cn, y, cn->b2) : 0;
                if (sg || sd) {
                    prime_ctx_sprp1_entry_t e = prime_fact_(a, 1, j + 3);
                    e.tag = (mp_byte_t)((cn->phase + (sd ? 2 : 0) + (sg + sd < 0 ? 4 : 0)) & 7);
                    e.group = cn->group;
                    return e;
                }
            }
        }
        mp_ptr dst = cn->roots ? prev : old;
        lmmp_sqr_(cn->prod, y, nn);
        lmmp_mont_redc_(dst, cn->prod, &cn->mc);
        old = prev;
        prev = y;
        y = dst;
    }
    return prime_fact_(a, 0, cn->t);
}

/* 已完成 prepare。随机轮走实算，不从派生记录增加独立轮数。 */
static bool ipn_ctx_short_(lmmp_prime_n_ctx_t* ctx, mp_limb_t a,
                           const prime_ctx_refine_t* pending, mp_byte_t aux) {
    prime_ctx_cachen_t* cn = &ctx->cache;
    if (a == 2) ipn_prefix2_(&cn->mc, cn->d, cn->dbits, cn->u, cn->prod);
    else ipn_prefix1_(&cn->mc, &cn->sd, a, cn->d, cn->dbits, cn->u, cn->prod);
    if (!ctx->np) {
        bool pass = ipn_tail_(&cn->mc, cn->t, cn->u, cn->prod);
        prime_ctx_record_sprp_1_(ctx, a, pass);
        return pass;
    }
    prime_ctx_sprp1_entry_t e = ipn_observe_(ctx, a);
    e.aux = aux;
    if (pending && pending->weak) prime_ctx_refine_(ctx, pending, &e);
    prime_ctx_merge_(ctx, e);
    return e.mr == LMMP_PRIME_TRUTH_YES;
}

/* 滑窗入口共用这一分配规则。t>=3 时 b2 随时可能被 D 占用。 */
static mp_ptr ipn_windows_(lmmp_prime_n_ctx_t* ctx, mp_ptr* b2) {
    prime_ctx_cachen_t* cn = &ctx->cache;
    mp_size_t ppn = cn->nn << (lmmp_powmod_win_size_(cn->dbits) - 1);
    bool separate = ctx->np && cn->t >= 3;
    mp_ptr pp = prime_ctx_ensure_pp_(ctx, ppn + (separate ? cn->nn : 0));
    *b2 = separate ? pp + ppn : NULL;
    return pp;
}

/* 单 limb 候选耗尽，继续查 B+1,B+3,...。若 n 为合数，至迟在最小素因子
   处遇到 0。若 n 为素数，非平凡二次特征在 n 以前已取到负号。
   选中后将 |D| 和 |Q| 分别转换到蒙域，仍使用同一条 Lucas 幂链。 */
static int ipn_selfridge_wide_(mp_ptr dp, mp_ptr qp, mp_ptr prod, const lmmp_mont_t* mc) {
    mp_size_t nn = mc->n;
    lmmp_zero(dp, nn);
    dp[0] = dp[1] = 1;
    mp_size_t dn = 2;
    for (;;) {
        int j = lmmp_jacobi_(mc->m, nn, dp, dn);
        if (j == 0) return -1;
        if (j < 0) break;
        if (lmmp_add_1_(dp, dp, dn, 2)) {
            lmmp_debug_assert(dn < nn);
            dp[dn++] = 1;
        }
    }
    int neg = (dp[0] & 2) != 0;
    lmmp_shr_(qp, dp, nn, 2);
    if (neg) lmmp_inc(qp);
    lmmp_mont_redcify_(dp, dp, nn, prod, mc->m);
    lmmp_mont_redcify_(qp, qp, nn, prod, mc->m);
    return neg;
}

/*
    强 Lucas-Selfridge 测试（U 阶梯，Hackman 平方型公式，P=1 特化）。
    阶梯递推（蒙域，Q^k 链整体取消，Q^d 于末尾一次性恢复）：
      U_{2k}   = U_{k+1}^2 - (U_{k+1}-U_k)^2
      U_{2k+1} = U_{k+1}^2 - Q*U_k^2
      U_{2k+2} = U_{2k+1} - Q*U_{2k}（bit=1 时经递推免去第三次平方）
    单 limb 参数时每 bit 3 次平方、3 次 REDC 和 O(nn) 标量运算。
    方法 A 依次检查 5,-7,9,...，在尝试 17 前排除完全平方。
    已确认的连续前缀可从末项恢复，符号为 0 表示找到了真因子。
*/
static void ipn_lucas_i_(
    mp_srcptr               np,
    mp_size_t               nn,
    lmmp_mont_t* restrict   mc,
    const ipn_sdiv_t*       sd,
    mp_ptr       restrict prod,
    bool              need_bfw,
    int*            std_ok_out,
    int*            bfw_ok_out,
    int*             is_sq_out,
    prime_ctx_info_t* facts
) {
    mp_limb_t Dabs = facts && facts->last_dabs ? facts->last_dabs : 5;
    int Dneg = (Dabs & 2) != 0;
    int is_sq = -1;
    for (;;) {
        unsigned saved = facts ? prime_ctx_jacobi_(facts, Dabs) : 0;
        int j;
        if (saved) {
            j = saved == PRIME_J_ZERO ? 0 : saved == PRIME_J_POS ? 1 : -1;
            if (Dneg && (np[0] & 2)) j = -j;
        } else {
            /* 方法 A 有 D ≡ 1 (mod 4)，故 (D|n) = (n|Dabs)。 */
            j = lmmp_jacobi_1_(np, nn, Dabs);
        }
        /* 17 前的平方检查尚未求 (17/n)。超过单 limb 后仅保留完整的单 limb 前缀。 */
        if (facts && (j != 1 || Dabs == 15 || Dabs == LIMB_MAX)) {
            facts->last_dabs = Dabs;
            facts->last_j = (signed char)j;
        }
        if (j == 0) {
            *std_ok_out = 0;
            *bfw_ok_out = 0;
            *is_sq_out = is_sq;
            return;
        }
        if (j == -1) break;
        if (Dabs == LIMB_MAX) {
            Dabs = 0;
            break;
        }
        Dabs += 2;
        Dneg ^= 1;
        if (Dabs == 17) {
            is_sq = lmmp_perfsqr_root_(NULL, np, nn) ? 1 : 0;
            if (is_sq) {
                *std_ok_out = 0;
                *bfw_ok_out = 0;
                *is_sq_out = 1;
                return;
            }
        }
    }
    if (is_sq < 0) is_sq = 0;
    *is_sq_out = is_sq;

    TEMP_DECL;
    /* Q = (1-D)/4，可为负；d*2^s = n+1 */
    mp_ptr wide_d = NULL, wide_q = NULL;
    mp_limb_t Qabs = (Dabs >> 2) + Dneg;
    if (!Dabs) {
        wide_d = TALLOC_TYPE(2 * nn, mp_limb_t);
        wide_q = wide_d + nn;
        Dneg = ipn_selfridge_wide_(wide_d, wide_q, prod, mc);
        if (Dneg < 0) {
            *std_ok_out = *bfw_ok_out = 0;
            TEMP_FREE;
            return;
        }
        Qabs = 0;
    }

    /*
         [prod(2n)]   平方全积（REDC 被归约数，调用者段）
         [np1(n+1)]   n+1（防全 1 顶进位越顶）→ d 所在段
         [Uk|Uk1(2n)] U 阶梯状态对 (U_k, U_{k+1})
         [T1|T2|T3(3n)] 差值平方 / A / B 载体与标量乘输出
    */
    mp_ptr restrict arena = TALLOC_TYPE(6 * nn + 1, mp_limb_t);
    mp_ptr np1 = arena;
    mp_ptr Uk = np1 + nn + 1, Uk1 = Uk + nn;
    mp_ptr T1 = Uk1 + nn, T2 = T1 + nn, T3 = T2 + nn;

    lmmp_copy(np1, np, nn);
    np1[nn] = 0;
    lmmp_inc(np1);
    mp_bitcnt_t s = ipn_ctz_(np1);
    mp_ptr d = np1 + s / LIMB_BITS;
    mp_size_t dn = ipn_norm_(d, nn + 1 - s / LIMB_BITS);
    lmmp_shr_(d, d, dn, s % LIMB_BITS);
    dn = ipn_norm_(d, dn);

    /* 阶梯初态 k=1：(U_1, U_2) = (1, 1)（P=1, U_0=0 → U_2 与 Q 无关） */
    lmmp_copy(Uk, mc->one, nn);
    lmmp_copy(Uk1, mc->one, nn);

    mp_bitcnt_t dbits = (dn - 1) * LIMB_BITS + lmmp_limb_bits_(d[dn - 1]);
    for (mp_bitcnt_t i = dbits - 1; i-- > 0;) {
        ipn_mont_sub_(T1, Uk1, Uk, mc);                       /* (U_{k+1}-U_k)R */
        lmmp_sqr_(prod, Uk1, nn);
        lmmp_mont_redc_(T2, prod, mc);                        /* A = U_{k+1}^2 R */
        lmmp_sqr_(prod, Uk, nn);
        lmmp_mont_redc_(T3, prod, mc);                        /* B = U_k^2 R */
        lmmp_sqr_(prod, T1, nn);
        lmmp_mont_redc_(T1, prod, mc);                        /* D = (U_{k+1}-U_k)^2 R */
        ipn_mont_mul_param_(Uk, T3, Qabs, !Dneg, mc, sd, wide_q, prod); /* Q*U_k^2 R */
        ipn_mont_sub_(Uk1, T2, Uk, mc);                       /* U_{2k+1} = A - Q*B */
        ipn_mont_sub_(Uk, T2, T1, mc);                        /* U_{2k}   = A - D */
        if ((d[i / LIMB_BITS] >> (i % LIMB_BITS)) & 1) {
            ipn_mont_mul_param_(T3, Uk, Qabs, !Dneg, mc, sd, wide_q, prod); /* Q*U_{2k} R */
            mp_ptr sw = Uk; Uk = Uk1; Uk1 = sw;               /* (U_{2k+1}, _) */
            ipn_mont_sub_(Uk1, Uk, T3, mc);                   /* U_{2k+2} = U_{2k+1} - Q*U_{2k} */
        }
    }

    int hit = lmmp_zero_q_(Uk, nn);
    ipn_mont_dbl_(T1, Uk1, mc);
    ipn_mont_sub_(T1, T1, Uk, mc);         /* V_d = 2U_{d+1} - U_d */
    hit |= lmmp_zero_q_(T1, nn);
    if ((hit && need_bfw) || s > 1) {
        lmmp_sqr_(prod, T1, nn);
        lmmp_mont_redc_(T2, prod, mc);     /* V_d^2 R */
        lmmp_sqr_(prod, Uk, nn);
        lmmp_mont_redc_(Uk, prod, mc);     /* U_d^2 R */
        ipn_mont_mul_param_(T3, Uk, Dabs, 0, mc, sd, wide_d, prod);
        if (!Dneg)
            ipn_mont_sub_(T2, T2, T3, mc);
        else
            ipn_mont_add_(T2, T2, T3, mc);
        ipn_mont_half_(T2, mc);
        ipn_mont_half_(T2, mc);
        for (; s > 1; s--) {
            ipn_mont_dbl_(T3, T2, mc);
            lmmp_sqr_(prod, T1, nn);
            lmmp_mont_redc_(Uk, prod, mc);
            lmmp_sqr_(prod, T2, nn);
            lmmp_mont_redc_(T2, prod, mc);
            ipn_mont_sub_(T1, Uk, T3, mc);
            hit |= lmmp_zero_q_(T1, nn);
        }
        *std_ok_out = hit ? 1 : 0;
        if (!hit) {
            *bfw_ok_out = 0;
        } else if (need_bfw) {
            int bfw = 1;
            lmmp_sqr_(prod, T1, nn);
            lmmp_mont_redc_(Uk, prod, mc);
            ipn_mont_dbl_(T3, T2, mc);
            ipn_mont_sub_(T1, Uk, T3, mc);
            ipn_mont_mul_param_(Uk, mc->one, Qabs, !Dneg, mc, sd, wide_q, prod);
            ipn_mont_dbl_(T3, Uk, mc);
            if (lmmp_cmp_(T1, T3, nn) != 0)
                bfw = 0;
            else if (lmmp_cmp_(T2, Uk, nn) != 0) {
                ipn_mont_neg_(T3, Uk, mc);
                if (lmmp_cmp_(T2, T3, nn) != 0) bfw = 0;
            }
            *bfw_ok_out = bfw;
        } else {
            *bfw_ok_out = -1;
        }
    } else {
        *std_ok_out = hit ? 1 : 0;
        *bfw_ok_out = hit ? -1 : 0;
    }

    TEMP_FREE;
}

bool lmmp_ipn_sprp_1_entered_(mp_srcptr np, mp_size_t nn, mp_limb_t base, lmmp_prime_n_ctx_t* ctx) {
    if (ctx != NULL) {
        prime_ctx_refine_t pending = {0};
        mp_byte_t aux = 0;
        if (ctx->np) {
            prime_ctx_sprp1_entry_t e = prime_ctx_infer_(&ctx->current, base, &pending);
            aux = e.aux;
            if (e.mr != LMMP_PRIME_TRUTH_UNKNOWN) {
                if (e.aux & PRIME_REPLACEABLE) prime_ctx_merge_(ctx, e);
                return e.mr == LMMP_PRIME_TRUTH_YES;
            }
        }
        prime_ctx_prepare_n_(ctx, np, nn);
        return ipn_ctx_short_(ctx, base, &pending, aux);
    }

    TEMP_DECL;
    mp_size_t mn = lmmp_mont_need_(nn, 1);
    mp_ptr restrict arena = TALLOC_TYPE(mn + 5 * nn, mp_limb_t);
    mp_ptr prod = arena + mn;
    mp_ptr d = prod + 2 * nn;
    mp_ptr u = d + nn;
    mp_ptr nm1 = u + nn;

    lmmp_mont_t mc;
    ipn_sdiv_t sd;
    lmmp_mont_init_(&mc, np, nn, arena, 1, prod);
    if (base != 2) ipn_sdiv_init_(&sd, np, nn);

    lmmp_copy(nm1, np, nn);
    lmmp_dec(nm1);
    mp_bitcnt_t t = ipn_ctz_(nm1);
    mp_size_t dn = ipn_norm_(nm1 + t / LIMB_BITS, nn - t / LIMB_BITS);
    lmmp_shr_(d, nm1 + t / LIMB_BITS, dn, t % LIMB_BITS);
    dn = ipn_norm_(d, dn);
    mp_bitcnt_t dbits = (dn - 1) * LIMB_BITS + lmmp_limb_bits_(d[dn - 1]);

    int ok = (base == 2)
           ? ipn_sprp_base2_(&mc, d, dbits, t, u, prod)
           : ipn_sprp_1_(&mc, &sd, base, d, dbits, t, u, prod);
    lmmp_mont_free_(&mc);
    TEMP_FREE;
    return ok != 0;
}

bool lmmp_sprp_test_n_1_(mp_srcptr np, mp_size_t nn, mp_limb_t base, lmmp_prime_n_ctx_t* ctx) {
    lmmp_param_assert(np != NULL);
    lmmp_param_assert(nn > 2);
    lmmp_param_assert(np[nn - 1] > 0);
    lmmp_param_assert((np[0] & 1) == 1);
    lmmp_param_assert(base >= 2);

    prime_ctx_enter_n_(ctx, np, nn);
    return lmmp_ipn_sprp_1_entered_(np, nn, base, ctx);
}

bool lmmp_sprp_test_n_(
    mp_srcptr np, mp_size_t nn, mp_srcptr base, mp_size_t bn, lmmp_prime_n_ctx_t* ctx
) {
    lmmp_param_assert(np != NULL);
    lmmp_param_assert(nn > 2);
    lmmp_param_assert(np[nn - 1] > 0);
    lmmp_param_assert((np[0] & 1) == 1);
    lmmp_param_assert(base != NULL);
    lmmp_param_assert(bn > 0);
    if (bn > 1) lmmp_param_assert(base[bn - 1] > 0);
    lmmp_param_assert(bn <= nn);
    if (bn == 1) {
        lmmp_param_assert(base[0] >= 2);
        return lmmp_sprp_test_n_1_(np, nn, base[0], ctx);
    }
#if LMMP_DEBUG_PARAM_ASSERT_CHECK == 1
    if (bn == nn) {
        lmmp_param_assert(lmmp_cmp_(base, np, nn) < 0);
        if (base[0] + 1 == np[0]) {
            mp_limb_t diff = np[0] - base[0];
            bool is_nm1 = (diff == 1) && (lmmp_cmp_(base + 1, np + 1, nn - 1) == 0);
            lmmp_param_assert(!is_nm1);
        }
    }
#endif

    prime_ctx_enter_n_(ctx, np, nn);
    if (ctx != NULL) {
        prime_ctx_prepare_n_(ctx, np, nn);
        prime_ctx_cachen_t* cn = &ctx->cache;
        mp_ptr scratch;
        mp_ptr pp = ipn_windows_(ctx, &scratch);

        lmmp_copy(cn->bs, base, bn);
        if (bn < nn) lmmp_zero(cn->bs + bn, nn - bn);
        lmmp_powmod_odd_mont_(cn->u, cn->bs, cn->d, cn->dn, &cn->mc,
                              scratch ? scratch : cn->b2, cn->prod, pp);
        bool pass = ipn_tail_(&cn->mc, cn->t, cn->u, cn->prod);
        if (!pass) prime_ctx_record_composite_(ctx);
        return pass;
    }

    TEMP_DECL;
    mp_ptr nm1 = TALLOC_TYPE(nn, mp_limb_t);
    lmmp_copy(nm1, np, nn);
    lmmp_dec(nm1);
    mp_bitcnt_t t = ipn_ctz_(nm1);
    mp_size_t dn = ipn_norm_(nm1 + t / LIMB_BITS, nn - t / LIMB_BITS);
    mp_ptr d = TALLOC_TYPE(dn, mp_limb_t);
    lmmp_shr_(d, nm1 + t / LIMB_BITS, dn, t % LIMB_BITS);
    dn = ipn_norm_(d, dn);
    mp_bitcnt_t dbits = (dn - 1) * LIMB_BITS + lmmp_limb_bits_(d[dn - 1]);

    mp_size_t mn = lmmp_mont_need_(nn, 1);
    mp_size_t ppn = (mp_size_t)nn << (lmmp_powmod_win_size_(dbits) - 1);
    mp_ptr restrict arena = TALLOC_TYPE(mn + 5 * nn + ppn, mp_limb_t);
    mp_ptr prod = arena + mn;
    mp_ptr u = prod + 2 * nn;
    mp_ptr bs = u + nn;
    mp_ptr b2 = bs + nn;
    mp_ptr pp = b2 + nn;

    lmmp_mont_t mc;
    lmmp_mont_init_(&mc, np, nn, arena, 1, prod);
    lmmp_copy(bs, base, bn);
    if (bn < nn) lmmp_zero(bs + bn, nn - bn);
    lmmp_powmod_odd_mont_(u, bs, d, dn, &mc, b2, prod, pp);

    bool pass = false;
    if (lmmp_cmp_(u, mc.one, nn) == 0 || lmmp_cmp_(u, mc.m1, nn) == 0) {
        pass = true;
    } else {
        for (mp_bitcnt_t j = t - 1; j > 0; j--) {
            lmmp_sqr_(prod, u, nn);
            lmmp_mont_redc_(u, prod, &mc);
            if (lmmp_cmp_(u, mc.m1, nn) == 0) {
                pass = true;
                break;
            }
        }
    }
    lmmp_mont_free_(&mc);
    TEMP_FREE;
    return pass;
}

bool lmmp_strong_lucas_test_n_(mp_srcptr np, mp_size_t nn, lmmp_prime_n_ctx_t* ctx) {
    lmmp_param_assert(np != NULL);
    lmmp_param_assert(nn > 2);
    lmmp_param_assert(np[nn - 1] > 0);
    lmmp_param_assert((np[0] & 1) == 1);

    prime_ctx_enter_n_(ctx, np, nn);
    bool want_bfw = prime_ctx_want_bfw_(ctx);
    if (ctx != NULL) {
        int cached = want_bfw ? ctx->current.lucas_bfw : ctx->current.lucas_std;
        if (cached != LMMP_PRIME_TRUTH_UNKNOWN) return cached == LMMP_PRIME_TRUTH_YES;
        prime_ctx_prepare_n_(ctx, np, nn);
        prime_ctx_cachen_t* cn = &ctx->cache;
        int std_ok = -1, bfw_ok = -1, is_sq = -1;
        ipn_lucas_i_(np, nn, &cn->mc, &cn->sd, cn->prod, want_bfw, &std_ok, &bfw_ok, &is_sq,
                     ctx->np ? &ctx->current : NULL);
        if (is_sq >= 0) prime_ctx_record_square_(ctx, is_sq != 0);
        prime_ctx_record_lucas_(ctx, std_ok, bfw_ok);
        return want_bfw ? (bfw_ok != 0) : (std_ok != 0);
    }

    TEMP_DECL;
    lmmp_mont_t mc;
    ipn_sdiv_t sd;
    mp_size_t mn = lmmp_mont_need_(nn, 1);
    mp_ptr restrict arena = TALLOC_TYPE(mn + 2 * nn, mp_limb_t);
    lmmp_mont_init_(&mc, np, nn, arena, 1, arena + mn);
    ipn_sdiv_init_(&sd, np, nn);
    int std_ok = -1, bfw_ok = -1, is_sq = -1;
    ipn_lucas_i_(np, nn, &mc, &sd, arena + mn, false, &std_ok, &bfw_ok, &is_sq, NULL);
    lmmp_mont_free_(&mc);
    TEMP_FREE;
    return std_ok != 0;
}

/*
    大整数概率性检验核心。基底 2 MR 通过后追加 r1 轮单 limb 基底和
    rn 轮全域随机基底，最后检查 BFW 强 Lucas。
*/
LMMP_NOINLINE static int ipn_core_i_(
    mp_srcptr np, mp_size_t nn, lmmp_prime_n_ctx_t* ctx, int r1, int rn
) {
    if (ctx != NULL) {
        /* 固定基底先查已有关系。只有追加随机轮或 Lucas 时才另需蒙域。 */
        if (!lmmp_ipn_sprp_1_entered_(np, nn, 2, ctx) ||
            ctx->current.result == LMMP_PRIME_COMPOSITE)
            return LMMP_PRIME_COMPOSITE;
        prime_ctx_cachen_t* cn = &ctx->cache;
        if (!cn->mc_ready && (r1 || rn || ctx->current.lucas_bfw == LMMP_PRIME_TRUTH_UNKNOWN))
            prime_ctx_prepare_n_(ctx, np, nn);

        for (int r = r1; r > 0; r--) {
            mp_limb_t a;
            do {
                a = lmmp_randlimb_();
            } while (a < 3);
            if (!ipn_ctx_short_(ctx, a, NULL, 0) || ctx->current.result == LMMP_PRIME_COMPOSITE)
                return LMMP_PRIME_COMPOSITE;
        }

        if (rn > 0) {
            mp_ptr scratch;
            mp_ptr pp = ipn_windows_(ctx, &scratch);
            mp_hlimb_t tb = lmmp_limb_bits_(np[nn - 1]);
            mp_limb_t tmask = (tb == LIMB_BITS) ? ~(mp_limb_t)0 : (((mp_limb_t)1 << tb) - 1);
            for (int r = rn; r > 0; r--) {
                for (;;) {
                    lmmp_random_(cn->bs, nn);
                    cn->bs[nn - 1] &= tmask;
                    /* n 为奇数，n-1 只有最低 limb 不同。 */
                    int hi = lmmp_cmp_(cn->bs + 1, np + 1, nn - 1);
                    if ((hi < 0 || (hi == 0 && cn->bs[0] < np[0] - 1)) &&
                        (cn->bs[0] >= 2 || !lmmp_zero_q_(cn->bs + 1, nn - 1))) {
                        break;
                    }
                }
                mp_size_t bw = nn;
                while (bw > 1 && cn->bs[bw - 1] == 0) bw--;
                if (bw == 1) {
                    /* 尾部可能覆盖 bs 或交换其指针，按值传递抽出的基底。 */
                    mp_limb_t a = cn->bs[0];
                    if (!ipn_ctx_short_(ctx, a, NULL, 0) || ctx->current.result == LMMP_PRIME_COMPOSITE)
                        return LMMP_PRIME_COMPOSITE;
                    continue;
                }
                lmmp_powmod_odd_mont_(cn->u, cn->bs, cn->d, cn->dn, &cn->mc,
                                      scratch ? scratch : cn->b2, cn->prod, pp);
                if (!ipn_tail_(&cn->mc, cn->t, cn->u, cn->prod)) {
                    prime_ctx_record_composite_(ctx);
                    return LMMP_PRIME_COMPOSITE;
                }
            }
        }

        if (ctx->current.lucas_bfw == LMMP_PRIME_TRUTH_NO) {
            prime_ctx_record_composite_(ctx);
            return LMMP_PRIME_COMPOSITE;
        }
        if (ctx->current.lucas_bfw == LMMP_PRIME_TRUTH_UNKNOWN) {
            int std_ok = -1, bfw_ok = -1, is_sq = -1;
            ipn_lucas_i_(np, nn, &cn->mc, &cn->sd, cn->prod, true, &std_ok, &bfw_ok, &is_sq,
                     ctx->np ? &ctx->current : NULL);
            if (is_sq >= 0) prime_ctx_record_square_(ctx, is_sq != 0);
            prime_ctx_record_lucas_(ctx, std_ok, bfw_ok);
            if (!bfw_ok) return LMMP_PRIME_COMPOSITE;
        }

        prime_ctx_record_probable_(ctx, r1, rn);
        return LMMP_PRIME_PROBABLE;
    }

    mp_bitcnt_t t, dbits;
    {
        TEMP_DECL;
        mp_ptr nm1 = TALLOC_TYPE(nn, mp_limb_t);
        lmmp_copy(nm1, np, nn);
        lmmp_dec(nm1);
        t = ipn_ctz_(nm1);
        mp_size_t bn = ipn_norm_(nm1, nn);
        dbits = (mp_bitcnt_t)(bn - 1) * LIMB_BITS + lmmp_limb_bits_(nm1[bn - 1]) - t;
        TEMP_FREE;
    }

    mp_size_t ppn = rn > 0 ? (mp_size_t)nn << (lmmp_powmod_win_size_(dbits) - 1) : 0;

    TEMP_DECL;
    lmmp_mont_t mc;
    ipn_sdiv_t sd;
    mp_size_t mn = lmmp_mont_need_(nn, 1);
    mp_ptr restrict arena = TALLOC_TYPE(mn + 8 * nn + ppn, mp_limb_t);
    mp_ptr prod = arena + mn;
    mp_ptr nm1 = prod + 2 * nn;
    mp_ptr d = nm1 + nn;
    mp_ptr u = d + nn;
    mp_ptr bs = u + nn;
    mp_ptr b2 = bs + nn;
    mp_ptr pp = b2 + nn;

    lmmp_mont_init_(&mc, np, nn, arena, 1, prod);
    ipn_sdiv_init_(&sd, np, nn);

    lmmp_copy(nm1, np, nn);
    lmmp_dec(nm1);
    mp_size_t dn = ipn_norm_(nm1 + t / LIMB_BITS, nn - t / LIMB_BITS);
    lmmp_shr_(d, nm1 + t / LIMB_BITS, dn, t % LIMB_BITS);
    dn = ipn_norm_(d, dn);

    if (!ipn_sprp_base2_(&mc, d, dbits, t, u, prod)) goto composite;

    for (int r = r1; r > 0; r--) {
        mp_limb_t a;
        do {
            a = lmmp_randlimb_();
        } while (a < 3);
        if (!ipn_sprp_1_(&mc, &sd, a, d, dbits, t, u, prod)) goto composite;
    }

    mp_hlimb_t tb = lmmp_limb_bits_(np[nn - 1]);
    mp_limb_t tmask = (tb == LIMB_BITS) ? ~(mp_limb_t)0 : (((mp_limb_t)1 << tb) - 1);
    for (int r = rn; r > 0; r--) {
        for (;;) {
            lmmp_random_(bs, nn);
            bs[nn - 1] &= tmask;
            if (lmmp_cmp_(bs, nm1, nn) < 0 && (bs[0] >= 2 || !lmmp_zero_q_(bs + 1, nn - 1)))
                break;
        }
        mp_size_t bw = nn;
        while (bw > 1 && bs[bw - 1] == 0) bw--;
        if (bw == 1) {
            if (!ipn_sprp_1_(&mc, &sd, bs[0], d, dbits, t, u, prod)) goto composite;
            continue;
        }
        lmmp_powmod_odd_mont_(u, bs, d, dn, &mc, b2, prod, pp);
        int ok = 0;
        if (lmmp_cmp_(u, mc.one, nn) == 0 || lmmp_cmp_(u, mc.m1, nn) == 0) {
            ok = 1;
        } else {
            for (mp_bitcnt_t j = t - 1; j > 0; j--) {
                lmmp_sqr_(prod, u, nn);
                lmmp_mont_redc_(u, prod, &mc);
                if (lmmp_cmp_(u, mc.m1, nn) == 0) {
                    ok = 1;
                    break;
                }
            }
        }
        if (!ok) goto composite;
    }

    {
        int std_ok = -1, bfw_ok = -1, is_sq = -1;
        ipn_lucas_i_(np, nn, &mc, &sd, prod, true, &std_ok, &bfw_ok, &is_sq, NULL);
        if (!bfw_ok) goto composite;
    }
    lmmp_mont_free_(&mc);
    TEMP_FREE;
    return LMMP_PRIME_PROBABLE;

composite:
    lmmp_mont_free_(&mc);
    TEMP_FREE;
    return LMMP_PRIME_COMPOSITE;
}

int lmmp_prob_prime_n_(mp_srcptr np, mp_size_t nn, lmmp_prime_n_ctx_t* ctx) {
    lmmp_param_assert(np != NULL);
    lmmp_param_assert(nn > 2);
    lmmp_param_assert(np[nn - 1] > 0);

    prime_ctx_enter_n_(ctx, np, nn);
    if ((np[0] & 1) == 0) {
        prime_ctx_record_composite_(ctx);
        return LMMP_PRIME_COMPOSITE;
    }

    /* 各档要求的随机总轮数与其中的全域轮数。全域抽样即使恰好抽到短基底，
       也计入全域轮数。单项判据及固定基底 2 均不计入随机轮。 */
    static const struct { mp_byte_t total, full; } plan[][3] = {
        /*                               FAST     DEFAULT  THOROUGH */
        [LMMP_PRIME_SOURCE_GENERAL]   = {{0, 0}, {2, 0}, {6, 2}},
        [LMMP_PRIME_SOURCE_UNTRUSTED] = {{1, 1}, {2, 2}, {6, 6}}
    };
    lmmp_prime_effort_t effort = ctx ? ctx->effort : LMMP_PRIME_EFFORT_DEFAULT;
    lmmp_prime_source_t source = ctx ? ctx->source : LMMP_PRIME_SOURCE_GENERAL;
    int rounds = plan[source][effort].total;
    int rn = plan[source][effort].full;
    if (ctx != NULL) {
        if (ctx->current.result == LMMP_PRIME_COMPOSITE) return LMMP_PRIME_COMPOSITE;
        if (ctx->current.result == LMMP_PRIME_PROVEN) return LMMP_PRIME_PROVEN;
        if (ctx->current.result == LMMP_PRIME_PROBABLE) {
            rounds -= ctx->current.mr_total;
            rn -= ctx->current.mr_full;
            if (rn <= 0 && rounds <= 0) return LMMP_PRIME_PROBABLE;
            if (rn < 0) rn = 0;
        }
    }

    if (prime_ctx_trial_n_(ctx, np, nn)) return LMMP_PRIME_COMPOSITE;
    int r1 = rounds > rn ? rounds - rn : 0;
    return ipn_core_i_(np, nn, ctx, r1, rn);
}
