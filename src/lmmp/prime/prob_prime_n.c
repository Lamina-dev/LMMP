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

/*
    强度分档（strength ∈ [0,7]，随机基底取自全局 RNG）。随机轮分两层：
    先跑至多 x 轮 1 limb 基底（a ∈ [3,B) 均匀，单轮最廉，尽早拒判），再跑
    至多 y 轮全域（n limb，[2,n-2] 均匀）基底：
        档 | 基底2 MR  | 1 limb 轮 | n limb 轮 | 强 Lucas
        0  |    √     |     3     |     2     |    -
        1  |    √     |     4     |     3     |    -
        2  |    √     |     5     |     4     |    -
        3  |    √     |     6     |     5     |    -
        4  |    √     |     -     |     -     |    √
        5  |    √     |     2     |     0     |    √
        6  |    √     |     3     |     1     |    √
        7  |    √     |     4     |     2     |    √
    各档均先做基底 2 特化 MR；"至多 N 轮"指任一轮检出合数即提前终止，
    实际执行轮数不超过 N。试除上界按输入长度 nn 的成本模型自适应计算
    （饱和至 65535），不再绑定固定表。
    各档独立基底轮总数（含基底 2）为 s0..s3 = 6/8/10/12、s4..s7 = 1/3/5/7；
    1 limb 基底空间仅 2^64，由 AGP 定理（无穷多合数的最小 MR 见证
    > (log n)^(1/3)）知窄基底类的最坏/对抗情形弱于全宽随机轮，本"1+n"
    搭配定位于随机候选（keygen）场景。
*/

#include "impl/inlines.h"
#include "impl/lmmp_macro.h"
#include "impl/longlong.h"
#include "impl/powmod.h"
#include "impl/prime_table.h"
#include "impl/rand_state.h"
#include "impl/tmp_alloc.h"
#include "impl/trialdiv.h"
#include "lmmp/lmmpn.h"
#include "lmmp/mprand.h"
#include "lmmp/numth.h"
#include "lmmp/prime.h"
#include "prime/prime_ctx.h"


/* 试除上界成本模型：单轮基底 2 SPRP 约 O(nn*M(nn))，每块试除约 O(nn)，
   最优点满足 B*(ln B)^2 ∝ M(nn)，以 16*nn^2 + 150 近似并饱和至 65535 */
static inline mp_qlimb_t ipn_trial_bound(mp_size_t nn) {
    mp_limb_t u = (mp_limb_t)(nn > 65535 ? 65535 : nn);
    mp_limb_t b = u * u * 16 + 150;
    return (mp_qlimb_t)(b > 65535 ? 65535 : b);
}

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

/**
 * @brief 单轮 Rabin-Miller 强伪素数测试（大于 128 位，基底硬编码为 2）
 * @param mc 蒙域上下文（含 one/m1，已完成 lmmp_mont_init_）
 * @param d (n-1)>>t（奇，探测梯子的指数窗口）
 * @param dbits d 的位长
 * @param t v2(n-1)
 * @param u 梯子累加器兼探测载体（mc->n 个limb）
 * @param prod 工作区（2*mc->n 个limb，平方全积，出口被破坏）
 * @warning sep(u,prod), sep([u|prod], mc 内各缓冲区)
 * @note 蒙域 L2R 梯子：u = 2^d（蒙域剩余）。基底 2 特化为"平方 + 倍加"
 *       （蒙域乘 2 即剩余加倍 2*R ≡ 倍加，O(n) 替代一次 M(n) 蒙乘，蒙域 2
 *       由 one 倍加而来，免去基底入蒙域的 redcify 除法）。蒙域基准
 *       one = B^n mod n 与 m1 = n - one（即 -1 的蒙域剩余）二次探测：
 *       y ∈ {1,-1} 或 y^(2^j) = -1（0 < j < t，n-1 = d*2^t）
 * @return 1 = 通过基 2 的 Miller-Rabin 测试；0 = 合数
 */
static int ipn_sprp_base2_(
    lmmp_mont_t* restrict    mc,
    mp_srcptr                 d,
    mp_bitcnt_t           dbits,
    mp_bitcnt_t               t,
    mp_ptr                    u,
    mp_ptr       restrict  prod
) {
    mp_size_t nn = mc->n;

    /* 蒙域初值 one+one = 蒙域 2，逐位平方 + bit=1 倍加 */
    ipn_mont_dbl_(u, mc->one, mc);
    for (mp_bitcnt_t i = dbits - 1; i-- > 0;) {
        lmmp_sqr_(prod, u, nn);
        lmmp_mont_redc_(u, prod, mc);
        if ((d[i / LIMB_BITS] >> (i % LIMB_BITS)) & 1)
            ipn_mont_dbl_(u, u, mc);
    }

    /* 二次探测：y ∈ {1,-1} 或 y^(2^j) = -1（0 < j < t，共 t-1 次平方） */
    int ret = 0;
    if (lmmp_cmp_(u, mc->one, nn) == 0 || lmmp_cmp_(u, mc->m1, nn) == 0) {
        ret = 1;
    } else {
        for (; t > 1; t--) {
            lmmp_sqr_(prod, u, nn);
            lmmp_mont_redc_(u, prod, mc);
            if (lmmp_cmp_(u, mc->m1, nn) == 0) {
                ret = 1;
                break;
            }
        }
    }
    return ret;
}

static void ipn_mont_mul_small_(
    mp_ptr    restrict  dst,
    mp_srcptr restrict    x,
    mp_limb_t              qabs,
    int                qneg,
    const lmmp_mont_t*   mc,
    const ipn_sdiv_t*    sd
) {
    if (qabs == 0) {
        lmmp_zero(dst, mc->n);
        return;
    }
    lmmp_copy(dst, x, mc->n);
    if (qabs >= 3) {
        ipn_sdiv_mul1_(dst, qabs, sd);
    } else if (qabs == 2) {
        ipn_mont_dbl_(dst, dst, mc);
    }
    if (qneg && !lmmp_zero_q_(dst, mc->n))
        ipn_mont_neg_(dst, dst, mc);
}

/**
 * @brief 短基底 MR 单轮：基底为 1 limb 裸标量，梯子与探测全程蒙域
 * @param mc 蒙域上下文（含 one/m1，已完成 lmmp_mont_init_）
 * @param sd 短除上下文（ipn_sdiv_init_ 就绪，模数同 mc）
 * @param a 基底（1 个limb，a < B）
 * @param d (n-1)>>t（奇）
 * @param dbits d 的位长
 * @param t v2(n-1)
 * @param u 梯子累加器兼探测载体（mc->n 个limb）
 * @param prod 工作区（2*mc->n 个limb，平方全积，出口被破坏）
 * @warning 2 <= a <= [mc->m,mc->n]-2（契约域 n > 2^128 > B 恒成立），
 *           sep(u,prod), sep([u|prod], mc 内各缓冲区)
 * @return 1 = 通过该基底的 Miller-Rabin 测试；0 = 合数
 * @note SPRP 判据与基底 2 轮一致：u ∈ {one,m1} 或 u^(2^j) 命中 m1
 */
static int ipn_sprp_1_(
    lmmp_mont_t* restrict    mc,
    const ipn_sdiv_t*        sd,
    mp_limb_t                 a,
    mp_srcptr                 d,
    mp_bitcnt_t           dbits,
    mp_bitcnt_t               t,
    mp_ptr                    u,
    mp_ptr       restrict  prod
) {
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

    /* 蒙域二次探测：y ∈ {one,m1} 或 y^(2^j) 命中 m1（0 < j < t，共 t-1 次
       sqr+REDC；免出蒙域 REDC 与旧路径的全宽除法尾部） */
    int ret = 0;
    if (lmmp_cmp_(u, mc->one, nn) == 0 || lmmp_cmp_(u, mc->m1, nn) == 0) {
        ret = 1;
    } else {
        for (mp_bitcnt_t j = t - 1; j > 0; j--) {
            lmmp_sqr_(prod, u, nn);
            lmmp_mont_redc_(u, prod, mc);
            if (lmmp_cmp_(u, mc->m1, nn) == 0) {
                ret = 1;
                break;
            }
        }
    }
    return ret;
}

/* (b|A) 二进制算法：A 奇，b < A（移位/比较/减法，几次迭代），
   与 prob_prime_2.c 的 jacobi_small 同源 */
static inline int ipn_jacobi_small_(mp_limb_t b, mp_limb_t A) {
    int sign = 1;
    if (b == 0) return 0;
    for (;;) {
        int tz = lmmp_tailing_zeros_(b);
        b >>= tz;
        if ((tz & 1) && ((A & 7) == 3 || (A & 7) == 5)) sign = -sign;
        if (b == 1) return sign;
        if (b < A) {
            mp_limb_t s = b;
            b = A;
            A = s;
            if ((b & 3) == 3 && (A & 3) == 3) sign = -sign;
        }
        b -= A;
        if (b == 0) return 0;
    }
}

/*
    (±Dabs|n)：Dabs 奇（uint 范围），n 为 nn limb 奇数。[np,nn] 经
    lmmp_mod_1_ 对 |D| 取余（预逆除法，O(nn)），再经二次互反律
    (A|n) = (n|A)*(-1)^(((A-1)/2)((n-1)/2)) 归结到 (n mod A | A)；
    D 为负时乘 (-1|n) 因子。gcd(|D|,n)>1 返回 0
*/
LMMP_NOINLINE static int ipn_jacobi_D_(mp_hlimb_t Dabs, int Dneg, mp_srcptr np, mp_size_t nn) {
    mp_limb_t A = Dabs;
    mp_limb_t b = lmmp_mod_1_(np, nn, A);
    int sign = 1;
    if ((A & 3) == 3 && (np[0] & 3) == 3) sign = -sign;
    sign *= ipn_jacobi_small_(b, A);
    if (sign == 0) return 0;
    if (Dneg && (np[0] & 3) == 3) sign = -sign;
    return sign;
}

/*
    强 Lucas-Selfridge 测试（U 阶梯，Hackman 平方型公式，P=1 特化）。
    阶梯递推（蒙域，Q 仅以小标量出现，Q^k 链整体取消，Q^d 于末尾一次性恢复）：
      U_{2k}   = U_{k+1}^2 - (U_{k+1}-U_k)^2
      U_{2k+1} = U_{k+1}^2 - Q*U_k^2
      U_{2k+2} = U_{2k+1} - Q*U_{2k}（bit=1 时经递推免去第三次平方）
    每 bit 3 次平方 + 3 次 REDC + O(n) 标量运算（V/Q 双阶梯旧结构为
    4 次乘族 + 4 次 REDC）。D 搜索：非完全平方的 n 其 Jacobi 特征
    非平凡，序列中必存在 (D|n) = -1，搜索必然终止；完全平方是唯一
    不终止情形，经 Dabs==17 处的延迟检测排除（lmmp_perfsqr_，不进
    常见路径；固定小上界不可行）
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
    int*             is_sq_out
) {
    mp_hlimb_t Dabs = 5;
    int Dneg = 0;
    int is_sq = -1;
    for (;;) {
        int j = ipn_jacobi_D_(Dabs, Dneg, np, nn);
        if (j == 0) {
            *std_ok_out = 0;
            *bfw_ok_out = 0;
            *is_sq_out = is_sq;
            return;
        }
        if (j == -1) break;
        Dabs += 2;
        Dneg ^= 1;
        if (Dabs == 17) {
            is_sq = lmmp_perfsqr_(np, nn) ? 1 : 0;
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

    /* Q = (1-D)/4，可为负；d*2^s = n+1 */
    mp_hlimb_t Qabs = Dneg ? (Dabs + 1) / 4 : (Dabs - 1) / 4;

    TEMP_DECL;

    /*
         [prod(2n)]   平方全积（REDC 被归约数，调用者段）
         [np1(n+1)]   n+1（防全 1 顶进位越顶）→ d 所在段
         [Uk|Uk1(2n)] U 阶梯状态对 (U_k, U_{k+1})
         [T1|T2|T3(3n)] 差值平方 / A / B 载体与标量乘输出
    */
    mp_ptr restrict arena = TALLOC_TYPE(6 * nn + 1, mp_limb_t);
    mp_ptr restrict np1 = arena;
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
        ipn_mont_mul_small_(Uk, T3, Qabs, !Dneg, mc, sd);     /* Q*U_k^2 R */
        ipn_mont_sub_(Uk1, T2, Uk, mc);                       /* U_{2k+1} = A - Q*B */
        ipn_mont_sub_(Uk, T2, T1, mc);                        /* U_{2k}   = A - D */
        if ((d[i / LIMB_BITS] >> (i % LIMB_BITS)) & 1) {
            ipn_mont_mul_small_(T3, Uk, Qabs, !Dneg, mc, sd); /* Q*U_{2k} R */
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
        ipn_mont_mul_small_(T3, Uk, Dabs, 0, mc, sd);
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
            ipn_mont_mul_small_(Uk, mc->one, Qabs, !Dneg, mc, sd);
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

bool lmmp_ipn_sprp_1_entered_(mp_srcptr np, mp_size_t nn, mp_limb_t base, lmmp_prime_ctx_t* ctx) {
    if (ctx != NULL) {
        int cached = lmmp_prime_ctx_query_sprp_1_(ctx, base);
        if (cached != LMMP_PRIME_TRUTH_UNKNOWN) return cached == LMMP_PRIME_TRUTH_YES;
        prime_ctx_prepare_n_(ctx, np, nn);
        prime_ctx_cachen_t* cn = &ctx->cache.cn;
        int ok = (base == 2)
               ? ipn_sprp_base2_(&cn->mc, cn->d, cn->dbits, cn->t, cn->u, cn->prod)
               : ipn_sprp_1_(&cn->mc, &cn->sd, base, cn->d, cn->dbits, cn->t, cn->u, cn->prod);
        prime_ctx_record_sprp_1_(ctx, base, ok != 0);
        return ok != 0;
    }

    TEMP_DECL;
    mp_size_t mn = lmmp_mont_need_(nn, 1);
    mp_ptr restrict arena = TALLOC_TYPE(mn + 5 * nn, mp_limb_t);
    mp_ptr restrict prod = arena + mn;
    mp_ptr restrict d = prod + 2 * nn;
    mp_ptr restrict u = d + nn;
    mp_ptr restrict nm1 = u + nn;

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

bool lmmp_sprp_test_n_1_(mp_srcptr np, mp_size_t nn, mp_limb_t base, lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(np != NULL);
    lmmp_param_assert(nn > 2);
    lmmp_param_assert(np[nn - 1] > 0);
    lmmp_param_assert((np[0] & 1) == 1);
    lmmp_param_assert(base >= 2);

    prime_ctx_enter_n_(ctx, np, nn);
    return lmmp_ipn_sprp_1_entered_(np, nn, base, ctx);
}

bool lmmp_sprp_test_n_(
    mp_srcptr np, mp_size_t nn, mp_srcptr base, mp_size_t bn, lmmp_prime_ctx_t* ctx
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
        prime_ctx_cachen_t* cn = &ctx->cache.cn;
        mp_size_t ppn = (mp_size_t)nn << (lmmp_powmod_win_size_(cn->dbits) - 1);
        mp_ptr pp = prime_ctx_ensure_pp_(ctx, ppn);

        lmmp_copy(cn->bs, base, bn);
        if (bn < nn) lmmp_zero(cn->bs + bn, nn - bn);
        lmmp_powmod_odd_mont_(cn->u, cn->bs, cn->d, cn->dn, &cn->mc, cn->b2, cn->prod, pp);
        bool pass = false;
        if (lmmp_cmp_(cn->u, cn->mc.one, nn) == 0 || lmmp_cmp_(cn->u, cn->mc.m1, nn) == 0) {
            pass = true;
        } else {
            for (mp_bitcnt_t j = cn->t - 1; j > 0; j--) {
                lmmp_sqr_(cn->prod, cn->u, nn);
                lmmp_mont_redc_(cn->u, cn->prod, &cn->mc);
                if (lmmp_cmp_(cn->u, cn->mc.m1, nn) == 0) {
                    pass = true;
                    break;
                }
            }
        }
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
    mp_ptr restrict prod = arena + mn;
    mp_ptr restrict u = prod + 2 * nn;
    mp_ptr restrict bs = u + nn;
    mp_ptr restrict b2 = bs + nn;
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

bool lmmp_strong_lucas_test_n_(mp_srcptr np, mp_size_t nn, lmmp_prime_ctx_t* ctx) {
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
        prime_ctx_cachen_t* cn = &ctx->cache.cn;
        int std_ok = -1, bfw_ok = -1, is_sq = -1;
        ipn_lucas_i_(np, nn, &cn->mc, &cn->sd, cn->prod, want_bfw, &std_ok, &bfw_ok, &is_sq);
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
    ipn_lucas_i_(np, nn, &mc, &sd, arena + mn, false, &std_ok, &bfw_ok, &is_sq);
    lmmp_mont_free_(&mc);
    TEMP_FREE;
    return std_ok != 0;
}

/*
    大整数概率性检验核心（完成基 2 MR、按 effort/source 分派的随机基底 MR
    与 BFW 强 Lucas 检查），支持复用并写回 ctx 缓存和数学事实。
*/
LMMP_NOINLINE static int ipn_core_i_(
    mp_srcptr np, mp_size_t nn, lmmp_prime_ctx_t* ctx,
    lmmp_prime_effort_t effort, lmmp_prime_source_t source
) {
    int r1 = 0, rn = 0;
    if (effort == LMMP_PRIME_EFFORT_FAST) {
        rn = (source == LMMP_PRIME_SOURCE_UNTRUSTED) ? 1 : 0;
    } else if (effort == LMMP_PRIME_EFFORT_DEFAULT) {
        if (source == LMMP_PRIME_SOURCE_UNTRUSTED) rn = 2;
        else r1 = 2;
    } else {
        if (source == LMMP_PRIME_SOURCE_UNTRUSTED) rn = 6;
        else { r1 = 4; rn = 2; }
    }

    if (ctx != NULL) {
        prime_ctx_prepare_n_(ctx, np, nn);
        prime_ctx_cachen_t* cn = &ctx->cache.cn;
        if (ctx->current.sprp2 == LMMP_PRIME_TRUTH_NO) {
            prime_ctx_record_composite_(ctx);
            return LMMP_PRIME_COMPOSITE;
        }
        if (ctx->current.sprp2 == LMMP_PRIME_TRUTH_UNKNOWN) {
            int ok2 = ipn_sprp_base2_(&cn->mc, cn->d, cn->dbits, cn->t, cn->u, cn->prod);
            prime_ctx_record_sprp2_(ctx, ok2 != 0, -1);
            if (!ok2) return LMMP_PRIME_COMPOSITE;
        }

        for (int r = r1; r > 0; r--) {
            mp_limb_t a;
            do {
                a = lmmp_randlimb_();
            } while (a < 3);
            int ok1 = ipn_sprp_1_(&cn->mc, &cn->sd, a, cn->d, cn->dbits, cn->t, cn->u, cn->prod);
            prime_ctx_record_sprp_1_(ctx, a, ok1 != 0);
            if (!ok1) return LMMP_PRIME_COMPOSITE;
        }

        if (rn > 0) {
            mp_size_t ppn = (mp_size_t)nn << (lmmp_powmod_win_size_(cn->dbits) - 1);
            mp_ptr pp = prime_ctx_ensure_pp_(ctx, ppn);
            mp_hlimb_t tb = lmmp_limb_bits_(np[nn - 1]);
            mp_limb_t tmask = (tb == LIMB_BITS) ? ~(mp_limb_t)0 : (((mp_limb_t)1 << tb) - 1);
            for (int r = rn; r > 0; r--) {
                for (;;) {
                    lmmp_random_(cn->bs, nn);
                    cn->bs[nn - 1] &= tmask;
                    if (lmmp_cmp_(cn->bs, cn->nm1, nn) < 0 &&
                        (cn->bs[0] >= 2 || !lmmp_zero_q_(cn->bs + 1, nn - 1))) {
                        break;
                    }
                }
                mp_size_t bw = nn;
                while (bw > 1 && cn->bs[bw - 1] == 0) bw--;
                if (bw == 1) {
                    int ok1 = ipn_sprp_1_(&cn->mc, &cn->sd, cn->bs[0], cn->d, cn->dbits, cn->t, cn->u, cn->prod);
                    prime_ctx_record_sprp_1_(ctx, cn->bs[0], ok1 != 0);
                    if (!ok1) return LMMP_PRIME_COMPOSITE;
                    continue;
                }
                lmmp_powmod_odd_mont_(cn->u, cn->bs, cn->d, cn->dn, &cn->mc, cn->b2, cn->prod, pp);
                int ok = 0;
                if (lmmp_cmp_(cn->u, cn->mc.one, nn) == 0 || lmmp_cmp_(cn->u, cn->mc.m1, nn) == 0) {
                    ok = 1;
                } else {
                    for (mp_bitcnt_t j = cn->t - 1; j > 0; j--) {
                        lmmp_sqr_(cn->prod, cn->u, nn);
                        lmmp_mont_redc_(cn->u, cn->prod, &cn->mc);
                        if (lmmp_cmp_(cn->u, cn->mc.m1, nn) == 0) {
                            ok = 1;
                            break;
                        }
                    }
                }
                if (!ok) {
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
            ipn_lucas_i_(np, nn, &cn->mc, &cn->sd, cn->prod, true, &std_ok, &bfw_ok, &is_sq);
            if (is_sq >= 0) prime_ctx_record_square_(ctx, is_sq != 0);
            prime_ctx_record_lucas_(ctx, std_ok, bfw_ok);
            if (!bfw_ok) return LMMP_PRIME_COMPOSITE;
        }

        prime_ctx_record_probable_(ctx, effort, source);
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
    mp_ptr restrict prod = arena + mn;
    mp_ptr restrict nm1 = prod + 2 * nn;
    mp_ptr restrict d = nm1 + nn;
    mp_ptr restrict u = d + nn;
    mp_ptr restrict bs = u + nn;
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
        ipn_lucas_i_(np, nn, &mc, &sd, prod, true, &std_ok, &bfw_ok, &is_sq);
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

int lmmp_prob_prime_n_(mp_srcptr np, mp_size_t nn, lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(np != NULL);
    lmmp_param_assert(nn > 2);
    lmmp_param_assert(np[nn - 1] > 0);

    prime_ctx_enter_n_(ctx, np, nn);
    if ((np[0] & 1) == 0) {
        prime_ctx_record_composite_(ctx);
        return LMMP_PRIME_COMPOSITE;
    }

    lmmp_prime_effort_t effort = ctx ? ctx->effort : LMMP_PRIME_EFFORT_DEFAULT;
    lmmp_prime_source_t source = ctx ? ctx->source : LMMP_PRIME_SOURCE_GENERAL;
    if (ctx != NULL) {
        if (ctx->current.result == LMMP_PRIME_COMPOSITE) return LMMP_PRIME_COMPOSITE;
        if (ctx->current.result == LMMP_PRIME_PROVEN) return LMMP_PRIME_PROVEN;
        if (ctx->current.has_probable &&
            ctx->current.prob_effort >= effort &&
            ctx->current.prob_source >= source) {
            return LMMP_PRIME_PROBABLE;
        }
    }

    mp_qlimb_t target = ipn_trial_bound(nn);
    mp_limb_t eff = prime_ctx_effective_sieved_(ctx);
    if (eff < target) {
        mp_qlimb_t start_pi = (eff < 3) ? 1 : lmmp_prime_cnt16_((mp_qlimb_t)eff);
        if (lmmp_trialdiv_range_(np, nn, start_pi, target)) {
            prime_ctx_record_composite_(ctx);
            return LMMP_PRIME_COMPOSITE;
        }
        prime_ctx_record_sieved_verified_(ctx, target);
    }

    return ipn_core_i_(np, nn, ctx, effort, source);
}
