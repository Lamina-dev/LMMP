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
    Proth 数 (k*2^n + 1) 与 Riesel 数 (k*2^n - 1) 专用确定性素性测试：
      - N < 2^64：走 lmmp_is_prime_ulong_ 确定性单 limb 路径；
      - 2^64 <= N < 2^128：走 2 limb 专用路径（ip2_trial_3_137_ 试除 + redc.h 纯寄存器 2 limb 减法 REDC），
        全程覆盖 ne < 64 与 ne >= 64；
      - N >= 2^128：先用 lmmp_trialdiv_k2n_pm1_（B^w mod t）在装配 [np, nn] 前试除，
        再用 Rødseth/Atnashev Q=1 Lucas V 判据（3 ∤ k 时固定初值 4，否则免装配搜 P 并令 S=P^2+2；
        未找到返回 -1），最后以按 n 位拆分的整块稀疏 Montgomery REDC 跑单条幂/倍步链。
*/

#include "impl/inlines.h"
#include "impl/lmmp_macro.h"
#include "impl/longlong.h"
#include "impl/powmod.h"
#include "impl/prime_table.h"
#include "impl/redc.h"
#include "impl/tmp_alloc.h"
#include "impl/trialdiv.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "prime/is_prime.h"
#include "prime/prime_ctx.h"


#define K2N_RIESEL_WITNESS_MAX 65535u

/* 见证搜索的隐式契约：P*P+4 与 S=P^2+2 按 A < 2^32 传入 k2n_mod_small/k2n_jacobi_small，
   且 P 以 uint 输出、试除上界以 ushort 饱和，故上界不得超出 ushort 域。 */
LMMP_STATIC_ASSERT(K2N_RIESEL_WITNESS_MAX <= 0xffffu, "riesel witness bound must fit ushort");
LMMP_STATIC_ASSERT((mp_limb_t)K2N_RIESEL_WITNESS_MAX * K2N_RIESEL_WITNESS_MAX + 4 <= 0xffffffffu,
                   "P*P+4 must stay below 2^32");
/* proth_find_witness 以 ushort 下标遍历短素数表，表长不得超出其计数域。 */
LMMP_STATIC_ASSERT(PRIME_SHORT_TABLE_SIZE <= 0x10000, "proth witness loop index is ushort");

/**
 * @brief 根据 limb 长度估算多 limb 形式试除上界
 * @param nn 待测数的 limb 长度
 * @warning nn > 2
 * @note 主幂循环代价约 O(n*S(nn))，而每块 B^w mod t 试除仅 O(log n)，
 *       以 20*nn^2 + 350 近似最优上界并饱和至 65535。
 * @return 传给 lmmp_trialdiv_k2n_pm1_ 的试除上界提示
 */
static inline mp_qlimb_t k2n_trial_bound(mp_size_t nn) {
    mp_limb_t u = (mp_limb_t)(nn > 65535 ? 65535 : nn);
    mp_limb_t b = u * u * 20 + 350;
    return (mp_qlimb_t)(b > 65535 ? 65535 : b);
}

/**
 * @brief 计算单字奇数模数下的 Jacobi 符号 (b | A)
 * @param b 余数（满足 0 <= b < A）
 * @param A 奇整数模数（A >= 3）
 * @warning A >= 3, A % 2 == 1, b < A
 * @return 返回 Jacobi 符号值：-1、0 或 1
 */
static inline int k2n_jacobi_small(mp_limb_t b, mp_limb_t A) {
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

/**
 * @brief 不装配，直接计算 (kk * 2^ne + sign) mod A
 * @param kk 奇数系数
 * @param ne 指数（2 的幂次）
 * @param sign 符号（1 表示加 1，-1 表示减 1）
 * @param A 奇数模数
 * @warning A >= 3, A < 2^32, ne >= 1, sign == 1 || sign == -1
 * @return 返回模 A 的非负最小余数
 */
static inline mp_limb_t k2n_mod_small(mp_limb_t kk, mp_bitcnt_t ne, int sign, mp_limb_t A) {
    int nbits = (int)lmmp_limb_bits_(ne);
    mp_limb_t r = 2 % A;
    for (int bit = nbits - 2; bit >= 0; bit--) {
        r = (r * r) % A;
        if ((ne >> bit) & 1) {
            r <<= 1;
            if (r >= A) r -= A;
        }
    }
    mp_limb_t km = kk % A;
    mp_limb_t c = (sign > 0) ? 1ULL : (A - 1);
    return (km * r + c) % A;
}

/**
 * @brief 为 Proth 数寻找首个满足 (p | N) = -1 的奇素数见证
 * @param kk 奇数系数
 * @param ne 指数（2 的幂次）
 * @param a_out 输出找到的素数见证
 * @warning ne >= 33, a_out != NULL
 * @note 由于 N 模 4 余 1，由二次互反律直接用 (N mod p | p) 计算；只遍历奇素数表以跳过无意义的合数底。
 * @return 0 = 发现非平凡因子（合数）；1 = 找到见证写入 a_out；-1 = 搜遍表仍未找到
 */
static int proth_find_witness(mp_limb_t kk, mp_bitcnt_t ne, mp_hlimb_t* a_out) {
    for (mp_qlimb_t i = 1; i < PRIME_SHORT_TABLE_SIZE; i++) {
        mp_limb_t p = prime_short_table[i];
        mp_limb_t b = k2n_mod_small(kk, ne, 1, p);
        int j = k2n_jacobi_small(b, p);
        if (j == 0) return 0;
        if (j == -1) {
            *a_out = (mp_hlimb_t)p;
            return 1;
        }
    }
    return -1;
}

/**
 * @brief 为 Riesel 数寻找首个满足 (P^2 + 4 | N) = -1 的正整数参数 P
 * @param kk 奇数系数
 * @param ne 指数（2 的幂次）
 * @param p_out 输出找到的参数 P
 * @warning ne >= 33, p_out != NULL
 * @note 令 P^2 + 4 = 2^tz * A（A 奇）。两平方和的奇部恒模 4 余 1，二次互反律无符号翻转，
 *       仅在 tz 为奇且 N 模 8 余 3 或 5 时附加 (-1 | N) 以外的 2 因子符号。N >= 2^64 > P^2 + 4，故 gcd > 1 必判合数。
 * @return 0 = 发现非平凡因子（合数）；1 = 找到参数写入 p_out；-1 = 搜至上界仍未找到
 */
static int riesel_find_witness(mp_limb_t kk, mp_bitcnt_t ne, mp_hlimb_t* p_out) {
    mp_hlimb_t n_mod8 = (ne >= 3) ? 7u : (mp_hlimb_t)(((kk * (1ULL << ne)) - 1) & 7u);
    for (mp_limb_t P = 1; P <= K2N_RIESEL_WITNESS_MAX; P++) {
        mp_limb_t A0 = P * P + 4;
        int tz = lmmp_tailing_zeros_(A0);
        mp_limb_t A = A0 >> tz;
        int sign = ((tz & 1) && (n_mod8 == 3 || n_mod8 == 5)) ? -1 : 1;
        int j;
        if (A == 1) {
            j = sign;
        } else {
            mp_limb_t b = k2n_mod_small(kk, ne, -1, A);
            j = sign * k2n_jacobi_small(b, A);
        }
        if (j == 0) return 0;
        if (j == -1) {
            *p_out = (mp_hlimb_t)P;
            return 1;
        }
    }
    return -1;
}

/**
 * @brief 128 位蒙域加法（计算 (a + b) mod n）
 * @param a 加数 a（0 <= a < n）
 * @param b 加数 b（0 <= b < n）
 * @param n 奇数模数
 * @warning a < n, b < n, n % 2 == 1
 * @return 返回归一化余数 (a + b) mod n
 */
static inline u128 ip2_mont_add(u128 a, u128 b, u128 n) {
    u128 s = a + b;
    if (s < a || s >= n) s -= n;
    return s;
}

/**
 * @brief 多 limb 蒙域加法（计算 [dst,n] = ([a,n] + [b,n]) mod [m,n]）
 * @param dst 输出缓冲指针（长度为 n 个 limb）
 * @param a 加数 a 指针（长度为 n 个 limb）
 * @param b 加数 b 指针（长度为 n 个 limb）
 * @param m 模数指针（长度为 n 个 limb）
 * @param n 操作数与模数的 limb 长度
 * @warning n > 0, [a,n] < [m,n], [b,n] < [m,n], eqsep(dst, a), eqsep(dst, b), sep(dst, m)
 */
static inline void k2n_mont_add(mp_ptr dst, mp_srcptr a, mp_srcptr b, mp_srcptr m, mp_size_t n) {
    mp_limb_t c = lmmp_add_n_(dst, a, b, n);
    if (c || lmmp_cmp_(dst, m, n) >= 0) (void)lmmp_sub_n_(dst, dst, m, n);
}

/**
 * @brief 多 limb 蒙域减法（计算 [dst,n] = ([a,n] - [b,n]) mod [m,n]）
 * @param dst 输出缓冲指针（长度为 n 个 limb）
 * @param a 被减数指针（长度为 n 个 limb）
 * @param b 减数指针（长度为 n 个 limb）
 * @param m 模数指针（长度为 n 个 limb）
 * @param n 操作数与模数的 limb 长度
 * @warning n > 0, [a,n] < [m,n], [b,n] < [m,n], eqsep(dst, a), eqsep(dst, b), sep(dst, m)
 */
static inline void k2n_mont_sub(mp_ptr dst, mp_srcptr a, mp_srcptr b, mp_srcptr m, mp_size_t n) {
    if (lmmp_sub_n_(dst, a, b, n)) (void)lmmp_add_n_(dst, dst, m, n);
}

/**
 * @brief 多 limb 蒙域加倍（计算 [dst,n] = (2 * [x,n]) mod [m,n]）
 * @param dst 输出缓冲指针（长度为 n 个 limb）
 * @param x 输入操作数指针（长度为 n 个 limb）
 * @param m 模数指针（长度为 n 个 limb）
 * @param n 操作数与模数的 limb 长度
 * @warning n > 0, [x,n] < [m,n], eqsep(dst, x), sep(dst, m)
 */
static inline void k2n_mont_dbl(mp_ptr dst, mp_srcptr x, mp_srcptr m, mp_size_t n) {
    k2n_mont_add(dst, x, x, m, n);
}

/**
 * @brief 将 kk * 2^ne + sign 装配为正规化 limb 数组 [np,nn]
 * @param np 输出大数缓冲区（长度至少 nn 个 limb）
 * @param kk 奇数系数（0 < kk < 2^32）
 * @param ne 指数（2 的幂次）
 * @param sign 符号（1 表示加 1，-1 表示减 1）
 * @warning np != NULL, ne >= 64, kk > 0, kk % 2 == 1, sign == 1 || sign == -1；
 *          sign == -1 时已排除 kk == 1 且 ne % 64 == 0 的情形
 * @return 返回写入后的实际 limb 长度 nn（保证 np[nn-1] != 0）
 */
static inline mp_size_t k2n_assemble(mp_ptr np, mp_limb_t kk, mp_bitcnt_t ne, int sign) {
    mp_hlimb_t bk = (mp_hlimb_t)lmmp_limb_bits_(kk);
    mp_size_t nn = (mp_size_t)((ne + bk - 1) / LIMB_BITS) + 1;
    mp_size_t w = (mp_size_t)(ne / LIMB_BITS);
    mp_bitcnt_t s = ne % LIMB_BITS;

    if (sign > 0) {
        lmmp_zero(np, nn);
        np[0] = 1;
        if (s == 0) {
            np[w] = (mp_limb_t)kk;
        } else {
            np[w] |= (mp_limb_t)(kk << s);
            mp_limb_t hi = (mp_limb_t)(kk >> (LIMB_BITS - s));
            if (hi) np[w + 1] = hi;
        }
    } else {
        for (mp_size_t i = 0; i < w; i++) np[i] = LIMB_MAX;
        if (s == 0) {
            np[w] = (mp_limb_t)(kk - 1);
            for (mp_size_t i = w + 1; i < nn; i++) np[i] = 0;
        } else {
            np[w] = (mp_limb_t)((kk << s) - 1);
            mp_limb_t hi = (mp_limb_t)(kk >> (LIMB_BITS - s));
            if (hi) np[w + 1] = hi;
            for (mp_size_t i = w + (hi ? 2 : 1); i < nn; i++) np[i] = 0;
        }
    }
    lmmp_debug_assert(np[nn - 1] != 0);
    return nn;
}

/* 检查奇整数 kk < 2^32 是否为完全平方数，是则返回算术平方根 s，否则返回 0 */
static inline mp_limb_t k2n_isqrt_exact(mp_limb_t kk) {
    if ((kk & 7ULL) != 1ULL) return 0;
    mp_limb_t s = lmmp_sqrt_ulong_(kk);
    return (s * s == kk) ? s : 0;
}

/**
 * @brief 2 limb 范围 Proth 数确定性素性检验内部特化路径
 * @param kk 奇数系数（0 < kk < 2^32）
 * @param ne 指数（2 的幂次）
 * @warning 2^64 <= kk * 2^ne + 1 < 2^128, kk > 0, kk % 2 == 1, ne >= 33
 * @note 先以 ip2_trial_3_137_ 做 128 位 GM 试除，再用寄存器内 2 limb 减法 REDC 计算单条模幂链；
 *       若 kk = s^2 且 ne 为偶，则 s*2^(ne/2) 为 -1 的平方根，少做 1 次模平方。
 * @return 0 = 合数；1 = 素数（确定性判据）；-1 = 未搜到有效见证
 */
static int ip2_proth_i_(mp_limb_t kk, mp_bitcnt_t ne) {
    u128 N = ((u128)kk << ne) + 1;
    mp_limb_t lo = (mp_limb_t)N;
    mp_limb_t hi = (mp_limb_t)(N >> 64);

    if (!ip2_trial_3_137_(lo, hi)) return 0;

    mp_hlimb_t a = 0;
    int wr = proth_find_witness(kk, ne, &a);
    if (wr <= 0) return wr;

    u128 ninv, R2;
    lmmp_ip2_mont_preinv_(&ninv, &R2, N);
    u128 abar = ip2_mont_to_mont1_(a, R2, N, ninv);
    u128 u = abar;

    for (mp_bitcnt_t i = lmmp_limb_bits_(kk) - 1; i-- > 0;) {
        u = mont2_sqr(u, N, ninv);
        if ((kk >> i) & 1) u = mont2_mul(u, abar, N, ninv);
    }

    mp_limb_t s = ((ne & 1) == 0) ? k2n_isqrt_exact(kk) : 0;
    if (s != 0) {
        /* N < 2^128 且 k = s^2，故 s*2^(ne/2) < 2^64，单字直转蒙域并省 1 次平方 */
        mp_limb_t s2m = s << (ne >> 1);
        u128 root = ip2_mont_to_mont1_(s2m, R2, N, ninv);
        u128 m1 = N - root;
        for (mp_bitcnt_t i = ne - 2; i-- > 0;) {
            u = mont2_sqr(u, N, ninv);
        }
        return (u == root || u == m1) ? 1 : 0;
    }

    u128 m1 = N - ip2_mont_to_mont1_(1, R2, N, ninv);
    for (mp_bitcnt_t i = ne - 1; i-- > 0;) {
        u = mont2_sqr(u, N, ninv);
    }
    return u == m1 ? 1 : 0;
}

/**
 * @brief 2 limb 范围 Riesel 数确定性素性检验内部特化路径
 * @param kk 奇数系数（0 < kk < 2^32）
 * @param ne 指数（2 的幂次）
 * @warning 2^64 <= kk * 2^ne - 1 < 2^128, kk > 0, kk % 2 == 1, ne >= 33
 * @note 先以 ip2_trial_3_137_ 试除（已排除 3 | N），3 不整除 kk 时固定 S=4，否则搜 P 并令 S=P^2+2，
 *       统一在 2 limb 减法蒙域下跑 Q=1 的 Lucas V 阶梯与 ne - 2 步倍步链。
 * @return 0 = 合数；1 = 素数（确定性判据）；-1 = 未搜到有效见证
 */
static int ip2_riesel_i_(mp_limb_t kk, mp_bitcnt_t ne) {
    u128 N = ((u128)kk << ne) - 1;
    mp_limb_t lo = (mp_limb_t)N;
    mp_limb_t hi = (mp_limb_t)(N >> 64);

    if (!ip2_trial_3_137_(lo, hi)) return 0;

    mp_limb_t S;
    if (kk % 3 != 0) {
        S = 4; /* ne >= 33 且已排除 3 | N，满足 N ≡ 7 (mod 24)，直接取 V_k(4, 1) */
    } else {
        mp_hlimb_t P = 0;
        int wr = riesel_find_witness(kk, ne, &P);
        if (wr <= 0) return wr;
        S = (mp_limb_t)P * P + 2; /* V_{2k}(P, -1) = V_k(P^2 + 2, 1) */
    }

    u128 ninv, R2;
    lmmp_ip2_mont_preinv_(&ninv, &R2, N);
    u128 one = ip2_mont_to_mont1_(1, R2, N, ninv);
    u128 two = ip2_mont_dbl_(one, N);
    u128 Sbar = ip2_mont_to_mont1_(S, R2, N, ninv);

    /* L2R Lucas V 阶梯（Q = 1）：计算 V_k(S, 1) */
    u128 Vj = Sbar;
    if (kk > 1) {
        u128 Vj1 = ip2_mont_sub_(mont2_sqr(Sbar, N, ninv), two, N);
        for (mp_bitcnt_t i = lmmp_limb_bits_(kk) - 1; i-- > 0;) {
            u128 uv = ip2_mont_sub_(mont2_mul(Vj, Vj1, N, ninv), Sbar, N);
            if ((kk >> i) & 1) {
                Vj1 = ip2_mont_sub_(mont2_sqr(Vj1, N, ninv), two, N);
                Vj = uv;
            } else {
                Vj = ip2_mont_sub_(mont2_sqr(Vj, N, ninv), two, N);
                Vj1 = uv;
            }
        }
    }

    /* 已得到 V_k(S, 1)，直接做 ne - 2 步倍步 V_{2j} = V_j^2 - 2 */
    for (mp_bitcnt_t i = ne - 2; i-- > 0;) {
        Vj = ip2_mont_sub_(mont2_sqr(Vj, N, ninv), two, N);
    }
    return Vj == 0 ? 1 : 0;
}

/*
    多 limb Proth/Riesel 整块稀疏 Montgomery REDC 上下文（N = kk*2^ne + eps，eps ∈ {+1,-1}）：
    因 0 < kk < 2^32 且 nn >= 3，恒有 w = 64*nn < 2*ne 与 1 <= hbits = w - ne <= 95，
    故 2^(2*ne) ≡ 0 (mod R) ⟹ N^(-1) ≡ eps - kk*2^ne (mod R)，
    可由 t = [tp, 2*nn] 一步算出整块商 q 并用一次 lmmp_mul_1_ 计算 q*kk。
*/
typedef struct {
    mp_size_t nn;
    mp_srcptr np;
    mp_limb_t kk;
    mp_size_t p;
    mp_bitcnt_t s;
    mp_bitcnt_t hbits;
    u128 H;
    u128 Hmask;
} k2n_redc_ctx;

static inline void k2n_redc_init(k2n_redc_ctx* ctx, mp_srcptr np, mp_size_t nn, mp_limb_t kk, mp_bitcnt_t ne) {
    ctx->nn = nn;
    ctx->np = np;
    ctx->kk = kk;
    ctx->p = (mp_size_t)(ne / LIMB_BITS);
    ctx->s = ne % LIMB_BITS;
    ctx->hbits = (mp_bitcnt_t)(nn * LIMB_BITS) - ne;
    lmmp_debug_assert(nn >= 3 && ctx->hbits >= 1 && ctx->hbits <= 95);
    ctx->H = (u128)1 << ctx->hbits;
    ctx->Hmask = ctx->H - 1;
}

/* 整块稀疏 REDC：[dst,nn] = (t + q*N) / B^nn mod N（eps=+1 Proth / -1 Riesel），tp 出口破坏，ap 需 nn+1 limb */
static inline void k2n_sp_redc_block(
    mp_ptr restrict dst, mp_ptr restrict tp, mp_ptr restrict ap, const k2n_redc_ctx* restrict ctx, int eps
) {
    mp_size_t nn = ctx->nn;
    mp_size_t p = ctx->p;
    mp_bitcnt_t s = ctx->s;
    mp_bitcnt_t hbits = ctx->hbits;
    mp_limb_t kk = ctx->kk;
    u128 Hmask = ctx->Hmask;

    u128 dH, a;
    if (hbits <= LIMB_BITS) {
        dH = tp[0] & (mp_limb_t)Hmask;
        a = (s == 0) ? tp[p] : (tp[p] >> s);
    } else {
        dH = ((u128)(tp[1] & (mp_limb_t)(Hmask >> LIMB_BITS)) << LIMB_BITS) | tp[0];
        a = ((u128)tp[p + 1] << (LIMB_BITS - s)) | (tp[p] >> s);
    }

    mp_limb_t C;
    u128 q1;
    if (eps < 0) {
        /* Riesel：q0 = d，tp[0..p-1] 与 tp[p] 低 s 位直接沿用 */
        q1 = (dH * kk + a) & Hmask;
        C = (a > q1) ? 1 : 0;
    } else {
        /* Proth：q0 = (-d) mod 2^ne，delta = [d != 0] */
        mp_limb_t nz = 0;
        for (mp_size_t i = 0; i < p; i++) {
            mp_limb_t x = tp[i];
            tp[i] = 0 - x - nz;
            nz |= (x != 0);
        }
        mp_limb_t delta;
        if (s == 0) {
            delta = nz;
        } else {
            mp_limb_t low_mask = ((mp_limb_t)1 << s) - 1;
            mp_limb_t d_top = tp[p] & low_mask;
            tp[p] = (0 - d_top - nz) & low_mask;
            delta = nz | (d_top != 0);
        }
        q1 = (dH * kk - (a + delta)) & Hmask;
        u128 L = a + q1 + delta;
        C = (mp_limb_t)((L != 0) + (L > ctx->H));
    }

    if (s == 0) {
        tp[p] = (mp_limb_t)q1;
    } else if (nn - p == 1) {
        mp_limb_t low_mask = ((mp_limb_t)1 << s) - 1;
        tp[p] = (tp[p] & low_mask) | ((mp_limb_t)q1 << s);
    } else {
        mp_limb_t low_mask = ((mp_limb_t)1 << s) - 1;
        tp[p] = (tp[p] & low_mask) | ((mp_limb_t)q1 << s);
        tp[p + 1] = (mp_limb_t)(q1 >> (LIMB_BITS - s));
    }

    mp_limb_t qk_hi = lmmp_mul_1_(ap, tp, nn, kk);
    mp_ptr A_ptr;
    if (hbits < LIMB_BITS) {
        lmmp_shr_c_(ap, ap, nn, (mp_size_t)hbits, qk_hi << (LIMB_BITS - hbits));
        A_ptr = ap;
    } else if (hbits == LIMB_BITS) {
        ap[nn] = qk_hi;
        A_ptr = ap + 1;
    } else {
        ap[nn] = qk_hi;
        lmmp_shr_(ap + 1, ap + 1, nn, (mp_size_t)(hbits - LIMB_BITS));
        A_ptr = ap + 1;
    }

    mp_limb_t carry = lmmp_add_n_(dst, tp + nn, A_ptr, nn);
    if (C) carry += lmmp_add_1_(dst, dst, nn, C);
    if (carry || lmmp_cmp_(dst, ctx->np, nn) >= 0) (void)lmmp_sub_n_(dst, dst, ctx->np, nn);
}

/**
 * @brief 多 limb Proth 数确定性素性检验路径
 * @param kk 奇数系数（0 < kk < 2^32）
 * @param ne 指数（2 的幂次）
 * @warning kk * 2^ne + 1 >= 2^128, kk > 0, kk % 2 == 1, ne >= 64
 * @note 先经 lmmp_trialdiv_k2n_pm1_ 试除与免装配见证搜索，通过预筛后才装配 [np,nn] 并走 +1 形稀疏蒙域；
 *       算 a^kk 阶段用 mul_1 加单字除法直接算 (u * a) mod N，若 kk = s^2 且 ne 为偶则少做 1 次平方。
 * @return 0 = 合数；1 = 素数（确定性判据）；-1 = 未搜到有效见证
 */
static int ipn_proth_i(mp_limb_t kk, mp_bitcnt_t ne) {
    mp_hlimb_t bk = (mp_hlimb_t)lmmp_limb_bits_(kk);
    mp_size_t nn = (mp_size_t)((ne + bk - 1) / LIMB_BITS) + 1;

    if (lmmp_trialdiv_k2n_pm1_(kk, ne, 1, k2n_trial_bound(nn))) return 0;

    mp_hlimb_t a = 0;
    int wr = proth_find_witness(kk, ne, &a);
    if (wr <= 0) return wr;

    TEMP_DECL;
    /* [np(n)][m1(n)][prod(2n)][u(n)][root(n)][ap(n+1)] */
    mp_ptr restrict np = TALLOC_TYPE(7 * nn + 1, mp_limb_t);
    (void)k2n_assemble(np, kk, ne, 1);

    k2n_redc_ctx ctx;
    k2n_redc_init(&ctx, np, nn, kk, ne);

    mp_ptr restrict m1 = np + nn;
    mp_ptr restrict prod = m1 + nn;
    mp_ptr restrict u = prod + 2 * nn;
    mp_ptr restrict root = u + nn;
    mp_ptr restrict ap = root + nn;

    mp_limb_t s = ((ne & 1) == 0) ? k2n_isqrt_exact(kk) : 0;
    lmmp_zero(m1, nn);
    if (s != 0) {
        /* k = s^2 且 ne 偶：s*2^(ne/2) < sqrt(N) < N，与 ±root 比较可省末尾 1 次平方 */
        mp_bitcnt_t half = ne >> 1;
        mp_size_t hw = (mp_size_t)(half / LIMB_BITS);
        mp_bitcnt_t hs = half % LIMB_BITS;
        m1[hw] = s << hs;
        if (hs != 0) {
            mp_limb_t shi = s >> (LIMB_BITS - hs);
            if (shi) m1[hw + 1] = shi;
        }
    } else {
        m1[0] = 1;
    }
    lmmp_mont_redcify_(root, m1, nn, prod, np);
    (void)lmmp_sub_n_(m1, np, root, nn);

    lmmp_zero(u, nn);
    u[0] = a;
    lmmp_mont_redcify_(u, u, nn, prod, np);

    if (kk > 1) {
        mp_size_t kw = (mp_size_t)(ne / LIMB_BITS);
        mp_bitcnt_t ks = ne % LIMB_BITS;
        mp_limb_t k_low_mask = (ks == 0) ? 0 : (((mp_limb_t)1 << ks) - 1);
        for (mp_bitcnt_t i = lmmp_limb_bits_(kk) - 1; i-- > 0;) {
            lmmp_sqr_(prod, u, nn);
            k2n_sp_redc_block(u, prod, ap, &ctx, 1);
            if ((kk >> i) & 1) {
                /* 算 (u * a) mod N：T = v*2^ne + t0，v <= a*kk < 2^48；v = q*kk + rho => rho*2^ne + t0 - q */
                prod[nn] = lmmp_mul_1_(prod, u, nn, (mp_limb_t)a);
                mp_limb_t v = (ks == 0) ? prod[kw] : ((prod[kw] >> ks) | (prod[kw + 1] << (LIMB_BITS - ks)));
                mp_limb_t q = v / kk;
                mp_limb_t rho = v - q * kk;
                if (ks == 0) {
                    prod[kw] = rho;
                } else {
                    prod[kw] = (prod[kw] & k_low_mask) | (rho << ks);
                    prod[kw + 1] = (mp_limb_t)(rho >> (LIMB_BITS - ks));
                }
                if (lmmp_sub_1_(u, prod, nn, q)) (void)lmmp_add_n_(u, u, np, nn);
            }
        }
    }

    mp_bitcnt_t sqr_cnt = (s != 0) ? (ne - 2) : (ne - 1);
    for (mp_bitcnt_t i = sqr_cnt; i-- > 0;) {
        lmmp_sqr_(prod, u, nn);
        k2n_sp_redc_block(u, prod, ap, &ctx, 1);
    }

    int ret = (lmmp_cmp_(u, m1, nn) == 0 || (s != 0 && lmmp_cmp_(u, root, nn) == 0)) ? 1 : 0;
    TEMP_FREE;
    return ret;
}

/**
 * @brief 多 limb Riesel 数确定性素性检验路径
 * @param kk 奇数系数（0 < kk < 2^32）
 * @param ne 指数（2 的幂次）
 * @warning kk * 2^ne - 1 >= 2^128, kk > 0, kk % 2 == 1, ne >= 64
 * @note 先短路 2^(2m) - 1 并运行 lmmp_trialdiv_k2n_pm1_ 试除（已排除 3 | N），3 不整除 kk 时固定 S=4，
 *       否则免装配搜 P 并令 S=P^2+2，最后走 -1 形稀疏蒙域的 Q=1 Lucas V 阶梯与 ne - 2 步倍步链。
 * @return 0 = 合数；1 = 素数（确定性判据）；-1 = 未搜到有效见证
 */
static int ipn_riesel_i(mp_limb_t kk, mp_bitcnt_t ne) {
    if (kk == 1 && (ne & 1) == 0) return 0; /* 2^(2m) - 1 必被 3 整除（亦避开纯 B^w-1 非稀疏契约） */

    mp_hlimb_t bk = (mp_hlimb_t)lmmp_limb_bits_(kk);
    mp_size_t nn = (mp_size_t)((ne + bk - 1) / LIMB_BITS) + 1;

    if (lmmp_trialdiv_k2n_pm1_(kk, ne, -1, k2n_trial_bound(nn))) return 0;

    mp_limb_t S;
    if (kk % 3 != 0) {
        S = 4; /* ne >= 64 且已排除 3 | N，满足 N ≡ 7 (mod 24)，直接取 V_k(4, 1) */
    } else {
        mp_hlimb_t P = 0;
        int wr = riesel_find_witness(kk, ne, &P);
        if (wr <= 0) return wr;
        S = (mp_limb_t)P * P + 2; /* V_{2k}(P, -1) = V_k(P^2 + 2, 1) */
    }

    TEMP_DECL;
    /* [np(n)][two(n)][Sbar(n)][prod(2n)][Vj(n)][Vj1(n)][tmp(n)][ap(n+1)] */
    mp_ptr restrict np = TALLOC_TYPE(9 * nn + 1, mp_limb_t);
    (void)k2n_assemble(np, kk, ne, -1);

    k2n_redc_ctx ctx;
    k2n_redc_init(&ctx, np, nn, kk, ne);

    mp_ptr restrict two = np + nn;
    mp_ptr restrict Sbar = two + nn;
    mp_ptr restrict prod = Sbar + nn;
    mp_ptr restrict Vj = prod + 2 * nn;
    mp_ptr restrict Vj1 = Vj + nn;
    mp_ptr restrict tmp = Vj1 + nn;
    mp_ptr restrict ap = tmp + nn;

    lmmp_zero(Vj, nn);
    Vj[0] = 1;
    lmmp_mont_redcify_(tmp, Vj, nn, prod, np);
    k2n_mont_dbl(two, tmp, np, nn);

    lmmp_zero(Vj, nn);
    Vj[0] = S;
    lmmp_mont_redcify_(Sbar, Vj, nn, prod, np);

    lmmp_copy(Vj, Sbar, nn);
    if (kk > 1) {
        lmmp_sqr_(prod, Sbar, nn);
        k2n_sp_redc_block(Vj1, prod, ap, &ctx, -1);
        k2n_mont_sub(Vj1, Vj1, two, np, nn);

        for (mp_bitcnt_t i = lmmp_limb_bits_(kk) - 1; i-- > 0;) {
            lmmp_mul_n_(prod, Vj, Vj1, nn);
            k2n_sp_redc_block(tmp, prod, ap, &ctx, -1);
            k2n_mont_sub(tmp, tmp, Sbar, np, nn);

            if ((kk >> i) & 1) {
                lmmp_sqr_(prod, Vj1, nn);
                k2n_sp_redc_block(Vj1, prod, ap, &ctx, -1);
                k2n_mont_sub(Vj1, Vj1, two, np, nn);
                lmmp_copy(Vj, tmp, nn);
            } else {
                lmmp_sqr_(prod, Vj, nn);
                k2n_sp_redc_block(Vj, prod, ap, &ctx, -1);
                k2n_mont_sub(Vj, Vj, two, np, nn);
                lmmp_copy(Vj1, tmp, nn);
            }
        }
    }

    /* j = kk：已为 V_k(S, 1)，直接跑 ne - 2 步 V_{2j} = V_j^2 - 2 */
    for (mp_bitcnt_t i = ne - 2; i-- > 0;) {
        lmmp_sqr_(prod, Vj, nn);
        k2n_sp_redc_block(Vj, prod, ap, &ctx, -1);
        k2n_mont_sub(Vj, Vj, two, np, nn);
    }

    int ret = 1;
    for (mp_size_t i = 0; i < nn; i++) {
        if (Vj[i] != 0) {
            ret = 0;
            break;
        }
    }
    TEMP_FREE;
    return ret;
}

#if LMMP_DEBUG_PARAM_ASSERT_CHECK == 1
/* 核对 [np,nn] 是否精确等于 kk * 2^ne + sign（用于绑定上下文参数断言） */
static bool k2n_matches_ctx_(
    mp_srcptr np, mp_size_t nn, mp_limb_t kk, mp_bitcnt_t ne, int sign
) {
    mp_limb_t hi_val = (sign > 0) ? kk : (kk - 1);
    mp_size_t w = (mp_size_t)(ne / LIMB_BITS);
    mp_bitcnt_t sh = ne % LIMB_BITS;
    mp_limb_t lo_part = hi_val << sh;
    mp_limb_t hi_part = (sh != 0) ? (hi_val >> (LIMB_BITS - sh)) : 0;

    mp_size_t expected_nn = w + (hi_part != 0 ? 2 : 1);
    if (lo_part == 0 && hi_part == 0) {
        /* 仅当 kk == 1 && sign == -1（即 2^ne - 1）时发生 */
        expected_nn = (w > 0 && sh == 0) ? w : (w + 1);
    }
    if (nn != expected_nn) return false;

    for (mp_size_t i = 0; i < nn; i++) {
        mp_limb_t v = (sign > 0) ? (i == 0 ? 1ULL : 0ULL) : LIMB_MAX;
        if (i == w) {
            if (sign > 0) v |= lo_part;
            else v = ((sh == 0) ? 0ULL : (LIMB_MAX >> (LIMB_BITS - sh))) | lo_part;
        } else if (i == w + 1) {
            v = hi_part;
        } else if (i > w + 1) {
            v = 0;
        }
        if (np[i] != v) return false;
    }
    return true;
}
#endif

int lmmp_is_proth_prime_(mp_hlimb_t k, mp_bitcnt_t n, lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(k > 0);
    lmmp_param_assert(n > 0);
    lmmp_param_assert((k & 1) == 1);
    mp_limb_t kk = k;
    mp_hlimb_t bk = (mp_hlimb_t)lmmp_limb_bits_(kk);

    if (ctx != NULL) {
        if (ctx->np != NULL) {
#if LMMP_DEBUG_PARAM_ASSERT_CHECK == 1
            lmmp_param_assert(k2n_matches_ctx_(ctx->np, ctx->nn, kk, n, 1));
#endif
        } else {
            lmmp_prime_ctx_reset_(ctx);
            ctx->current.n_gt_u64 = (n > 64 - bk);
            ctx->current.n_lo = (n <= 64 - bk) ? ((kk << n) + 1) : 1;
        }
        if (ctx->current.result == LMMP_PRIME_COMPOSITE) return LMMP_PRIME_COMPOSITE;
        if (ctx->current.result == LMMP_PRIME_PROVEN) return LMMP_PRIME_PROVEN;
    }

    if (n <= 64 - bk) {
        bool ok = lmmp_is_prime_ulong_ctx_((kk << n) + 1, ctx);
        return ok ? LMMP_PRIME_PROVEN : LMMP_PRIME_COMPOSITE;
    }
    int r = (n <= 128 - bk) ? ip2_proth_i_(kk, n) : ipn_proth_i(kk, n);
    if (r == 1) prime_ctx_record_proven_(ctx, false);
    else if (r == 0) prime_ctx_record_composite_(ctx);
    return r;
}

int lmmp_is_riesel_prime_(mp_hlimb_t k, mp_bitcnt_t n, lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(k > 0);
    lmmp_param_assert(n > 0);
    lmmp_param_assert((k & 1) == 1);
    mp_limb_t kk = k;
    mp_hlimb_t bk = (mp_hlimb_t)lmmp_limb_bits_(kk);

    if (ctx != NULL) {
        if (ctx->np != NULL) {
#if LMMP_DEBUG_PARAM_ASSERT_CHECK == 1
            lmmp_param_assert(k2n_matches_ctx_(ctx->np, ctx->nn, kk, n, -1));
#endif
        } else {
            lmmp_prime_ctx_reset_(ctx);
            ctx->current.n_gt_u64 = (n > 64 - bk) && !(kk == 1 && n == 64);
            ctx->current.n_lo = (n <= 64 - bk) ? ((kk << n) - 1) : LIMB_MAX;
        }
        if (ctx->current.result == LMMP_PRIME_COMPOSITE) return LMMP_PRIME_COMPOSITE;
        if (ctx->current.result == LMMP_PRIME_PROVEN) return LMMP_PRIME_PROVEN;
    }

    if (kk == 1 && (n == 64 || n == 128)) {
        prime_ctx_record_composite_(ctx);
        return LMMP_PRIME_COMPOSITE;
    }

    if (n <= 64 - bk) {
        bool ok = lmmp_is_prime_ulong_ctx_((kk << n) - 1, ctx);
        return ok ? LMMP_PRIME_PROVEN : LMMP_PRIME_COMPOSITE;
    }
    int r = (n <= 128 - bk) ? ip2_riesel_i_(kk, n) : ipn_riesel_i(kk, n);
    if (r == 1) prime_ctx_record_proven_(ctx, false);
    else if (r == 0) prime_ctx_record_composite_(ctx);
    return r;
}
