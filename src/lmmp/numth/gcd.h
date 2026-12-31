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

#ifndef __LMMP_NUMTH_GCD_H__
#define __LMMP_NUMTH_GCD_H__

#include "impl/inlines.h"
#include "impl/lmmp_macro.h"
#include "impl/longlong.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"

/* 递归下限与公开入口的算法切换阈值分别设置。 */
#define HGCD_RECURSE_THRESHOLD 64

/* 按值传递剩余空间，子调用只移动自己的起点，返回后父层可复用整段。 */
typedef struct {
    mp_ptr base;
    mp_size_t cap;
} lmmp_hgcd_scratch_t;

/**
 * @brief 从临时空间分配 n 个 limb，并推进本层的剩余空间起点。
 * @param sc 临时空间游标（仅修改本层副本）
 * @param n 请求分配的 limb 数
 * @warning sc!=NULL, n <= sc->cap
 * @return 分配得到的连续缓冲区首指针
 */
static inline mp_ptr lmmp_hgcd_salloc_(lmmp_hgcd_scratch_t* sc, mp_size_t n) {
    lmmp_debug_assert(n <= sc->cap);
    mp_ptr p = sc->base;
    sc->base += n;
    sc->cap -= n;
    return p;
}

/**
 * @brief 返回 [p,n] 去除高位零 limb 后的实际长度，全零返回 0。
 * @param p 数组指针（n > 0 时须非 NULL）
 * @param n 输入 limb 长度
 * @return 实际长度（0 表示数值为零）
 */
static inline mp_size_t lmmp_gcd_norm_(mp_srcptr p, mp_size_t n) {
    LMMP_NOVECTOR
    while (n > 0 && p[n - 1] == 0) {
        --n;
    }
    return n;
}

/**
 * @brief 返回变换矩阵 M 四个元素中的最大 limb 长度。
 * @param M 变换矩阵
 * @warning M!=NULL
 * @return max(M->n[i][j])，单位矩阵返回 1
 */
static inline mp_size_t lmmp_gcd_matrix_maxlen_(const lmmp_hgcd_matrix_t* M) {
    mp_size_t mx = 0;
    if (M->n[0][0] > mx)
        mx = M->n[0][0];
    if (M->n[0][1] > mx)
        mx = M->n[0][1];
    if (M->n[1][0] > mx)
        mx = M->n[1][0];
    if (M->n[1][1] > mx)
        mx = M->n[1][1];
    return mx;
}

/**
 * @brief 交换变换矩阵 M 的两列指针与长度，等价于右乘置换矩阵。
 * @param M 变换矩阵（原地交换）
 * @warning M!=NULL
 * @note 交换后对应数对 (a', b') 变为 (b', a')，行列式符号取反由调用方维护。
 */
static inline void lmmp_gcd_matrix_swap_cols_(lmmp_hgcd_matrix_t* M) {
    LMMP_SWAP(M->m[0][0], M->m[0][1], mp_ptr);
    LMMP_SWAP(M->m[1][0], M->m[1][1], mp_ptr);
    LMMP_SWAP(M->n[0][0], M->n[0][1], mp_size_t);
    LMMP_SWAP(M->n[1][0], M->n[1][1], mp_size_t);
}

/**
 * @brief 使用连续缓冲区 [buf, 4*alloc] 将 M 初始化为单位矩阵。
 * @param M 变换矩阵结构体
 * @param buf 外部提供的缓冲区（长度至少为 4*alloc 个 limb）
 * @param alloc 每个矩阵元素的容量（limb）
 * @warning M!=NULL, buf!=NULL, alloc>0, sep(M,buf)
 * @note 不进行堆分配，释放职责归外部缓冲区拥有者；勿对其调用 lmmp_hgcd_matrix_free_。
 */
static inline void lmmp_gcd_matrix_init_buf_(
    lmmp_hgcd_matrix_t* restrict     M,
    mp_ptr              restrict   buf,
    mp_size_t                    alloc
) {
    lmmp_debug_assert(M != NULL && buf != NULL && alloc > 0);
    M->m[0][0] = buf;
    M->m[0][1] = buf + alloc;
    M->m[1][0] = buf + 2 * alloc;
    M->m[1][1] = buf + 3 * alloc;
    M->n[0][0] = 1;
    M->n[0][1] = 0;
    M->n[1][0] = 0;
    M->n[1][1] = 1;
    M->alloc = alloc;
    M->m[0][0][0] = 1;
    M->m[1][1][0] = 1;
}

/**
 * @brief 计算 [dst, an+bn] = [a, an] * [b, bn]，允许任意长度顺序。
 * @param dst 输出缓冲区（容量至少 an + bn 个 limb）
 * @param a 第一个乘数（长度为 an 个 limb）
 * @param an a 的 limb 长度
 * @param b 第二个乘数（长度为 bn 个 limb）
 * @param bn b 的 limb 长度
 * @warning an>0, bn>0, sep(dst,[a|b])
 * @note lmmp_mul_ 要求较长操作数在前，本包装自动按 an >= bn 调整参数次序。
 */
static inline void lmmp_gcd_mul_(
    mp_ptr    restrict dst,
    mp_srcptr restrict   a,
    mp_size_t           an,
    mp_srcptr restrict   b,
    mp_size_t           bn
) {
    if (an >= bn) {
        lmmp_mul_(dst, a, an, b, bn);
    } else {
        lmmp_mul_(dst, b, bn, a, an);
    }
}

/**
 * @brief 计算单 limb 无符号整数的 Jacobi 符号 (a | b)，并合并已有符号状态 s。
 * @param a 分子（满足 0 <= a < b）
 * @param b 分母（大于 1 的奇数）
 * @param s 已有符号状态，其 bit 1 为 1 表示需翻转符号，为 0 表示保持符号
 * @warning b > 1, b % 2 == 1, a < b
 * @return Jacobi 符号值，取值 [-1|0|1]
 * @note 若 a 明显小于 b 则先做一次取模归约，随后在二进制循环中逐轮提取因子 2 并按二次互反律翻转 s 的 bit 1。
 */
static inline int lmmp_jacobi_11_small_s_(mp_limb_t a, mp_limb_t b, int s) {
    lmmp_debug_assert(b > 1);
    lmmp_debug_assert((b & 1) == 1);
    lmmp_debug_assert(a < b);
    if (a == 0)
        return 0;
    if ((b >> 4) >= a) {
        int tz = lmmp_tailing_zeros_(a);
        a >>= tz;
        if (tz & 1)
            s ^= (int)(b ^ (b >> 1));
        if (a == 1)
            return 1 - (s & 2);
        s ^= (int)(a & b);
        mp_limb_t nb = a;
        a = b % a;
        b = nb;
        if (a == 0)
            return 0;
    }
    for (;;) {
        int tz = lmmp_tailing_zeros_(a);
        a >>= tz;
        if (tz & 1)
            s ^= (int)(b ^ (b >> 1));
        if (a == 1)
            return 1 - (s & 2);
        if (a == b)
            return 0;
        mp_limb_t t = a - b;
        mp_limb_t m = -(mp_limb_t)(a < b);
        s ^= (int)(m & a & b);
        b += m & t;
        a = (t ^ m) - m;
    }
}

/**
 * @brief 计算双 limb 无符号整数 [ap,2] 对单 limb 除数 b 的余数。
 * @param ap 被除数指针（长度为 2 个 limb）
 * @param b 除数（单 limb 正整数）
 * @warning ap!=NULL, b > 0
 * @return [ap,2] mod b（落在 [0, b)）
 */
static inline mp_limb_t lmmp_jacobi_mod_2_1_(mp_srcptr ap, mp_limb_t b) {
    mp_limb_t hi = ap[1];
    if (hi >= b)
        hi %= b;
    mp_limb_t r;
    (void)_udiv128by64to64_(hi, ap[0], b, &r);
    return r;
}

/**
 * @brief 计算非负单 limb 分子对任意长度奇分母的 Jacobi 符号 (a | [bp,bn])。
 * @param a 分子（单 limb 无符号整数）
 * @param bp 分母指针（长度为 bn 个 limb）
 * @param bn 分母的 limb 长度
 * @warning bp!=NULL, bn > 0, bp[bn-1] != 0, bp[0] % 2 == 1, (bn > 1 || bp[0] > 1)
 * @return Jacobi 符号值，取值 [-1|0|1]
 * @note 提取 a 的全部因子 2 后利用二次互反律将大数 [bp,bn] 模去奇部，规约至单 limb 特化。
 */
static inline int lmmp_jacobi_1n_(mp_limb_t a, mp_srcptr bp, mp_size_t bn) {
    lmmp_param_assert(bp != NULL);
    lmmp_param_assert(bn > 0);
    lmmp_param_assert(bp[bn - 1] != 0);
    lmmp_param_assert((bp[0] & 1) == 1);
    lmmp_param_assert(bn > 1 || bp[0] > 1);

    if (a == 0)
        return 0;
    if (bn == 1)
        return lmmp_jacobi_11_(a, bp[0]);

    int tz = lmmp_tailing_zeros_(a);
    a >>= tz;
    int s = (tz & 1) ? (int)(bp[0] ^ (bp[0] >> 1)) : 0;
    if (a == 1)
        return 1 - (s & 2);

    s ^= (int)(a & bp[0]);
    mp_limb_t r = (bn == 2) ? lmmp_jacobi_mod_2_1_(bp, a) : lmmp_mod_1_(bp, bn, a);
    return lmmp_jacobi_11_small_s_(r, a, s);
}

/**
 * @brief 计算有符号单 limb 分子对任意长度奇分母的 Jacobi 符号 (a | [bp,bn])。
 * @param a 分子（单 limb 有符号整数，支持 INT64_MIN）
 * @param bp 分母指针（长度为 bn 个 limb）
 * @param bn 分母的 limb 长度
 * @warning bp!=NULL, bn > 0, bp[bn-1] != 0, bp[0] % 2 == 1, (bn > 1 || bp[0] > 1)
 * @return Jacobi 符号值，取值 [-1|0|1]
 * @note a < 0 时先按 (-1 | b) = -1 当且仅当 b mod 4 == 3 初始化符号，再用无符号取负避免 INT64_MIN 溢出。
 */
static inline int lmmp_jacobi_s1n_(mp_slimb_t a, mp_srcptr bp, mp_size_t bn) {
    lmmp_param_assert(bp != NULL);
    lmmp_param_assert(bn > 0);
    lmmp_param_assert(bp[bn - 1] != 0);
    lmmp_param_assert((bp[0] & 1) == 1);
    lmmp_param_assert(bn > 1 || bp[0] > 1);

    if (a == 0)
        return 0;
    if (bn == 1)
        return lmmp_jacobi_s11_(a, bp[0]);

    int s;
    mp_limb_t ua;
    if (a < 0) {
        s = (int)bp[0]; /* (-1 | b) = -1 当且仅当 b mod 4 = 3 */
        ua = 0 - (mp_limb_t)a;
    } else {
        s = 0;
        ua = (mp_limb_t)a;
    }

    int tz = lmmp_tailing_zeros_(ua);
    ua >>= tz;
    if (tz & 1)
        s ^= (int)(bp[0] ^ (bp[0] >> 1));
    if (ua == 1)
        return 1 - (s & 2);

    s ^= (int)(ua & bp[0]);
    mp_limb_t r = (bn == 2) ? lmmp_jacobi_mod_2_1_(bp, ua) : lmmp_mod_1_(bp, bn, ua);
    return lmmp_jacobi_11_small_s_(r, ua, s);
}

/**
 * @brief 计算双 limb 分子对任意长度奇分母的 Jacobi 符号 ([ap,2] | [bp,bn])。
 * @param ap 分子指针（长度为 2 个 limb，高 limb 非零）
 * @param bp 分母指针（长度为 bn 个 limb）
 * @param bn 分母的 limb 长度
 * @warning ap!=NULL, ap[1]!=0, bp!=NULL, bn>0, bp[bn-1]!=0, bp[0]%2==1, (bn>1||bp[0]>1)
 * @return Jacobi 符号值，取值 [-1|0|1]
 */
static inline int lmmp_jacobi_2n_(mp_srcptr ap, mp_srcptr bp, mp_size_t bn) {
    lmmp_param_assert(ap != NULL);
    lmmp_param_assert(ap[1] != 0);
    lmmp_param_assert(bp != NULL);
    lmmp_param_assert(bn > 0);
    lmmp_param_assert(bp[bn - 1] != 0);
    lmmp_param_assert((bp[0] & 1) == 1);
    lmmp_param_assert(bn > 1 || bp[0] > 1);

    mp_limb_t a0 = ap[0], a1 = ap[1];
    int tz = a0 ? lmmp_tailing_zeros_(a0) : (64 + lmmp_tailing_zeros_(a1));
    if (tz) {
        if (tz < 64) {
            a0 = (a0 >> tz) | (a1 << (64 - tz));
            a1 >>= tz;
        } else {
            a0 = a1 >> (tz - 64);
            a1 = 0;
        }
    }
    int s = (tz & 1) ? (int)(bp[0] ^ (bp[0] >> 1)) : 0;

    if (a1 == 0) {
        if (a0 == 1)
            return 1 - (s & 2);
        s ^= (int)(a0 & bp[0]);
        mp_limb_t r = (bn == 1) ? (bp[0] % a0) : (bn == 2) ? lmmp_jacobi_mod_2_1_(bp, a0) : lmmp_mod_1_(bp, bn, a0);
        return lmmp_jacobi_11_small_s_(r, a0, s);
    }

    s ^= (int)(a0 & bp[0]);
    mp_limb_t a_odd[2] = {a0, a1};
    int j;
    if (bn == 1) {
        mp_limb_t b2[2] = {bp[0], 0};
        j = lmmp_jacobi_22_(b2, a_odd);
    } else if (bn == 2) {
        j = lmmp_jacobi_22_(bp, a_odd);
    } else {
        j = lmmp_jacobi_2_(bp, bn, a_odd);
    }
    return (s & 2) ? -j : j;
}

/*
    Jacobi 状态的低 5 bit
      bits[1:0] = a mod 4
      bits[3:2] = b mod 4
      bits[4]   = 符号位（0 表示 +1，1 表示 -1）
    不变量：对不同时为偶的正整数 (a, b)，
      J(a, b) = (a | b) 若 b 为奇，(b | a) 若 b 为偶（此时 a 必为奇）。
    b mod 4 = 2 时，减去 q*b 引起的符号变化只依赖 q mod 4 和 a mod 4。
*/

/**
 * @brief 用 a 与 b 的最低两位初始化 5 bit Jacobi 状态（符号位初值为 0）。
 * @param a0 第一个分量的最低 limb
 * @param b0 第二个分量的最低 limb
 * @return 编码后的 5 bit 状态值
 */
static inline unsigned int lmmp_jacobi_bits_init_(mp_limb_t a0, mp_limb_t b0) {
    return (unsigned int)((a0 & 3U) | ((b0 & 3U) << 2));
}

/**
 * @brief 从 5 bit Jacobi 状态中提取累积符号。
 * @param bits 5 bit Jacobi 状态
 * @return bit 4 为 1 返回 -1，为 0 返回 1
 */
static inline int lmmp_jacobi_bits_sign_(unsigned int bits) { return (bits & 16U) ? -1 : 1; }

/**
 * @brief 返回交换 (a, b) 为 (b, a) 后的 5 bit Jacobi 状态。
 * @param bits 交换前的 5 bit Jacobi 状态
 * @return 交换后的 5 bit Jacobi 状态
 * @note 当且仅当 a mod 4 == 3 且 b mod 4 == 3 时翻转符号位。
 */
static inline unsigned int lmmp_jacobi_bits_swap_(unsigned int bits) {
    unsigned int a4 = bits & 3U;
    unsigned int b4 = (bits >> 2) & 3U;
    unsigned int flip = ((a4 & b4) == 3U) ? 16U : 0U;
    return ((bits & 16U) ^ flip) | b4 | (a4 << 2);
}

/**
 * @brief 返回将 (a, b) 更新为 (a - q*b, b) 后的 5 bit Jacobi 状态。
 * @param bits 更新前的 5 bit Jacobi 状态
 * @param q 欧几里得商的最低 limb
 * @return 更新后的 5 bit Jacobi 状态
 * @note 仅在 b mod 4 == 2 时可能翻转符号，翻转条件只依赖 q mod 4 与 a mod 4。
 */
static inline unsigned int lmmp_jacobi_bits_sub_(unsigned int bits, mp_limb_t q) {
    unsigned int a4 = bits & 3U;
    unsigned int b4 = (bits >> 2) & 3U;
    unsigned int q4 = (unsigned int)(q & 3U);
    unsigned int flip = (b4 == 2U) ? ((((q4 >> 1) ^ (q4 & (a4 >> 1))) & 1U) << 4) : 0U;
    unsigned int r4 = (a4 - q4 * b4) & 3U;
    return ((bits & 16U) ^ flip) | r4 | (b4 << 2);
}

/**
 * @brief 返回将 (a, b) 更新为 (b, a - q*b) 后的 5 bit Jacobi 状态。
 * @param bits 更新前的 5 bit Jacobi 状态
 * @param q 欧几里得商的最低 limb
 * @return 更新后的 5 bit Jacobi 状态
 * @note 等价于先执行 lmmp_jacobi_bits_sub_ 再执行 lmmp_jacobi_bits_swap_。
 */
static inline unsigned int lmmp_jacobi_bits_step_(unsigned int bits, mp_limb_t q) {
    unsigned int a4 = bits & 3U;
    unsigned int b4 = (bits >> 2) & 3U;
    unsigned int q4 = (unsigned int)(q & 3U);
    unsigned int flip = (b4 == 2U) ? ((((q4 >> 1) ^ (q4 & (a4 >> 1))) & 1U) << 4) : 0U;
    unsigned int r4 = (a4 - q4 * b4) & 3U;
    flip ^= ((r4 & b4) == 3U) ? 16U : 0U;
    return ((bits & 16U) ^ flip) | b4 | (r4 << 2);
}

/**
 * @brief 在调试构建中断言 5 bit Jacobi 状态中的模 4 余数与完整数对一致。
 * @param bits 5 bit Jacobi 状态
 * @param a0 当前第一个分量的最低 limb
 * @param b0 当前第二个分量的最低 limb
 */
static inline void lmmp_jacobi_bits_check_(unsigned int bits, mp_limb_t a0, mp_limb_t b0) {
    lmmp_debug_assert((bits & 3U) == (a0 & 3U));
    lmmp_debug_assert(((bits >> 2) & 3U) == (b0 & 3U));
}

/* (a,b)^T = U*(a',b')^T。窗口矩阵元素小于 2^62，单 limb 收尾矩阵不受此限。 */
typedef struct {
    mp_limb_t m00, m01, m10, m11;
    int det;
} lmmp_lehmer_matrix_t;

typedef struct {
    mp_ptr a, b;
    mp_size_t an, bn;
} lmmp_gcd_pair_t;

/**
 * @brief 尝试对 [a,n] 与 [b,n] 做一次 127 bit 窗口 Lehmer 归约，结果满足 a' >= b' 存入 out。
 * @param U 输出单 limb 变换矩阵，满足 (a, b)^T = U * (a', b')^T（元素小于 2^62）
 * @param out 输出候选数对结构体（out->a 与 out->b 各指向容量至少 n 个 limb 的缓冲）
 * @param a 较大分量（长度为 n 个 limb，最高 limb 非零）
 * @param b 较小分量（长度为 n 个 limb，允许高位补零）
 * @param n 公共 limb 长度
 * @param floor 两个输出分量的最小允许 limb 长度（尾段可取 0）
 * @param jbits 可选的 5 bit Jacobi 状态指针；为 NULL 时不维护符号
 * @warning n>=2, a[n-1]!=0, [a,n]>=[b,n], [b,n]>0, sep(out->a,out->b,[a|b]), sep(U,out,jbits)
 * @return 成功接受至少一个商且输出均达到 floor 时返回 true；失败返回 false（输入与 jbits 不变）
 */
LMMP_IMPL bool lmmp_lehmer_try_(
    lmmp_lehmer_matrix_t* restrict     U,
    lmmp_gcd_pair_t*      restrict   out,
    mp_srcptr             restrict     a,
    mp_srcptr             restrict     b,
    mp_size_t                          n,
    mp_size_t                      floor,
    unsigned int*         restrict jbits
);

/**
 * @brief 用 Lehmer 归约工作数对至第二分量不超过 2 个 limb，再调用特化入口得到最大公约数。
 * @param dst 输出 gcd 缓冲区（容量至少 pair->bn 个 limb）
 * @param pair 工作数对（满足 pair->a >= pair->b > 0，原地修改）
 * @param work 临时工作缓冲区（两个候选分量，容量至少 2*pair->an 个 limb）
 * @warning dst!=NULL, pair!=NULL, work!=NULL, pair->an >= pair->bn > 0, sep(dst,work)
 * @return gcd 去除高位零后的实际 limb 长度
 */
LMMP_IMPL mp_size_t lmmp_gcd_lehmer_core_(mp_ptr restrict dst, lmmp_gcd_pair_t* restrict pair, mp_ptr work);

/**
 * @brief 沿用 5 bit 状态 bits 计算当前工作数对的 Jacobi 符号，允许第二分量为偶数。
 * @param pair 工作数对（原地归约至第二分量不超过 2 个 limb）
 * @param bits 入口 Jacobi 状态（低两位为 a mod 4，次两位为 b mod 4，bit 4 为符号位）
 * @param work 临时工作缓冲区（候选数对与商，容量至少 3*pair->an 个 limb）
 * @warning pair!=NULL, work!=NULL, pair->an >= pair->bn > 0
 * @return Jacobi 符号值，取值 [-1|0|1]
 */
LMMP_IMPL int lmmp_jacobi_lehmer_core_(lmmp_gcd_pair_t* restrict pair, unsigned int bits, mp_ptr work);

/**
 * @brief 在 bn <= 2 时结合当前数对与 5 bit 状态 jbits 求出最终 Jacobi 符号。
 * @param ap 第一个分量（长度为 an 个 limb）
 * @param an ap 的 limb 长度
 * @param bp 第二个分量（长度为 bn 个 limb，允许为偶数或 0）
 * @param bn bp 的 limb 长度（0、1 或 2）
 * @param jbits 累积的 5 bit Jacobi 状态
 * @warning bn <= 2, an > 0（bn == 0 时若 (a,b)=(1,0) 则返回符号位，否则返回 0）
 * @return Jacobi 符号值，取值 [-1|0|1]
 */
LMMP_IMPL int lmmp_jacobi_finish_(mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn, unsigned int jbits);

/**
 * @brief 计算线性组合 k * [x, xn] + m * [y, yn]，返回实际 limb 长度。
 * @param dst 输出缓冲区（容量至少 max(xn, yn) + 2 个 limb）
 * @param x 第一个向量指针（长度为 xn 个 limb）
 * @param xn x 的 limb 长度（0 表示零向量）
 * @param k x 的单 limb 标量系数
 * @param y 第二个向量指针（长度为 yn 个 limb）
 * @param yn y 的 limb 长度（0 表示零向量）
 * @param m y 的单 limb 标量系数
 * @warning eqsep(dst,x), sep(dst,y)
 * @return 结果去除高位零后的实际 limb 长度（0 表示结果为零）
 */
static inline mp_size_t lmmp_lehmer_dot_(
    mp_ptr             dst,
    mp_srcptr            x,
    mp_size_t           xn,
    mp_limb_t            k,
    mp_srcptr restrict   y,
    mp_size_t           yn,
    mp_limb_t            m
) {
    if (!xn || !k) {
        if (!yn || !m)
            return 0;
        dst[yn] = lmmp_mul_1_(dst, y, yn, m);
        return yn + (dst[yn] != 0);
    }
    dst[xn] = lmmp_mul_1_(dst, x, xn, k);
    if (!yn || !m)
        return xn + (dst[xn] != 0);
    mp_size_t n = LMMP_MAX(xn, yn);
    if (yn > xn)
        lmmp_zero(dst + xn + 1, yn - xn);
    mp_limb_t cy = lmmp_addmul_1_(dst, y, yn, m);
    if (cy) {
        cy = lmmp_add_1_(dst + yn, dst + yn, n + 1 - yn, cy);
        if (cy) {
            dst[n + 1] = cy;
            return n + 2;
        }
    }
    return n + (dst[n] != 0);
}

/**
 * @brief 半扩展欧几里得核心：将 (a, b) 归约至约一半长度，满足 (a, b)^T = M * (a', b')^T。
 * @param M 变换矩阵（初值须为单位阵，每个元素容量至少 n + 2 个 limb）
 * @param ap 较大分量输入兼输出数组（长度为 n 个 limb）
 * @param bp 较小分量输入兼输出数组（长度为 n 个 limb，允许高位补零）
 * @param n ap 与 bp 的公共 limb 长度
 * @param sc 临时工作空间（容量至少 lmmp_hgcd_scratch_size_(n) 个 limb）
 * @param detsign 输出 M 的行列式符号，取值 [1|-1]
 * @param appr 非零时仅保证矩阵与 detsign 有效，数对可停在第二次递归合并之前
 * @warning a > b > 0, sep(ap,bp), ap[n-1]!=0, detsign!=NULL
 * @return 新公共 limb 长度，未做任何归约时返回 0（M 保持单位阵）
 */
LMMP_IMPL mp_size_t lmmp_hgcd_core_(
    lmmp_hgcd_matrix_t* restrict       M,
    mp_ptr              restrict      ap,
    mp_ptr              restrict      bp,
    mp_size_t                          n,
    lmmp_hgcd_scratch_t               sc,
    int*                restrict detsign,
    int                             appr
);

/**
 * @brief 半扩展欧几里得核心（支持可选矩阵累积与 Jacobi 符号状态更新）。
 * @param M 变换矩阵指针；顶层调用可为 NULL（此时不累积矩阵）
 * @param ap 较大分量输入兼输出数组（长度为 n 个 limb）
 * @param bp 较小分量输入兼输出数组（长度为 n 个 limb，允许高位补零）
 * @param n ap 与 bp 的公共 limb 长度
 * @param sc 临时工作空间
 * @param detsign 输出 M 的行列式符号，取值 [1|-1]
 * @param appr 非零时仅保证矩阵与 detsign 有效
 * @param jbits 完整数对的 5 bit Jacobi 状态指针；为 NULL 时不更新符号
 * @warning a > b > 0, sep(ap,bp), ap[n-1]!=0, detsign!=NULL
 * @return 新公共 limb 长度，未做任何归约时返回 0
 * @see lmmp_hgcd_core_
 */
LMMP_IMPL mp_size_t lmmp_hgcd_core_j_(
    lmmp_hgcd_matrix_t* restrict       M,
    mp_ptr              restrict      ap,
    mp_ptr              restrict      bp,
    mp_size_t                          n,
    lmmp_hgcd_scratch_t               sc,
    int*                restrict detsign,
    int                             appr,
    unsigned int*       restrict   jbits
);

/**
 * @brief 将高位归约结果与低 p 个 limb 合并，计算 (a', b')^T = M1^(-1) * (a, b)^T。
 * @param M1 高位子问题的变换矩阵
 * @param detsign M1 的行列式符号，取值 [1|-1]
 * @param dap 输出归约后第一分量缓冲区（容量至少 n 个 limb）
 * @param dbp 输出归约后第二分量缓冲区（容量至少 n 个 limb）
 * @param blen 输出 dbp 去除高位零后的实际长度
 * @param ha 高位归约后的第一分量 [ha, hn0]
 * @param hb 高位归约后的第二分量 [hb, hn0]
 * @param hn0 ha 与 hb 的公共 limb 长度
 * @param ap 完整数对的第一分量 [ap, n]
 * @param bp 完整数对的第二分量 [bp, n]
 * @param n 完整数对的公共 limb 长度
 * @param p 切分的低位 limb 数
 * @param sc 临时工作空间
 * @warning 0 < p < n, hn0 <= n-p, sep(dap,dbp), sep([dap|dbp],[ap|bp|ha|hb]), blen!=NULL
 * @return 新公共长度（max(la, lb)）；若进位/借位溢出或容量不足则返回 0（修补失败）
 */
LMMP_IMPL mp_size_t lmmp_hgcd_adjust_(
    const lmmp_hgcd_matrix_t* restrict      M1,
    int                                detsign,
    mp_ptr                    restrict     dap,
    mp_ptr                    restrict     dbp,
    mp_size_t*                restrict    blen,
    mp_srcptr                 restrict      ha,
    mp_srcptr                 restrict      hb,
    mp_size_t                              hn0,
    mp_srcptr                 restrict      ap,
    mp_srcptr                 restrict      bp,
    mp_size_t                                n,
    mp_size_t                                p,
    lmmp_hgcd_scratch_t                     sc
);

/**
 * @brief 返回 n limb 数对执行 HGCD 所需的临时空间上界（单位：limb）。
 * @param n 输入数对的公共 limb 长度
 * @return 临时空间上界（已覆盖递归栈、修补暂存与梅森模乘暂存）
 */
LMMP_IMPL mp_size_t lmmp_hgcd_scratch_size_(mp_size_t n);

/**
 * @brief 对高 n-p 个 limb 执行 HGCD，修补成功后就地更新完整数对 [ap,n]、[bp,n]。
 * @param M 输出子变换矩阵（初值须为单位阵，每个元素容量至少 n - p + 2 个 limb）
 * @param det 输出 M 的行列式符号，取值 [1|-1]
 * @param ap 完整数对第一分量（原地更新）
 * @param bp 完整数对第二分量（原地更新）
 * @param n 完整数对公共长度
 * @param p 切分的低位 limb 数
 * @param sc 临时工作空间
 * @param jbits 可选 5 bit Jacobi 状态指针
 * @warning M!=NULL, det!=NULL, sep(ap,bp), 0 < p < n
 * @return 归约后的公共长度；返回 0 时原数对与 jbits 保持不变，M 与 det 无效
 */
LMMP_IMPL mp_size_t lmmp_hgcd_split_(
    lmmp_hgcd_matrix_t* restrict     M,
    int*                restrict   det,
    mp_ptr              restrict    ap,
    mp_ptr              restrict    bp,
    mp_size_t                        n,
    mp_size_t                        p,
    lmmp_hgcd_scratch_t             sc,
    unsigned int*       restrict jbits
);

/**
 * @brief 将扩展 GCD 尾段数对归约至单 limb 或余数为 0，并累积局部变换矩阵 M。
 * @param M 变换矩阵（初值须为单位阵）
 * @param det 输出 M 的行列式符号，取值 [1|-1]
 * @param pair 工作数对（原地归约）
 * @param sc 临时工作空间
 * @warning M!=NULL, det!=NULL, pair!=NULL
 */
LMMP_IMPL void lmmp_hgcd_tail_(
    lmmp_hgcd_matrix_t* restrict    M,
    int*                restrict  det,
    lmmp_gcd_pair_t*    restrict pair,
    lmmp_hgcd_scratch_t            sc
);

/**
 * @brief 对普通 GCD 或 Jacobi 的工作数对重复执行 HGCD（不累积矩阵），直至长度低于阈值或无法继续。
 * @param pair 工作数对（出口时 an、bn 为归一化长度）
 * @param threshold 停止分治的公共长度阈值
 * @param jbits 可选 5 bit Jacobi 状态指针（普通 GCD 传 NULL）
 * @param sc 临时工作空间
 * @warning pair!=NULL, pair->an >= pair->bn > 0
 */
LMMP_IMPL void lmmp_hgcd_reduce_(
    lmmp_gcd_pair_t*    restrict      pair,
    mp_size_t                    threshold,
    unsigned int*       restrict     jbits,
    lmmp_hgcd_scratch_t                 sc
);

/**
 * @brief 由数对长度与矩阵元素长度估算逆变换结果 (a', b') 的公共长度上界。
 * @param an 第一分量长度
 * @param bn 第二分量长度
 * @param m00 M[0][0] 长度
 * @param m01 M[0][1] 长度
 * @param m10 M[1][0] 长度
 * @param m11 M[1][1] 长度
 * @return 结果公共长度上界（至少为 2）
 * @note 由 a = m00*u + m01*v 与 b = m10*u + m11*v 各自的非负项上界反推 u 与 v 的长度界。
 */
static inline mp_size_t lmmp_hgcd_bound_(
    mp_size_t  an,
    mp_size_t  bn,
    mp_size_t m00,
    mp_size_t m01,
    mp_size_t m10,
    mp_size_t m11
) {
    /* a = M00*u + M01*v，b = M10*u + M11*v。两式的非负项分别给出 u 和 v 的长度界。 */
    mp_size_t un = (an > m00 ? an - m00 : 1);
    if (bn > m10 && bn - m10 < un)
        un = bn - m10;
    mp_size_t vn = (an > m01 ? an - m01 : 1);
    if (bn > m11 && bn - m11 < vn)
        vn = bn - m11;
    mp_size_t nn = un > vn ? un : vn;
    ++nn;

    return nn;
}

/**
 * @brief 利用模 B^rn - 1 梅森乘法重构 (a', b')^T = M1^(-1) * (a, b)^T。
 * @param M1 变换矩阵（各元素会原地向同行最大长度补零，但不改变 M1->n）
 * @param detsign M1 的行列式符号，取值 [1|-1]
 * @param dap 输出归约后第一分量缓冲区（容量至少 n + 1 个 limb）
 * @param dbp 输出归约后第二分量缓冲区（容量至少 n + 1 个 limb）
 * @param blen 输出 dbp 去除高位零后的实际长度
 * @param ap 完整数对第一分量 [ap, n]
 * @param bp 完整数对第二分量 [bp, n]
 * @param n 完整数对公共 limb 长度
 * @param sc 临时工作空间
 * @warning sep(dap,dbp), sep([dap|dbp],[ap|bp]), blen!=NULL
 * @return 新公共长度；若模长越界或检测到负差模表示则返回 0
 */
LMMP_IMPL mp_size_t lmmp_hgcd_apply_mod_(
    lmmp_hgcd_matrix_t* restrict        M1,
    int                            detsign,
    mp_ptr              restrict       dap,
    mp_ptr              restrict       dbp,
    mp_size_t*          restrict      blen,
    mp_srcptr           restrict        ap,
    mp_srcptr           restrict        bp,
    mp_size_t                            n,
    lmmp_hgcd_scratch_t                 sc
);

#endif /* __LMMP_NUMTH_GCD_H__ */
