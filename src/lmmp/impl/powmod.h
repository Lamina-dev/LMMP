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

#ifndef __LMMP_POWMOD_H__
#define __LMMP_POWMOD_H__

#include "impl/lmmp_macro.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "impl/longlong.h"
#include <mparam.h>
#include "impl/mul_plan.h"

/*
    记 R = B^n，m 为奇模数（n limb），ninv = -m^(-1) mod B^n。
    单步 REDC：给定 t = a*b < m*B^n（[tp,2n]），令

        q = t_lo * ninv mod B^n        （q*m ≡ -t_lo (mod B^n)）

    则 (t + q*m)/B^n ≡ t*R^(-1) (mod m) 且 < 2m。低半部分 t_lo + (q*m)_lo
    恰为 B^n*[t_lo!=0]，无需逐 limb 相加，故

        u = t_hi + mulhi(q, m) + [t_lo!=0]

    高半积 mulhi(q,m) 的三种来源（按规模分层）：
      1. basecase（n < REDC_BASECASE_THRESHOLD）：链式 Hensel 归约消零，
         成本约一次 basecase 乘法（其 clobber 输入的特性见各调用点）。
         addmul_2 双 limb 步进。
      2. 全积取高半：lmmp_mul_n_ 后读高 n limb（中尺寸段）；
      3. 梅森折叠（lmmp_mul_hi_known_lo_ 内部按规模与复用次数自动选路）：
         由于 (q*m) mod B^n = -t_lo mod B^n 是已知量，由原语完成半长循环
         卷积、模数侧计划缓存与高半积恢复（LMMP_KNOWN_LO_NEG 模式已含
         [t_lo!=0] 进位），上层仅需加 t_hi 并做一次模 m 规范化。

    蒙域值 x̃ = x*R mod m；进蒙域（redcify）用一次 (x*B^n) mod m 除法（低位
    补 n 零 limb 实现 <<B^n），比 RR=B^2n mod m 加乘加归约的旧路径省约两个
    M(n) 的预处理；basecase 层连全长 binvert 也一并省去（仅需低 limb 逆元）。

    映射 x -> x*R mod m 为 Z/m 上的环同构（m 奇故 gcd(R,m)=1）：乘法（REDC）
    与加减法均保持，且 1 与 -1 的蒙域剩余为 one = B^n mod m 与 m1 = m - one
    （anchors 档预计算）。素性检验的 ±1 探测因此可全程留在蒙域进行，
    免去出蒙域归约。
*/

/* REDC 梯子上下文：模数一侧的全部预计算（ninv/one/m1）与工作区。
   arena 分段布局（lmmp_mont_need_，随规模与 anchors 裁剪）：
     anchors：one(n) | m1(n)          —— 蒙域 ±1 探测基准（prob_prime_n 用）
     basecase（n < REDC_BASECASE_THRESHOLD）：无 core 段
     非 basecase：ninv(n) | q(n) | mscratch(2n) | hi(n)             == 5n
   one/m1 之后的段与调用者的梯子段续接（单块打包） */
typedef struct {
    mp_size_t n;
    mp_srcptr m;     /* 模数 */
    mp_ptr ninv;     /* -m^(-1) mod B^n（basecase 层不使用，为 NULL） */
    mp_limb_t ninv1; /* -m^(-1) mod B（basecase 层专用）              */
    mp_limb_t ninv2; /* -m^(-1) mod B^2 的高 limb（basecase 层专用）      */
    mp_ptr one;      /* [n] B^n mod m（蒙域 1，无 anchors 档为 NULL） */
    mp_ptr m1;       /* [n] m - one（蒙域 -1，无 anchors 档为 NULL）  */
    mp_ptr q;        /* [n]  q = t_lo * ninv mod B^n                 */
    mp_ptr hi;       /* [n]  mulhi(q, m) + [t_lo != 0]               */
    mp_ptr mscratch; /* [2n] mullo scratch                           */
    lmmp_mul_plan_t mplan;
    lmmp_mul_plan_t nplan;
} lmmp_mont_t;

/**
 * @brief 蒙域上下文的分段工作区长度
 * @param n 模数 limb 长度
 * @param anchors 1 = 含 one/m1 探测基准段，0 = 仅 REDC 工作段
 * @return 蒙域段所需的 limb 数
 */
static inline mp_size_t lmmp_mont_need_(mp_size_t n, int anchors) {
    if (n < REDC_BASECASE_THRESHOLD) return anchors ? 2 * n : 0;
    return 5 * n + (anchors ? 2 * n : 0);
}

/**
 * @brief basecase REDC：链式 Hensel 归约，addmul_2 双 limb 步进消零
 * @param dst 结果指针（n 个limb），接收 ([up,2n] + q*m)/B^n 的低 n limb
 * @param up 输入兼工作区（2n 个limb，出口被破坏）
 * @param m 模数（n 个limb）
 * @param n 操作数长度
 * @param ninv1 -m^(-1) mod B（单 limb）
 * @param ninv2 -m^(-1) mod B^2 的高 limb（n == 1 时不会读到）
 * @warning sep(dst,up), n < REDC_BASECASE_THRESHOLD 时才是优选路径
 * @return 进位（[0|1]），返回值:[dst,n] 即 REDC 结果 < 2m（t < B^n*m 时）
 */
static inline mp_limb_t lmmp_mont_redc_bc_(
    mp_ptr    restrict   dst,
    mp_ptr    restrict    up,
    mp_srcptr restrict     m,
    mp_size_t              n,
    mp_limb_t          ninv1,
    mp_limb_t          ninv2
) {
    mp_ptr restrict up0 = up;
    if (n & 1) {
        up[0] = lmmp_addmul_1_(up, m, n, up[0] * ninv1);
        up++;
    }
    for (mp_size_t j = n & ~(mp_size_t)1; j >= 2; j -= 2) {
        mp_limb_t q[2], qh;
        _umul64to128_(up[0], ninv1, &q[0], &qh);
        q[1] = qh + up[0] * ninv2 + up[1] * ninv1;
        mp_limb_t upn = up[n]; /* addmul_2 覆写 up[n]，先保存 */
        up[1] = lmmp_addmul_2_(up, m, n, q);
        /* addmul_2 写进第 n limb 的本轮新增量搬进刚清零的槽暂存：暂存位置比它的真实位置低 n 个 limb，
           全部轮次结束后由末尾的 lmmp_add_n_ 加回高半部分 */
        up[0] = up[n];         /* 暂存到刚清零的槽 */
        up[n] = upn;
        up += 2;
    }
    return lmmp_add_n_(dst, up0 + n, up0, n);
}

/**
 * @brief REDC 单步并规范化：[dst,n] = (t + q*m)/B^n mod m，结果 < m
 * @param dst 结果指针（n 个limb）
 * @param tp 被归约数兼工作区（2n 个limb，t < B^n*[m,n]，出口被破坏）
 * @param mc 蒙域上下文（须已完成 lmmp_mont_init_）
 * @warning sep(dst,tp), dst 与 mc 内各缓冲区均分离
 */
LMMP_IMPL void lmmp_mont_redc_(mp_ptr restrict dst, mp_ptr restrict tp, lmmp_mont_t* restrict mc);

/**
 * @brief 进蒙域：[dst,n] = [xp,n]*B^n mod [mp,n]
 * @param dst 结果指针（n 个limb）
 * @param xp 普通域输入（n 个limb，eqsep(dst,xp)）
 * @param n 操作数长度
 * @param prod 工作区（2n 个limb，出口被破坏，sep(dst,xp,mp)）
 * @param mp 模数（n 个limb）
 * @warning n>0, mp[0]%2==1, mp[n-1]>0, sep([prod|dst],mp)
 */
static inline void lmmp_mont_redcify_(
    mp_ptr              dst,
    mp_srcptr            xp,
    mp_size_t             n,
    mp_ptr    restrict prod,
    mp_srcptr restrict   mp
) {
    lmmp_zero(prod, n);
    lmmp_copy(prod + n, xp, n);
    lmmp_div_(NULL, dst, prod, 2 * n, mp, n);
}

/**
 * @brief 蒙域上下文初始化：切分 REDC 工作段并预计算 ninv 与探测基准
 * @param mc 上下文（出口就绪）
 * @param mp 模数（n 个limb，奇，mc->m 引用之，生命周期须覆盖上下文全程）
 * @param n 模数 limb 长度
 * @param arena 工作区分段头（lmmp_mont_need_(n,anchors) 个limb）
 * @param anchors 1 = 预计算 one/m1（蒙域 ±1 探测基准），0 = 免配
 * @param prod [2n] redcify 工作区（与 arena 分段分离，出口被破坏）
 * @warning n>0, mp[0]%2==1, mp[n-1]>0, sep([arena|prod],mp)
 * @note 分段布局见 lmmp_mont_t 注释；TEMP 工作区由调用者 TEMP_FREE 统一
 *       回收，SSA 变换缓存另经 lmmp_mont_free_ 释放
 */
static inline void lmmp_mont_init_(
    lmmp_mont_t*         mc,
    mp_srcptr            mp,
    mp_size_t             n,
    mp_ptr            arena,
    int             anchors,
    mp_ptr restrict    prod
) {
    mc->n = n;
    mc->m = mp;
    mc->mplan = NULL;
    mc->nplan = NULL;

    if (anchors) {
        mc->one = arena;
        mc->m1 = arena + n;
    } else {
        mc->one = mc->m1 = NULL;
    }
    if (n < REDC_BASECASE_THRESHOLD) {
        mc->ninv = NULL;
        mc->ninv1 = 0 - lmmp_binvert_ulong_(mp[0]);
        if (n > 1) {
            /* ninv2 = -m^(-1) mod B^2 的高 limb：由 m*ninv1 ≡ -1 mod B 展开
               （e = hi(mp[0]*ninv1)+1），n == 1 时 stride-2 用不到，不读 m[1] */
            mp_limb_t e = _umul64to64hi_(mp[0], mc->ninv1) + 1;
            mc->ninv2 = mc->ninv1 * e + mp[1] * mc->ninv1 * mc->ninv1;
        } else {
            mc->ninv2 = 0;
        }
        mc->q = mc->hi = mc->mscratch = NULL;
    } else {
        mp_size_t core = anchors ? 2 * n : 0;
        mc->ninv1 = mc->ninv2 = 0;
        mc->ninv = arena + core;
        mc->q = arena + core + n;
        mc->mscratch = arena + core + 2 * n;
        mc->hi = arena + core + 4 * n;
        /* ninv = -m^(-1) mod B^n：m 奇故其逆亦奇，取反加一不会越顶 */
        lmmp_binvert_(mc->ninv, mp, n, n);
        lmmp_not_(mc->ninv, mc->ninv, n);
        lmmp_inc(mc->ninv);
    }

    if (anchors) {
        /* one = B^n mod m：低位补 n 零 limb 实现 <<B^n，除法取余（m1 段先
           兼作被除数的高半载体） */
        lmmp_zero(mc->m1, n);
        mc->m1[0] = 1;
        lmmp_mont_redcify_(mc->one, mc->m1, n, prod, mp);
        /* m1 = m - one（one != 0 恒成立，无借位） */
        (void)lmmp_sub_n_(mc->m1, mp, mc->one, n);
    }
}

/* 释放蒙域上下文的 SSA 变换缓存（TEMP 工作区由调用者 TEMP_FREE 统一回收） */
static inline void lmmp_mont_free_(lmmp_mont_t* mc) {
    lmmp_mul_plan_free_(mc->mplan);
    mc->mplan = NULL;
    lmmp_mul_plan_free_(mc->nplan);
    mc->nplan = NULL;
}

/**
 * @brief 模幂滑动窗口尺寸（按指数位长分档）
 * @param eb 指数位长（>0）
 * @return 窗口宽 k ∈ [1,10]，奇次幂表长 2^(k-1)
 */
static inline unsigned lmmp_powmod_win_size_(mp_bitcnt_t eb) {
    unsigned k;
    static mp_bitcnt_t x[] = {7, 25, 81, 241, 673, 1793, 4609, 11521, 28161, ~(mp_bitcnt_t)0};
    for (k = 0; eb > x[k++];);
    return k;
}

/**
 * @brief 蒙域梯子（lmmp_powmod_odd_mont_）的调用者工作区长度
 * @param n 模数 limb 长度
 * @param eb 指数位长（>0）
 * @return 所需 limb 数：b2(n) + prod(2n) + 奇次幂表(n << (win-1))
 */
static inline mp_size_t lmmp_powmod_odd_mont_need_(mp_size_t n, mp_bitcnt_t eb) {
    return 3 * n + (n << (lmmp_powmod_win_size_(eb) - 1));
}

/**
 * @brief 奇模数蒙域模幂梯子（滑动窗口），结果留在蒙域
 * @param u 出口（n 个limb）= b^e·R mod m < m，亦为梯子累加器
 * @param bp 普通域基底（n 个limb，0 < [bp,n] < [mc->m,n]）
 * @param ep 指数（en 个limb，顶 limb 非零）
 * @param en 指数 limb 长度
 * @param mc 蒙域上下文（须已完成 lmmp_mont_init_）
 * @param b2 表生成暂存（n 个limb，b²R mod m，出口死）
 * @param prod 工作区（2n 个limb，平方/乘法全积兼 redcify，出口被破坏）
 * @param pp 奇次幂表（n << (lmmp_powmod_win_size_(eb)-1) 个limb，出口死）
 * @warning n>2 建议走 1/2 limb 特化（见 lmmp_powmod_odd_），sep 各段与 mc
 * @note 大尺寸比二进制梯子省约 30% 乘法；e=1 时即 redcify。同一 mc 跨多次
 *       调用可复用 ninv 与 SSA 变换缓存（同模数批量模幂/素性检验轮）
 */
LMMP_IMPL void lmmp_powmod_odd_mont_(
    mp_ptr       restrict u,
    mp_srcptr    restrict bp,
    mp_srcptr    restrict ep,
    mp_size_t             en,
    lmmp_mont_t* restrict mc,
    mp_ptr       restrict b2,
    mp_ptr       restrict prod,
    mp_ptr       restrict pp
);

#endif /* __LMMP_POWMOD_H__ */
