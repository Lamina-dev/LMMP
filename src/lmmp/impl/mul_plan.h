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

#ifndef __LMMP_MUL_PLAN_H__
#define __LMMP_MUL_PLAN_H__

#include "impl/lmmp_macro.h"
#include "impl/longlong.h"
#include "lmmp/lmmpn.h"
#include <mparam.h>

/* 单后端桥接的内联部分。保留编译期阈值与直调，形状层不依赖引擎私有头。 */
#define LMMP_MUL_LARGE_THRESHOLD MUL_SSA_THRESHOLD
#define LMMP_SQR_LARGE_THRESHOLD SQR_SSA_THRESHOLD
#define lmmp_mul_large_          lmmp_mul_ssa_
#define lmmp_sqr_large_          lmmp_sqr_ssa_
#define lmmp_mul_large_unbalance_ lmmp_mul_ssa_unbalance_
#define lmmp_mullo_large_        lmmp_mullo_ssa_

/**
 * @brief 8 B 不透明变换缓存计划句柄；NULL 表示未启用缓存
 */
typedef struct lmmp_mul_plan_s* lmmp_mul_plan_t;

/**
 * @brief 变换缓存计划的底层乘法引擎类型
 */
typedef enum {
    LMMP_MUL_BACKEND_SSA = 0 /* Schönhage–Strassen SSA 引擎 */
} lmmp_mul_backend_t;

/**
 * @brief 变换缓存计划的运算种类
 */
typedef enum {
    LMMP_PLAN_MERSENNE = 0, /* 单域梅森模乘 mod (B^rn - 1) */
    LMMP_PLAN_FULL     = 1, /* 双域全积乘法 */
    LMMP_PLAN_MULLO    = 2  /* 双域低半积乘法 mod B^n */
} lmmp_plan_kind_t;

/**
 * @brief 已知低段约束的表达形式
 */
typedef enum {
    LMMP_KNOWN_LO_EXACT = 0, /* P mod B^nb == lo */
    LMMP_KNOWN_LO_ONE   = 1, /* P mod B^nb == 1（lo 传 NULL） */
    LMMP_KNOWN_LO_NEG   = 2  /* (P + lo) mod B^nb == 0 */
} lmmp_known_lo_mode_t;

/**
 * @brief 无除法整数摊薄选路：判断在 repeats 次复用下是否值得启用变换缓存
 * @param m 问题尺寸（limb）
 * @param repeats 预期复用次数（< 2 恒不缓存，MP_SIZE_MAX 表示无限复用）
 * @param tinf 无限复用时的渐近缓存阈值
 * @param t2 两次复用时的阈值上限
 * @return 非零表示启用缓存，0 表示不缓存
 */
static inline int lmmp_plan_should_cache_(
    mp_size_t m, mp_size_t repeats, mp_size_t tinf, mp_size_t t2
) {
    if (repeats < 2 || m < tinf)
        return 0;
    if (m >= t2 || repeats == MP_SIZE_MAX)
        return 1;
    return (u128)(m - tinf) * (u128)(repeats - 1) >= (u128)(t2 - tinf);
}

/**
 * @brief 判断梅森模乘在给定模长与复用次数下是否启用缓存
 * @param m 模长（limb）
 * @param repeats 预期复用次数
 * @return 非零表示启用缓存，0 表示不缓存
 */
static inline int lmmp_should_cache_mersenne_(mp_size_t m, mp_size_t repeats) {
    return lmmp_plan_should_cache_(m, repeats, MUL_MERSENNE_CACHE_INF_THRESHOLD, MUL_MERSENNE_SSA_THRESHOLD);
}

/**
 * @brief 判断等长全积在给定输入长度与复用次数下是否启用缓存
 * @param n 输入长度（limb）
 * @param repeats 预期复用次数
 * @return 非零表示启用缓存，0 表示不缓存
 */
static inline int lmmp_should_cache_mul_n_(mp_size_t n, mp_size_t repeats) {
    return lmmp_plan_should_cache_(n, repeats, MUL_N_CACHE_INF_THRESHOLD, MUL_SSA_THRESHOLD);
}

/**
 * @brief 判断低半积在给定截断长度与复用次数下是否启用缓存
 * @param n 操作数与截断长度（limb）
 * @param repeats 预期复用次数
 * @return 非零表示启用缓存，0 表示不缓存
 */
static inline int lmmp_should_cache_mullo_(mp_size_t n, mp_size_t repeats) {
    return lmmp_plan_should_cache_(n, repeats, MULLO_CACHE_INF_THRESHOLD, MULLO_DC_THRESHOLD);
}

/**
 * @brief 读取已创建梅森变换计划的实际模长
 * @param plan 已创建的梅森计划句柄
 * @warning plan!=NULL，且须为 LMMP_PLAN_MERSENNE 类型
 * @return 计划创建时锁定的模长（limb）
 * @note 尾块复用已有计划时即使剩余次数降为 1，仍须沿用此模长。
 */
LMMP_IMPL mp_size_t lmmp_mersenne_plan_size_(lmmp_mul_plan_t plan);

/**
 * @brief 根据数学下界与预期复用次数查询最优可行梅森模长
 * @param min_rn 数学要求的最小模长（limb）
 * @param repeats 预期复用次数（1 表示不缓存，MP_SIZE_MAX 表示无限复用）
 * @warning min_rn>0, repeats>0
 * @return 不小于 min_rn 且与当前后端和缓存策略匹配的可行模长
 */
LMMP_IMPL mp_size_t lmmp_mersenne_size_(mp_size_t min_rn, mp_size_t repeats);

/**
 * @brief 尝试由大数后端直接执行梅森模乘或模平方
 * @param dst 输出结果缓冲区，长度至少为 rn
 * @param rn 模长（limb）
 * @param numa 第一个操作数指针，长度为 na
 * @param na 第一个操作数的 limb 长度
 * @param numb 第二个操作数指针，长度为 nb（sqr 取 1 时可忽略）
 * @param nb 第二个操作数的 limb 长度（sqr 取 1 时可忽略）
 * @param sqr 平方取 1，乘法取 0
 * @warning eqsep(dst,[numa|numb])
 * @return 后端可处理且已写入结果返回 1，否则不写入并返回 0
 */
LMMP_IMPL int lmmp_try_mersenne_(
    mp_ptr    dst,
    mp_size_t  rn,
    mp_srcptr numa,
    mp_size_t  na,
    mp_srcptr numb,
    mp_size_t  nb,
    int       sqr
);

/**
 * @brief 分治梅森数模乘法 [dst,rn] = [numa,na] * [numb,nb] mod (B^rn - 1)。
 * @param dst 输出结果缓冲区，长度至少为 rn
 * @param rn 模长（limb）
 * @param numa 第一个操作数指针，长度为 na
 * @param na 第一个操作数的 limb 长度
 * @param numb 第二个操作数指针，长度为 nb
 * @param nb 第二个操作数的 limb 长度
 * @warning sep(dst,[numa|numb]), 0 < nb <= na <= rn, na + nb > rn / 2
 */
LMMP_IMPL void lmmp_mul_mersenne_dc_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb);

/**
 * @brief 梅森数模乘法分派入口 [dst,rn] = [numa,na] * [numb,nb] mod (B^rn - 1)。
 * @param dst 输出结果缓冲区，长度至少为 rn
 * @param rn 模长（任意正尺寸均可，后端无法处理时改走分治）
 * @param numa 第一个操作数指针，长度为 na
 * @param na 第一个操作数的 limb 长度
 * @param numb 第二个操作数指针，长度为 nb
 * @param nb 第二个操作数的 limb 长度
 * @warning sep(dst,[numa|numb]), 0 <= [numa,na] < B^rn, 0 <= [numb,nb] < B^rn
 */
LMMP_IMPL void lmmp_mul_mersenne_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb);

/**
 * @brief 分治梅森数模平方 [dst,rn] = [numa,na]^2 mod (B^rn - 1)。
 * @param dst 输出结果缓冲区，长度至少为 rn
 * @param rn 模长（limb）
 * @param numa 输入操作数指针，长度为 na
 * @param na 输入操作数的 limb 长度
 * @warning sep(dst,numa), 0 < na <= rn, 4*na > rn
 */
LMMP_IMPL void lmmp_sqr_mersenne_dc_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na);

/**
 * @brief 梅森数模平方分派入口 [dst,rn] = [numa,na]^2 mod (B^rn - 1)。
 * @param dst 输出结果缓冲区，长度至少为 rn
 * @param rn 模长（任意正尺寸均可，后端无法处理时改走分治）
 * @param numa 输入操作数指针，长度为 na
 * @param na 输入操作数的 limb 长度
 * @warning sep(dst,numa), 0 <= [numa,na] < B^rn
 */
LMMP_IMPL void lmmp_sqr_mersenne_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na);


/**
 * @brief 释放变换计划句柄及其独立分配块（允许传入 NULL）
 * @param plan 待释放的计划句柄
 */
LMMP_IMPL void lmmp_mul_plan_free_(lmmp_mul_plan_t plan);

/**
 * @brief 创建单域梅森变换计划并缓存 [numb,nb] * B^rot mod (B^rn - 1) 的变换谱
 * @param rn 模长，须为启用缓存时 lmmp_mersenne_size_ 返回的可行尺寸
 * @param numb 被缓存操作数指针
 * @param nb 被缓存操作数 limb 长度（0 < nb <= rn）
 * @param rot 预旋转 limb 数（0 <= rot < rn，0 表示不旋转）
 * @param repeats 预期复用次数
 * @return 新建的计划句柄；后续调用方可在 exec 前释放 numb
 */
LMMP_IMPL lmmp_mul_plan_t lmmp_mul_mersenne_plan_create_(
    mp_size_t   rn,
    mp_srcptr numb,
    mp_size_t   nb,
    mp_size_t  rot,
    mp_size_t repeats
);

/**
 * @brief 执行梅森变换计划 [dst,rn] = [numa,na] * 缓存操作数 mod (B^rn - 1)
 * @param dst 输出结果缓冲区，长度至少为 rn
 * @param numa 可变操作数指针
 * @param na 可变操作数 limb 长度（0 < na <= rn）
 * @param plan 已创建的梅森计划句柄
 * @warning eqsep(dst,numa), plan!=NULL
 */
LMMP_IMPL void lmmp_mul_mersenne_plan_exec_(mp_ptr dst, mp_srcptr numa, mp_size_t na, lmmp_mul_plan_t plan);

/**
 * @brief 创建等长全积计划并缓存 [numb,n]
 * @param numb 被缓存操作数指针
 * @param n 操作数 limb 长度（n > 0）
 * @param repeats 预期复用次数
 * @return 新建的计划句柄（梅森谱、费马谱与缩短补偿低段合入同一独立块）
 */
LMMP_IMPL lmmp_mul_plan_t lmmp_mul_n_plan_create_(mp_srcptr numb, mp_size_t n, mp_size_t repeats);

/**
 * @brief 执行等长全积计划 [dst,2*n] = [numa,n] * [numb,n]
 * @param dst 输出结果缓冲区，长度至少为 2*n
 * @param numa 可变操作数指针
 * @param plan 已创建的全积计划句柄
 * @warning sep(dst,numa), plan!=NULL
 */
LMMP_IMPL void lmmp_mul_n_plan_exec_(mp_ptr dst, mp_srcptr numa, lmmp_mul_plan_t plan);

/**
 * @brief 创建低半积 mullo 变换计划并缓存 [numb,n]
 * @param numb 被缓存操作数指针
 * @param n 操作数与截断长度（n > 0）
 * @param repeats 预期复用次数
 * @return 新建的计划句柄
 */
LMMP_IMPL lmmp_mul_plan_t lmmp_mullo_plan_create_(mp_srcptr numb, mp_size_t n, mp_size_t repeats);

/**
 * @brief 执行低半积 mullo 变换计划 [dst,n] = [numa,n] * 缓存numb mod B^n
 * @param dst 输出结果缓冲区，长度至少为 n
 * @param numa 可变操作数指针，长度为 n
 * @param plan 已创建的 mullo 计划句柄
 * @warning sep(dst,numa), plan!=NULL
 */
LMMP_IMPL void lmmp_mullo_plan_exec_(mp_ptr dst, mp_srcptr numa, lmmp_mul_plan_t plan);

/**
 * @brief 带复用摊薄选路的等长全积 [dst,2*n] = [numa,n] * [numb,n]
 * @param dst 输出缓冲区，长度至少为 2*n
 * @param numa 可变操作数指针，长度为 n
 * @param numb 固定操作数指针，长度为 n（计划复用时缓存此侧）
 * @param n 操作数 limb 长度
 * @param repeats 预期复用次数（1 表示不缓存）
 * @param plan 可选计划句柄指针（NULL 表示不缓存）
 * @warning n>0, sep(dst,[numa|numb])
 */
LMMP_IMPL void lmmp_mul_n_plan_(
    mp_ptr           dst,
    mp_srcptr       numa,
    mp_srcptr       numb,
    mp_size_t          n,
    mp_size_t    repeats,
    lmmp_mul_plan_t* plan
);

/**
 * @brief 带复用摊薄选路的低半积或低半平方 [dst,n] = [numa,n] * [numb,n] mod B^n
 * @param dst 输出缓冲区，长度至少为 n
 * @param numa 可变操作数指针，长度为 n
 * @param numb 固定操作数指针，长度为 n（计划复用时缓存此侧；允许与 numa 同址走低半平方）
 * @param n 操作数与截断长度
 * @param scratch 可选分治工作缓冲区；非空时长度至少为 2*n 个 limb，为空时按需内部申请
 * @param repeats 预期复用次数（1 表示不缓存）
 * @param plan 可选计划句柄指针（NULL 表示不缓存）
 * @warning n>0, scratch==NULL 或 sep(scratch,[numa|numb]), sep(dst,[numa|numb|scratch])
 * @note numa == numb 时自动按 SQRLO_DC_THRESHOLD 分派低半平方且不建缓存计划。
 */
LMMP_IMPL void lmmp_mullo_n_plan_(
    mp_ptr           dst,
    mp_srcptr       numa,
    mp_srcptr       numb,
    mp_size_t          n,
    mp_ptr       scratch,
    mp_size_t    repeats,
    lmmp_mul_plan_t* plan
);

/**
 * @brief 已知 [lo,n] = [numa,n]^2 mod B^n，求 [dst,n] = floor([numa,n]^2 / B^n)
 * @param dst 输出高半平方，长度为 n 个 limb
 * @param numa 被平方数，长度为 n 个 limb
 * @param n 被平方数与输出的 limb 长度
 * @param lo 平方的精确低 n limb
 * @param tp 工作缓冲区，长度至少为 2*n 个 limb
 * @warning n>0, sep(dst,[numa|lo|tp]), sep(tp,[numa|lo])
 */
LMMP_IMPL void lmmp_sqr_hi_known_lo_(mp_ptr dst, mp_srcptr numa, mp_size_t n, mp_srcptr lo, mp_ptr tp);

/**
 * @brief 已知低 nb limb 约束，精确求高 na limb（P = [fixed,na] * [var,nb]）
 * @param dst 输出缓冲区，长度至少为 na
 * @param fixed 固定操作数指针，长度为 na（计划复用时缓存此侧）
 * @param na fixed 与输出 limb 长度
 * @param var 可变操作数指针，长度为 nb
 * @param nb var 与已知低段 limb 长度（0 < nb <= na）
 * @param lo 已知低段指针（LMMP_KNOWN_LO_ONE 时传 NULL）
 * @param mode EXACT: P mod B^nb == lo；ONE: P mod B^nb == 1；NEG: (P + lo) mod B^nb == 0
 * @param repeats 预期复用次数（1 表示不缓存）
 * @param plan 可选计划句柄指针（NULL 表示不缓存）
 * @warning sep(dst,[fixed|var|lo]), 0<nb<=na
 */
LMMP_IMPL void lmmp_mul_hi_known_lo_(
    mp_ptr                  dst,
    mp_srcptr             fixed,
    mp_size_t                na,
    mp_srcptr               var,
    mp_size_t                nb,
    mp_srcptr                lo,
    lmmp_known_lo_mode_t   mode,
    mp_size_t           repeats,
    lmmp_mul_plan_t*       plan
);

/**
 * @brief 已知低 nb limb，求 2:1 中段 [dst,na-nb] = floor(([numa,na] * [numb,nb]) / B^nb) mod B^(na-nb)
 * @param dst 输出缓冲区，长度至少为 na - nb
 * @param numa 较长操作数指针，长度为 na
 * @param na numa 的 limb 长度
 * @param numb 较短操作数指针，长度为 nb
 * @param nb numb 的 limb 长度（0 < na - nb <= nb < na）
 * @param lo 已知低段指针（NULL 表示低 nb limb 恒为 1）
 * @param tp 可选工作缓冲区，非 NULL 时容量须至少 na + nb limb；NULL 时内部申请 TEMP
 * @warning sep(dst,[numa|numb|lo|tp]), 0<na-nb<=nb<na
 */
LMMP_IMPL void lmmp_mul_mid_known_lo_(
    mp_ptr    dst,
    mp_srcptr numa,
    mp_size_t  na,
    mp_srcptr numb,
    mp_size_t  nb,
    mp_srcptr  lo,
    mp_ptr     tp
);

/**
 * @brief 非负窄带余数更新：R = [ap,dn+qn] - [dp,dn] * [qp,qn]（0 <= R < (B/2) * B^dn）
 * @param ap 输入输出被减数，低 dn limb 写回余数低段
 * @param dp 固定除数指针，长度为 dn（计划复用时缓存此侧）
 * @param dn dp 的 limb 长度
 * @param qp 商块指针，长度为 qn
 * @param qn qp 的 limb 长度（0 < qn <= dn）
 * @param repeats 预期复用次数（1 表示不缓存）
 * @param plan 可选计划句柄指针（NULL 表示不缓存）
 * @warning sep(ap,[dp|qp]), 0<qn<=dn
 * @return 余数高 limb floor(R / B^dn)
 */
LMMP_IMPL mp_limb_t lmmp_submul_bounded_(
    mp_ptr           ap,
    mp_srcptr        dp,
    mp_size_t        dn,
    mp_srcptr        qp,
    mp_size_t        qn,
    mp_size_t   repeats,
    lmmp_mul_plan_t* plan
);

/**
 * @brief 高位与 B^exp_limbs 相消的带号窄带残差：R = [numa,na] * ([numb,nb] + top1 * B^nb) - B^exp_limbs
 * @param dst 输出缓冲区，长度至少为 nres
 * @param numa 第一个操作数，长度为 na
 * @param na numa 的 limb 长度
 * @param numb 第二个操作数，长度为 nb
 * @param nb numb 的 limb 长度
 * @param nres 有效残差窗口 limb 数（契约 |R| < B^nres / 2）
 * @param exp_limbs 相消幂次（limb）
 * @param top1 0 或 1，表示 numb 是否隐含最高位 B^nb
 * @warning sep(dst,[numa|numb]), nres<=exp_limbs, top1 == 0 || top1 == 1
 * @return 0 表示 R >= 0（dst 为 R）；1 表示 R < 0（dst 为 1 的补码 ~|R| = B^nres - 1 + R）
 */
LMMP_IMPL int lmmp_mul_signed_res_(
    mp_ptr          dst,
    mp_srcptr      numa,
    mp_size_t        na,
    mp_srcptr      numb,
    mp_size_t        nb,
    mp_size_t      nres,
    mp_size_t exp_limbs,
    int            top1
);

/**
 * @brief 高位与 B^exp_limbs 相消的平方带号窄带残差：R = [numa,na]^2 * [numb,nb] - B^exp_limbs
 * @param dst 输出缓冲区，长度至少为 nres
 * @param numa 被平方操作数，长度为 na
 * @param na numa 的 limb 长度
 * @param numb 第三因子，长度为 nb
 * @param nb numb 的 limb 长度
 * @param nres 有效残差窗口 limb 数（契约 |R| < B^nres / 2）
 * @param exp_limbs 相消幂次（limb）
 * @warning sep(dst,[numa|numb]), nres<=exp_limbs
 * @return 0 表示 R >= 0（dst 为 R）；1 表示 R < 0（dst 为 1 的补码 ~|R| = B^nres - 1 + R）
 */
LMMP_IMPL int lmmp_sqrmul_signed_res_(
    mp_ptr          dst,
    mp_srcptr      numa,
    mp_size_t        na,
    mp_srcptr      numb,
    mp_size_t        nb,
    mp_size_t      nres,
    mp_size_t exp_limbs
);

#endif /* __LMMP_MUL_PLAN_H__ */
