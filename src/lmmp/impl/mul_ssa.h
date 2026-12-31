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

#ifndef __LMMP_MUL_SSA_H__
#define __LMMP_MUL_SSA_H__

#include "impl/lmmp_macro.h"
#include "impl/mul_plan.h"

/**
 * @brief SSA 变换的系数交换槽与系数长度
 */
typedef struct {
    mp_ptr    temp_coef; /* 临时交换槽，长度至少为 lenw + 1 limb */
    mp_size_t lenw;      /* 扩展系数 limb 长度（模 B^lenw + 1，即 2^N + 1） */
} lmmp_ssa_ctx_t;

/**
 * @brief 单域 SSA 变换规格
 */
typedef struct {
    mp_size_t rn;        /* 模长（limb），对应模 B^rn ± 1 */
    mp_size_t k;         /* SSA 层数，变换点数 K = 2^k */
    mp_size_t M;         /* 每块比特数，满足 M * K = rn * LIMB_BITS */
    mp_size_t n_bits;    /* 扩展系数比特长 N = lenw * LIMB_BITS */
    mp_size_t lenw;      /* 扩展系数 limb 长度，完整系数占 nlen = lenw + 1 limb */
    mp_size_t rec_limbs; /* 点乘或平方递归工作区 limb 总数 */
} lmmp_ssa_spec_t;

/**
 * @brief 为固定模长 rn 的单域梅森或费马变换选择最优 SSA 规格。
 * @param s 输出单域变换规格指针
 * @param rn 模长（limb），对应模 B^rn ± 1
 * @param fermat 费马域取 1，梅森域取 0
 * @param repeats 预期复用次数（1 表示无缓存，MP_SIZE_MAX 表示无限复用）
 * @param sqr 平方取 1，乘法取 0，仅影响递归工作区长度
 * @warning s!=NULL, rn>0, repeats>0
 * @return 找到可行规格返回 1，否则返回 0
 */
LMMP_IMPL int lmmp_ssa_choose_single_(
    lmmp_ssa_spec_t*       s,
    mp_size_t             rn,
    int               fermat,
    mp_size_t        repeats,
    int                  sqr
);

/**
 * @brief 为双域全积或低半积选择共享半模长 h 的最优 SSA 规格。
 * @param sm 输出梅森域规格，与 sf 共享半模长 h = sm->rn
 * @param sf 输出费马域规格，两域可独立选取层数及半位旋转
 * @param na 较长操作数长度（limb）
 * @param nb 较短操作数长度（limb），须满足 0 < nb <= na
 * @param repeats 预期复用次数（1 表示无缓存，MP_SIZE_MAX 表示无限复用）
 * @param allow_shorten 是否允许缩短双域并附加低段补偿
 * @param sqr 平方取 1，乘法取 0，仅影响递归工作区长度
 * @warning sm!=NULL, sf!=NULL, nb>0, na>=nb, repeats>0
 */
LMMP_IMPL void lmmp_ssa_choose_dual_(
    lmmp_ssa_spec_t*      sm,
    lmmp_ssa_spec_t*      sf,
    mp_size_t             na,
    mp_size_t             nb,
    mp_size_t        repeats,
    int        allow_shorten,
    int                  sqr
);

/**
 * @brief 计算固定模长 rn 的单层普通费马变换规格（不展开递归）。
 * @param s 输出规格指针，rec_limbs 置零
 * @param rn 模长（limb）
 * @warning s!=NULL, rn>0
 */
LMMP_IMPL void lmmp_ssa_level_fermat_(lmmp_ssa_spec_t* s, mp_size_t rn);

/**
 * @brief 向上选取不小于 nh 的普通费马 SSA 对齐模长（供梅森分治半域使用）。
 * @param nh 目标模长下界（limb）
 * @warning nh>0
 * @return 不小于 nh 的普通费马对齐模长
 */
LMMP_IMPL mp_size_t lmmp_ssa_next_fermat_size_(mp_size_t nh);

/**
 * @brief 向上选取不小于 n 且带复用权重的最优可行梅森 SSA 模长。
 * @param n 目标模长下界（limb）
 * @param repeats 预期复用次数（1 表示无缓存，MP_SIZE_MAX 表示无限复用）
 * @warning n>0, repeats>0
 * @return 满足 lmmp_ssa_choose_single_ 往返一致性的最优梅森模长
 */
LMMP_IMPL mp_size_t lmmp_ssa_next_mersenne_size_(mp_size_t n, mp_size_t repeats);

/**
 * @brief 变换缓存计划中的 SSA 后端载荷（紧随 lmmp_mul_plan_s 公共头分配）
 */
typedef struct {
    lmmp_ssa_spec_t primary;    /* MERSENNE 单域规格，或 FULL/MULLO 的梅森域规格 */
    lmmp_ssa_spec_t secondary;  /* 仅 FULL/MULLO 有效：费马域规格 */
    mp_ptr*         m_spectrum; /* 梅森域变换谱指针数组 */
    mp_ptr*         f_spectrum; /* 费马域变换谱指针数组，MERSENNE 时为 NULL */
    mp_ptr          comp_lo;    /* 缩短计划缓存的 numb 低 t 个 limb，其余为 NULL */
} lmmp_ssa_plan_t;

/**
 * @brief 为 SSA 变换计划一次性分配公共头、后端载荷与数据缓冲区。
 * @param kind 计划种类（lmmp_plan_kind_t）
 * @param nb 被缓存操作数的原始 limb 长度
 * @param aux MULLO 存截断长度 n；MERSENNE 存预旋转量 rot；FULL 置 0
 * @param limbs 数据区所需 limb 总数
 * @param payload 输出 SSA 载荷指针
 * @param base 输出紧随载荷的数据区起始指针
 * @warning payload!=NULL, base!=NULL
 * @return 新建的不透明计划句柄（仅占 1 个独立块缓存槽）
 */
LMMP_IMPL lmmp_mul_plan_t lmmp_ssa_plan_alloc_(
    lmmp_plan_kind_t   kind,
    mp_size_t            nb,
    mp_size_t           aux,
    mp_size_t         limbs,
    lmmp_ssa_plan_t** payload,
    mp_ptr*            base
);

/**
 * @brief 创建单域梅森 SSA 变换计划并缓存 [numb,nb] * B^rot mod (B^rn - 1) 的变换谱。
 * @param rn 模长（limb），须存在可行梅森 SSA 规格
 * @param numb 被缓存操作数指针
 * @param nb 被缓存操作数 limb 长度（0 < nb <= rn）
 * @param rot 预旋转 limb 数（0 <= rot < rn，0 表示不旋转）
 * @param repeats 预期复用次数
 * @warning rn>0, numb!=NULL, 0<nb<=rn, rot<rn, repeats>0
 * @return 新建的计划句柄
 */
LMMP_IMPL lmmp_mul_plan_t lmmp_ssa_mersenne_plan_create_(
    mp_size_t      rn,
    mp_srcptr    numb,
    mp_size_t      nb,
    mp_size_t     rot,
    mp_size_t repeats
);

/**
 * @brief 根据给定双域规格创建全积或低半积 SSA 变换计划。
 * @param sm 梅森域规格指针
 * @param sf 费马域规格指针，须与 sm 共享半模长
 * @param numb 被缓存操作数指针
 * @param nb 被缓存操作数 limb 长度
 * @param kind 计划种类（LMMP_PLAN_FULL 或 LMMP_PLAN_MULLO）
 * @param payload 输出新建计划的 SSA 载荷指针
 * @warning sm!=NULL, sf!=NULL, numb!=NULL, payload!=NULL, sm->rn==sf->rn
 * @return 新建的计划句柄
 */
LMMP_IMPL lmmp_mul_plan_t lmmp_ssa_dual_plan_create_(
    const lmmp_ssa_spec_t*   sm,
    const lmmp_ssa_spec_t*   sf,
          mp_srcptr        numb,
          mp_size_t          nb,
          lmmp_plan_kind_t kind,
          lmmp_ssa_plan_t** payload
);

/**
 * @brief 执行单域梅森 SSA 变换计划 [dst,rn] = [numa,na] * 缓存操作数 mod (B^rn - 1)。
 * @param dst 输出结果缓冲区，长度至少为 rn
 * @param numa 可变操作数指针
 * @param na 可变操作数 limb 长度（0 < na <= rn）
 * @param plan 已创建的梅森 SSA 载荷指针
 * @warning eqsep(dst,numa), plan!=NULL, na>0
 */
LMMP_IMPL void lmmp_ssa_mersenne_plan_exec_(
          mp_ptr           dst,
          mp_srcptr       numa,
          mp_size_t         na,
    const lmmp_ssa_plan_t* plan
);

/**
 * @brief 执行双域全积 SSA 变换计划 [dst,2*na] = [numa,na] * [numb,na]。
 * @param dst 输出结果缓冲区，长度至少为 2*na
 * @param numa 可变操作数指针
 * @param na 操作数 limb 长度
 * @param plan 已创建的全积 SSA 载荷指针
 * @warning sep(dst,numa), plan!=NULL, na>0
 */
LMMP_IMPL void lmmp_ssa_full_plan_exec_(
          mp_ptr           dst,
          mp_srcptr       numa,
          mp_size_t         na,
    const lmmp_ssa_plan_t* plan
);

/**
 * @brief 执行双域低半积 SSA 变换计划 [dst,n] = [numa,n] * 缓存numb mod B^n。
 * @param dst 输出结果缓冲区，长度至少为 n
 * @param numa 可变操作数指针
 * @param n 操作数与截断长度（limb）
 * @param plan 已创建的低半积 SSA 载荷指针
 * @warning sep(dst,numa), plan!=NULL, n>0
 */
LMMP_IMPL void lmmp_ssa_mullo_plan_exec_(
          mp_ptr           dst,
          mp_srcptr       numa,
          mp_size_t          n,
    const lmmp_ssa_plan_t* plan
);

/**
 * @brief 不平衡全积 SSA 的尾块执行策略
 */
typedef enum {
    LMMP_SSA_TAIL_NONE     = 0, /* 整除无尾块（r == 0） */
    LMMP_SSA_TAIL_ABSORB   = 1, /* 末块拉长至 sna + r 走缩短补偿 */
    LMMP_SSA_TAIL_MERSENNE = 2, /* 复用计划内梅森单域谱（r + nb <= h） */
    LMMP_SSA_TAIL_DUAL     = 3, /* 复用计划内双域谱（r + nb > h） */
    LMMP_SSA_TAIL_UNCACHED = 4  /* 交由无缓存 lmmp_mul_ 处理 */
} lmmp_ssa_tail_mode_t;

/**
 * @brief 不平衡全积 SSA 的顶层执行方案
 */
typedef struct {
    int                  use_single; /* 非零表示直接走单块 lmmp_mul_ssa_ */
    lmmp_ssa_tail_mode_t tail_mode;  /* 多块模式下的尾块策略 */
    mp_size_t            sna;        /* 标准块长 2*h - nb（use_single == 0 时有效） */
    lmmp_ssa_spec_t      sm;         /* 梅森域规格 */
    lmmp_ssa_spec_t      sf;         /* 费马域规格 */
} lmmp_ssa_unbal_plan_t;

/**
 * @brief 为不平衡全积 [numa,na] * [numb,nb] 选择最优执行方案（单块或多块缓存与尾块策略）。
 * @param out 输出执行方案指针
 * @param na 较长操作数长度（limb）
 * @param nb 较短操作数长度（limb），须满足 0 < nb <= na
 * @warning out!=NULL, nb>0, na>=nb
 */
LMMP_IMPL void lmmp_ssa_choose_unbal_plan_(lmmp_ssa_unbal_plan_t* out, mp_size_t na, mp_size_t nb);

/**
 * @brief 预计算 SSA 点乘或平方递归树所需的全部临时工作区 limb 数。
 * @param rn 顶层扩展系数 limb 长度
 * @param sqr 平方取 1，乘法取 0
 * @warning rn>0
 * @return 所需工作区 limb 总数
 */
LMMP_IMPL mp_size_t lmmp_ssa_recurse_limbs_(mp_size_t rn, int sqr);

/**
 * @brief 计算单域顶层与递归工作区共需的 limb 总数。
 * @param s 单域变换规格指针
 * @param sqr 平方取 1，乘法取 0
 * @warning s!=NULL
 * @return 工作区 limb 总数
 */
LMMP_IMPL mp_size_t lmmp_ssa_pair_limbs_(const lmmp_ssa_spec_t* s, int sqr);

/**
 * @brief 使用给定单域规格执行一次费马或梅森模乘（或模平方）。
 * @param dst 输出结果缓冲区，费马域长 rn + 1，梅森域长 rn
 * @param numa 第一个操作数指针，长度为 na
 * @param na 第一个操作数的 limb 长度
 * @param numb 第二个操作数指针，长度为 nb（sqr == 1 时可忽略）
 * @param nb 第二个操作数的 limb 长度（sqr == 1 时可忽略）
 * @param s 单域变换规格指针
 * @param work 临时工作区，长度至少为 lmmp_ssa_pair_limbs_(s, sqr)
 * @param fermat 费马域取 1，梅森域取 0
 * @param sqr 平方取 1，乘法取 0
 * @warning eqsep(dst,[numa|numb]), s!=NULL, work!=NULL
 * @note 所有输入系数提取完毕后才写入 dst，因此允许 dst 与任一输入同址。
 */
LMMP_IMPL void lmmp_ssa_pair_mul_(
          mp_ptr              dst,
          mp_srcptr          numa,
          mp_size_t            na,
          mp_srcptr          numb,
          mp_size_t            nb,
    const lmmp_ssa_spec_t*      s,
          mp_ptr             work,
          int              fermat,
          int                 sqr
);

/**
 * @brief 就地平方 K0 个模 B^rn + 1 的系数。
 * @param pc1 系数指针数组，长度至少为 K0
 * @param K0 系数个数
 * @param rn 当前层扩展系数 limb 长度
 * @param scratch 预分配的线性临时工作区，长度至少为 lmmp_ssa_recurse_limbs_(rn, 1)
 * @warning pc1!=NULL, scratch!=NULL, rn>0
 */
LMMP_IMPL void lmmp_ssa_sqr_fermat_recurse_(mp_ptr* pc1, mp_size_t K0, mp_size_t rn, mp_ptr scratch);

/**
 * @brief 费马数模乘法 [dst,rn+1] = [numa,na] * [numb,nb] mod (B^rn + 1)。
 * @param dst 输出结果缓冲区，长度至少为 rn + 1
 * @param rn 模长（limb），由 lmmp_ssa_choose_single_ 判断可行性
 * @param numa 第一个操作数指针，长度为 na
 * @param na 第一个操作数的 limb 长度
 * @param numb 第二个操作数指针，长度为 nb
 * @param nb 第二个操作数的 limb 长度
 * @warning eqsep(dst,[numa|numb]), 0 <= [numa,na] < 2*B^rn, 0 <= [numb,nb] < 2*B^rn
 * @return 模长可行时写入结果并返回 1，否则不写入并返回 0
 */
LMMP_IMPL int lmmp_ssa_mul_fermat_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb);

/**
 * @brief 费马数模平方 [dst,rn+1] = [numa,na]^2 mod (B^rn + 1)。
 * @param dst 输出结果缓冲区，长度至少为 rn + 1
 * @param rn 模长（limb），由 lmmp_ssa_choose_single_ 判断可行性
 * @param numa 输入操作数指针，长度为 na
 * @param na 输入操作数的 limb 长度
 * @warning eqsep(dst,numa), 0 <= [numa,na] < 2*B^rn
 * @return 模长可行时写入结果并返回 1，否则不写入并返回 0
 */
LMMP_IMPL int lmmp_ssa_sqr_fermat_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na);

/**
 * @brief SSA 梅森数模乘法 [dst,rn] = [numa,na] * [numb,nb] mod (B^rn - 1)。
 * @param dst 输出结果缓冲区，长度至少为 rn
 * @param rn 模长（limb），由 lmmp_ssa_choose_single_ 判断可行性
 * @param numa 第一个操作数指针，长度为 na
 * @param na 第一个操作数的 limb 长度
 * @param numb 第二个操作数指针，长度为 nb
 * @param nb 第二个操作数的 limb 长度
 * @warning eqsep(dst,[numa|numb]), 0 <= [numa,na] < B^rn, 0 <= [numb,nb] < B^rn
 * @return 模长可行时写入结果并返回 1，否则不写入并返回 0
 */
LMMP_IMPL int lmmp_mul_mersenne_ssa_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb);

/**
 * @brief SSA 梅森数模平方 [dst,rn] = [numa,na]^2 mod (B^rn - 1)。
 * @param dst 输出结果缓冲区，长度至少为 rn
 * @param rn 模长（limb），由 lmmp_ssa_choose_single_ 判断可行性
 * @param numa 输入操作数指针，长度为 na
 * @param na 输入操作数的 limb 长度
 * @warning eqsep(dst,numa), 0 <= [numa,na] < B^rn
 * @return 模长可行时写入结果并返回 1，否则不写入并返回 0
 */
LMMP_IMPL int lmmp_sqr_mersenne_ssa_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na);

/**
 * @brief 从 numa 的第 bitoffset 比特起提取 bits 比特写入 [dst,lenw+1] 并清零高位。
 * @param dst 输出系数缓冲区，长度至少为 lenw + 1
 * @param numa 输入大数指针
 * @param bitoffset 起始比特偏移量（>= 0）
 * @param bits 提取比特数（0 < bits <= LIMB_BITS * lenw）
 * @param lenw 扩展系数 limb 长度
 * @warning sep(dst,numa)
 */
LMMP_IMPL void lmmp_ssa_extract_coef_(mp_ptr dst, mp_srcptr numa, mp_size_t bitoffset, mp_size_t bits, mp_size_t lenw);

/**
 * @brief 对模 2^N + 1 的系数执行左移，其中 N = ctx->lenw * LIMB_BITS。
 * @param ctx 变换上下文，提供临时交换槽和 lenw
 * @param coef 输入输出系数数组指针（会与 ctx->temp_coef 交换）
 * @param shl 左移比特数（0 < shl < 2*N）
 * @warning ctx!=NULL, coef!=NULL
 */
LMMP_IMPL void lmmp_ssa_shl_coef_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t shl);

/**
 * @brief 对模 2^N + 1 的系数执行右移，其中 N = ctx->lenw * LIMB_BITS。
 * @param ctx 变换上下文，提供临时交换槽和 lenw
 * @param coef 输入输出系数数组指针（会与 ctx->temp_coef 交换）
 * @param shr 右移比特数（0 < shr < 2*N）
 * @warning ctx!=NULL, coef!=NULL
 */
LMMP_IMPL void lmmp_ssa_shr_coef_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t shr);

/**
 * @brief 计算模 2^N + 1 下的半位旋转系数 2^shl * sqrt(2)，其中 N = ctx->lenw * LIMB_BITS。
 * @param ctx 变换上下文，复用其临时交换槽
 * @param coef 输入输出系数数组指针
 * @param shl 左移比特数（0 <= shl < 2*N）
 * @warning ctx!=NULL, coef!=NULL, (N & 3) == 0
 */
LMMP_IMPL void lmmp_ssa_sqrt2_coef_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t shl);

/**
 * @brief 正向 SSA 蝶形运算 (a, b) = (a + b, (a - b) << w) mod (2^N + 1)。
 * @param ctx 变换上下文
 * @param coef 系数指针数组，a 为 coef[0]，b 为 coef[wing]
 * @param wing 蝶形跨度
 * @param w 左移比特数（0 <= w < N）
 * @warning ctx!=NULL, coef!=NULL
 */
LMMP_IMPL void lmmp_ssa_bfy_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t wing, mp_size_t w);

/**
 * @brief 逆向 SSA 蝶形运算 (a, b) = (a + (b >> w), a - (b >> w)) mod (2^N + 1)。
 * @param ctx 变换上下文
 * @param coef 系数指针数组，a 为 coef[0]，b 为 coef[wing]
 * @param wing 蝶形跨度
 * @param w 右移比特数（0 <= w < N）
 * @warning ctx!=NULL, coef!=NULL
 */
LMMP_IMPL void lmmp_ssa_ibfy_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t wing, mp_size_t w);

/**
 * @brief 正向 SSA 蝶形数据面融合内核。
 * @param numc 输出差分支缓冲，长度 lenw
 * @param numa 输入输出和分支缓冲，长度 lenw
 * @param numb 第二个输入缓冲，长度 lenw
 * @param lenw 扩展系数 limb 长度
 * @param w limb 级左移偏移（0 <= w < lenw）
 * @param shl 比特级左移量（0 < shl < LIMB_BITS）
 * @param out 输出数组，依次返回 {chp, chn, shlcyo, (acyo << 1) | scyo}
 */
LMMP_IMPL void lmmp_ssa_bfy_fused_(
    mp_ptr    numc,
    mp_ptr    numa,
    mp_ptr    numb,
    mp_size_t lenw,
    mp_size_t    w,
    mp_size_t  shl,
    mp_limb_t* out
);

/**
 * @brief 逆向 SSA 蝶形数据面融合内核。
 * @param numc 输出差分支缓冲，长度 lenw
 * @param numa 输入输出和分支缓冲，长度 lenw
 * @param numb 第二输入缓冲，长度 lenw + 1，末次移位读取顶 limb
 * @param lenw 扩展系数 limb 长度
 * @param w limb 级右移偏移（0 <= w < lenw）
 * @param shr 比特级右移量（0 < shr < LIMB_BITS）
 * @return 打包进位 (acyo << 1) | bcyo
 */
LMMP_IMPL mp_limb_t lmmp_ssa_ibfy_fused_(
    mp_ptr    numc,
    mp_ptr    numa,
    mp_ptr    numb,
    mp_size_t lenw,
    mp_size_t    w,
    mp_size_t  shr
);

/**
 * @brief 正向 SSA 整 limb 旋转，含零旋转。numa 存和，numc 存分段差。
 * @param numc 差分支输出
 * @param numa 第一输入及和分支输出
 * @param numb 第二输入
 * @param lenw 系数长度，三个缓冲区各有 lenw 个 limb，互不重叠
 * @param w 左移 limb 数（0 <= w < lenw）
 * @return (chn << 2) | (acyo << 1) | scyo，chn 为第一段借位，scyo 为第二段借位
 */
LMMP_IMPL mp_limb_t lmmp_ssa_bfy_aligned_(mp_ptr numc, mp_ptr numa, mp_ptr numb, mp_size_t lenw, mp_size_t w);

/**
 * @brief 逆向 SSA 整 limb 旋转，含零旋转。第一段计算高 w 个 limb，第二段交换加减角色。
 * @param numc 第一段存和，第二段存差
 * @param numa 第一输入，第一段存差，第二段存和
 * @param numb 第二输入
 * @param lenw 系数长度，三个缓冲区各有 lenw 个 limb，互不重叠
 * @param w 右移 limb 数（0 <= w < lenw）
 * @return (acyo << 1) | bcyo，与 lmmp_ssa_ibfy_fused_ 相同
 */
LMMP_IMPL mp_limb_t lmmp_ssa_ibfy_aligned_(mp_ptr numc, mp_ptr numa, mp_ptr numb, mp_size_t lenw, mp_size_t w);

/**
 * @brief 对长度为 K = 2^k 的系数数组执行正向模 2^N + 1 SSA。
 * @param ctx 变换上下文
 * @param coef 系数指针数组，长度为 K
 * @param k SSA 层数（k >= 1）
 * @param w 相邻旋转因子的比特步长
 * @warning ctx!=NULL, coef!=NULL
 */
LMMP_IMPL void lmmp_ssa_fwd_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t k, mp_size_t w);

/**
 * @brief 对长度为 K = 2^k 的系数数组执行逆向模 2^N + 1 SSA（未除以 K）。
 * @param ctx 变换上下文
 * @param coef 系数指针数组，长度为 K
 * @param k SSA 层数（k >= 1）
 * @param w 相邻旋转因子的比特步长
 * @warning ctx!=NULL, coef!=NULL
 */
LMMP_IMPL void lmmp_ssa_inv_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t k, mp_size_t w);

/**
 * @brief 在 K/4 整除 N 且 K/2 不整除 N 时，于梅森变换最外层执行半位旋转蝶形。
 * @param ctx 变换上下文
 * @param coef 系数指针数组，长度为 K = 2^k
 * @param k SSA 层数（k >= 2）
 * @param inverse 逆变换取 1，正变换取 0
 * @warning ctx!=NULL, coef!=NULL
 */
LMMP_IMPL void lmmp_ssa_mersenne_half_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t k, int inverse);

/**
 * @brief 将费马域点乘结果重组为模 B^rn + 1 的输出 [dst,rn+1]。
 * @param ctx 变换上下文
 * @param dst 输出缓冲区，长度至少为 rn + 1
 * @param pfca 系数指针数组，长度为 K
 * @param K 变换点数 K = 2^k
 * @param k SSA 层数
 * @param n_bits 扩展系数比特长 N = ctx->lenw * LIMB_BITS
 * @param M 每块比特数
 * @param rn 模长（limb）
 * @warning ctx!=NULL, dst!=NULL, pfca!=NULL
 */
LMMP_IMPL void lmmp_ssa_fermat_recombine_(
    lmmp_ssa_ctx_t*    ctx,
    mp_ptr             dst,
    mp_ptr*           pfca,
    mp_size_t            K,
    mp_size_t            k,
    mp_size_t       n_bits,
    mp_size_t            M,
    mp_size_t           rn
);

/**
 * @brief 将梅森域点乘结果重组为模 B^rn - 1 的输出 [dst,rn]。
 * @param ctx 变换上下文
 * @param dst 输出缓冲区，长度至少为 rn
 * @param pfca 系数指针数组，长度为 K
 * @param K 变换点数 K = 2^k
 * @param k SSA 层数
 * @param M 每块比特数
 * @param rn 模长（limb）
 * @warning ctx!=NULL, dst!=NULL, pfca!=NULL
 */
LMMP_IMPL void lmmp_ssa_mersenne_recombine_(
    lmmp_ssa_ctx_t*  ctx,
    mp_ptr           dst,
    mp_ptr*         pfca,
    mp_size_t          K,
    mp_size_t          k,
    mp_size_t          M,
    mp_size_t         rn
);

#endif /* __LMMP_MUL_SSA_H__ */
