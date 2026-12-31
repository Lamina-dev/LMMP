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

#ifndef __LMMP_PRIME_CTX_N_H__
#define __LMMP_PRIME_CTX_N_H__

#include "impl/inlines.h"
#include "impl/lmmp_macro.h"
#include "impl/longlong.h"
#include "impl/powmod.h"
#include "lmmp/lmmpn.h"
#include "prime/is_prime.h"

/* 绑定或当前整数缓存中单 limb 基底 MR 记录表的最大槽位数（不含基底 2） */
#define PRIME_CTX_SPRP1_CAP 32

/**
 * @brief 短除上下文：归一化除数顶 2 limb 及其 2/1 逆元（供 nn>=3 单 limb 基底路径共用）
 */
typedef struct {
    mp_srcptr n;    /**< 模数 [n,nn]（奇，顶 limb 非零，nn>=3） */
    mp_limb_t d1;   /**< [n,nn]<<sh 的顶 limb（MSB 置 1） */
    mp_limb_t d0;   /**< [n,nn]<<sh 的次顶 limb */
    mp_limb_t dinv; /**< (B^3-1)/(d1*B+d0) - B（_udiv_qr_3by2 的预计算逆元） */
    mp_size_t nn;   /**< 模数 limb 长度 */
    mp_bitcnt_t sh; /**< clz(n[nn-1])，归一化左移位数 */
} ipn_sdiv_t;

/**
 * @brief 初始化短除上下文
 * @param sd 待初始化的短除上下文
 * @param np 模数指针（nn 个 limb）
 * @param nn 模数 limb 长度
 * @warning sd!=NULL, np!=NULL, nn>2, np[nn-1]>0, np[0]%2==1
 */
static inline void ipn_sdiv_init_(ipn_sdiv_t* sd, mp_srcptr np, mp_size_t nn) {
    mp_bitcnt_t sh = lmmp_leading_zeros_(np[nn - 1]);
    sd->n = np;
    sd->nn = nn;
    sd->sh = sh;
    if (sh == 0) {
        sd->d1 = np[nn - 1];
        sd->d0 = np[nn - 2];
    } else {
        sd->d1 = (np[nn - 1] << sh) | (np[nn - 2] >> (LIMB_BITS - sh));
        sd->d0 = (np[nn - 2] << sh) | (np[nn - 3] >> (LIMB_BITS - sh));
    }
    sd->dinv = lmmp_inv_2_1_(sd->d1, sd->d0);
}

/**
 * @brief 蒙域内乘单 limb 裸标量：x <- x*a mod [sd->n,sd->nn]
 * @param x 蒙域剩余（nn 个 limb，原地读写）
 * @param a 裸标量（a < B）
 * @param sd 已初始化的短除上下文
 * @warning x!=NULL, sd!=NULL, x < [sd->n,sd->nn], sep(x,sd->n)
 */
static inline void ipn_sdiv_mul1_(mp_ptr x, mp_limb_t a, const ipn_sdiv_t* sd) {
    mp_size_t nn = sd->nn;
    mp_limb_t cy = lmmp_mul_1_(x, x, nn, a);

    mp_limb_t u2, u1, u0;
    if (sd->sh == 0) {
        u2 = cy;
        u1 = x[nn - 1];
        u0 = x[nn - 2];
    } else {
        u2 = (cy << sd->sh) | (x[nn - 1] >> (LIMB_BITS - sd->sh));
        u1 = (x[nn - 1] << sd->sh) | (x[nn - 2] >> (LIMB_BITS - sd->sh));
        u0 = (x[nn - 2] << sd->sh) | (x[nn - 3] >> (LIMB_BITS - sd->sh));
    }

    mp_limb_t q;
    if (u2 >= sd->d1) {
        q = LIMB_MAX;
    } else {
        mp_limb_t r1, r0;
        _udiv_qr_3by2(q, r1, r0, u2, u1, u0, sd->d1, sd->d0, sd->dinv);
        (void)r1;
        (void)r0;
    }

    mp_limb_t hi = cy - lmmp_submul_1_(x, sd->n, nn, q);
    while (hi != 0)
        hi += lmmp_add_n_(x, x, sd->n, nn);
}

/* 单 limb 基底事实。层数为通过时首个 1 的下标 h，拒绝时为截断下标 c。
   tag 是末三层投影在同一参照组中的模 8 指数，只有 0 和 4 与组无关。 */
#define PRIME_LEVEL_UNKNOWN MP_HLIMB_MAX
#define PRIME_TAG_UNKNOWN   MP_BYTE_MAX
#define PRIME_J_MASK        0x03u
#define PRIME_J_POS         0x01u
#define PRIME_J_NEG         0x02u
#define PRIME_J_ZERO        0x03u
#define PRIME_F_MASK        0x0cu
#define PRIME_F_YES         0x04u
#define PRIME_F_NO          0x08u
#define PRIME_H_MASK        0x30u
#define PRIME_H_POS         0x10u
#define PRIME_H_NEG         0x20u
#define PRIME_H_OTHER       0x30u
#define PRIME_UNIT          0x40u
#define PRIME_REPLACEABLE   0x80u

typedef struct {
    mp_limb_t base;
    mp_hlimb_t level;
    signed char mr;      /**< LMMP_PRIME_TRUTH_*，-1 不能用作布尔值 */
    mp_byte_t tag;
    mp_byte_t group;
    mp_byte_t aux;       /**< 独立的 J、F、半指数、互素信息和可替换标记 */
} prime_ctx_sprp1_entry_t;

static inline prime_ctx_sprp1_entry_t prime_fact_(mp_limb_t base, int mr, mp_bitcnt_t level) {
    prime_ctx_sprp1_entry_t e = {
        base, level < PRIME_LEVEL_UNKNOWN ? (mp_hlimb_t)level : PRIME_LEVEL_UNKNOWN,
        (signed char)mr, PRIME_TAG_UNKNOWN, 0, 0
    };
    if (mr == LMMP_PRIME_TRUTH_YES && level <= 1) e.tag = (mp_byte_t)(4 * level);
    return e;
}

/**
 * @brief 当前整数的已验证数学事实与总体结论（清缓存后保留，换数或 reset 时清空）
 */
typedef struct {
    int result;                          /**< 总体结论：LMMP_PRIME_UNKNOWN/COMPOSITE/PROVEN/PROBABLE */
    mp_byte_t mr_total;                  /**< 已通过的额外随机 MR 轮数，不计固定基底与单项调用 */
    mp_byte_t mr_full;                   /**< 其中按全域分布抽取的轮数 */
    mp_limb_t n_lo;                      /**< 当前整数低 limb */
    mp_qlimb_t sieved_after;             /**< 试除跳过的最后一个奇素数，从 3 开始时为 0 */
    mp_qlimb_t sieved_through;           /**< 实测排除 sieved_after < p <= sieved_through 的奇素因子 */
    int is_square;                       /**< 完全平方状态（LMMP_PRIME_TRUTH_*） */
    mp_limb_t sieved_premise;            /**< 调用者按契约保证的试除下界前提 */
    mp_ssize_t v2_nm1;                   /**< n-1 的 2 进赋值 v2(n-1)，未知为 -1 */
    prime_ctx_sprp1_entry_t two;          /**< 基底 2 不占普通槽位 */
    int sprp2_m1;                        /**< 是否检出 2^((n-1)/2) == -1 (mod n)（LMMP_PRIME_TRUTH_*） */
    int lucas_std;                       /**< 标准强 Lucas-Selfridge 状态（LMMP_PRIME_TRUTH_*） */
    int lucas_bfw;                       /**< 加强版 Lucas-Selfridge（BFW）状态（LMMP_PRIME_TRUTH_*） */
    prime_ctx_sprp1_entry_t sprp1[PRIME_CTX_SPRP1_CAP]; /**< 其余单 limb 基底强测试记录表 */
    mp_qlimb_t sprp1_cnt;                /**< sprp1 已使用槽位数 */
    mp_byte_t order[PRIME_CTX_SPRP1_CAP]; /**< 绑定大整数时按基底升序排列的普通槽号 */
    bool has_external_facts;             /**< 本次已接收调用者保证的单基底前提 */
    signed char last_j;                  /**< 最后确认的带符号 Selfridge 候选的 Jacobi */
    mp_limb_t last_dabs;                 /**< 0 表示尚无连续选参信息 */
} prime_ctx_info_t;

/**
 * @brief 大整数（nn >= 3）的 Montgomery、短除与工作缓冲可重算缓存
 * @note arena 与 pp 由 lmmp_alloc/lmmp_realloc 管理，严禁持有 TEMP 池指针。
 */
typedef struct {
    mp_size_t nn;        /**< 当前缓存对应的模数 limb 长度 */
    mp_size_t cap_limbs; /**< arena 已分配容量（limb 数） */
    mp_size_t pp_cap;    /**< 全域滑窗奇次幂表 pp 的已分配容量（limb 数） */
    mp_ptr arena;        /**< 主工作区首址，分片承载 mc/prod/d 和五段可交换缓冲 */
    mp_ptr prod;         /**< 平方与乘法全积工作区 [2*nn] */
    mp_ptr root_c;       /**< C 或备用区段 [nn] */
    mp_ptr root_g;       /**< G 或备用区段 [nn] */
    mp_ptr d;            /**< (n-1)>>t 缓冲 [dn] */
    mp_ptr u;            /**< 蒙域幂梯子累加器 [nn] */
    mp_ptr bs;           /**< 多 limb 基底缓冲 [nn] */
    mp_ptr b2;           /**< 第三个根或工作区 [nn]，有根时滑窗另用 pp 尾段 */
    mp_ptr pp;           /**< 全域模幂奇次幂表 [pp_cap] */
    mp_size_t dn;        /**< d 的有效 limb 长度 */
    mp_bitcnt_t t;       /**< v2(n-1) */
    mp_bitcnt_t dbits;   /**< d 的有效位数 */
    lmmp_mont_t mc;      /**< 蒙域上下文 */
    ipn_sdiv_t sd;       /**< 1 limb 标量短除上下文 */
    bool mc_ready;       /**< mc 是否已初始化（决定是否需调用 lmmp_mont_free_） */
    mp_byte_t roots;     /**< 依次建立 C、G、D，D 存于 b2 */
    mp_byte_t phase;     /**< G 的方向为 1 或 7 */
    mp_byte_t group;     /**< 0 表示尚未建立根参照 */
} prime_ctx_cachen_t;

/**
 * @brief 素性检验不透明上下文完整定义
 */
struct lmmp_prime_n_ctx_t {
    mp_srcptr np;                        /**< 绑定整数指针；非绑定模式为 NULL */
    mp_size_t nn;                        /**< 绑定整数 limb 长度；非绑定模式为 0 */
    unsigned flags;                      /**< 初始化选项标志位 */

    lmmp_prime_effort_t effort;          /**< 调用者期望的概率性检验强度 */
    lmmp_prime_source_t source;          /**< 输入来源提示 */
    lmmp_prime_lucas_mode_t lucas_mode;  /**< 单项强 Lucas 判据模式 */

    mp_limb_t common_sieved_hint;        /**< 公共试除上界提示（仅跳过试除） */
    mp_limb_t common_sieved_proven;      /**< 公共试除上界契约保证（跨非绑定候选继承） */

    prime_ctx_info_t current;            /**< 当前整数的数学事实与结论 */
    prime_ctx_cachen_t cache;            /**< 可释放的计算缓存 */
};

/**
 * @brief 进入 nn>=3 检验入口：绑定时校验指针与长度，非绑定时按方案 B 重置当前状态
 */
LMMP_IMPL void prime_ctx_enter_n_(lmmp_prime_n_ctx_t* ctx, mp_srcptr np, mp_size_t nn);

/**
 * @brief 记录合数结论（保留已有单项数学性质）
 */
LMMP_IMPL void prime_ctx_record_composite_(lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 记录概率性素数结论和本次追加的短基底、全域随机 MR 轮数
 */
LMMP_IMPL void prime_ctx_record_probable_(lmmp_prime_n_ctx_t* ctx, int r1, int rn);

/**
 * @brief 记录从 prime_short_table[start_pi] 开始至 bound 的试除结果
 */
LMMP_IMPL void prime_ctx_record_sieved_(lmmp_prime_n_ctx_t* ctx, mp_qlimb_t start_pi, mp_qlimb_t bound);

/**
 * @brief 对已进入上下文的多 limb 奇数试除，发现因子时记录合数并返回 true
 */
LMMP_IMPL bool prime_ctx_trial_n_(lmmp_prime_n_ctx_t* ctx, mp_srcptr np, mp_size_t nn);

/**
 * @brief 记录当前整数是否为完全平方数
 */
LMMP_IMPL void prime_ctx_record_square_(lmmp_prime_n_ctx_t* ctx, bool is_sq);

/**
 * @brief 记录 v2(n-1)
 */
LMMP_IMPL void prime_ctx_record_v2_nm1_(lmmp_prime_n_ctx_t* ctx, mp_bitcnt_t v2);

/* 仅供已进入绑定多 limb 上下文的检验路径使用。 */
typedef struct {
    const prime_ctx_sprp1_entry_t* weak;
    const prime_ctx_sprp1_entry_t* other;
} prime_ctx_refine_t;

LMMP_IMPL prime_ctx_sprp1_entry_t prime_ctx_infer_(const prime_ctx_info_t* cur, mp_limb_t base,
                                         prime_ctx_refine_t* pending);
LMMP_IMPL void prime_ctx_refine_(lmmp_prime_n_ctx_t* ctx, const prime_ctx_refine_t* pending,
                       const prime_ctx_sprp1_entry_t* product);
LMMP_IMPL bool prime_ctx_merge_(lmmp_prime_n_ctx_t* ctx, prime_ctx_sprp1_entry_t e);
LMMP_IMPL unsigned prime_ctx_jacobi_(const prime_ctx_info_t* cur, mp_limb_t base);

/**
 * @brief 记录单 limb 基底强测试结果（失败时同步记为合数，不覆盖其余性质）
 */
LMMP_IMPL void prime_ctx_record_sprp_1_(lmmp_prime_n_ctx_t* ctx, mp_limb_t base, bool pass);

/**
 * @brief 记录强 Lucas 标准版与 BFW 加强版结果（传 -1 表示该项本次未确定）
 */
LMMP_IMPL void prime_ctx_record_lucas_(lmmp_prime_n_ctx_t* ctx, int std_ok, int bfw_ok);

/**
 * @brief 计算可以跳过的试除上界，仅用于分派，可能包含未经验证的提示
 */
static inline mp_limb_t prime_ctx_effective_sieved_(const lmmp_prime_n_ctx_t* ctx) {
    if (ctx == NULL) return 0;
    mp_limb_t b = ctx->common_sieved_hint;
    if (ctx->current.sieved_premise > b) b = ctx->current.sieved_premise;
    if (ctx->current.sieved_through > b) b = ctx->current.sieved_through;
    return b;
}

/**
 * @brief 判断当前上下文是否选择 BFW 加强版强 Lucas（NULL 默认返回 false 即标准版）
 */
static inline bool prime_ctx_want_bfw_(const lmmp_prime_n_ctx_t* ctx) {
    return ctx != NULL && ctx->lucas_mode == LMMP_PRIME_LUCAS_BFW;
}

/**
 * @brief 准备 nn>=3 上下文的蒙域、短除与 n-1 分解缓存
 */
LMMP_IMPL void prime_ctx_prepare_n_(lmmp_prime_n_ctx_t* ctx, mp_srcptr np, mp_size_t nn);

/**
 * @brief 确保全域滑窗奇次幂表缓存至少可容纳 ppn 个 limb
 */
LMMP_IMPL mp_ptr prime_ctx_ensure_pp_(lmmp_prime_n_ctx_t* ctx, mp_size_t ppn);

/**
 * @brief 已完成 prime_ctx_enter_n_ 的 1 limb 基底强测试内部入口（供 prove_prime_n_ 复用）
 */
LMMP_IMPL bool lmmp_ipn_sprp_1_entered_(mp_srcptr np, mp_size_t nn, mp_limb_t base, lmmp_prime_n_ctx_t* ctx);

#endif /* __LMMP_PRIME_CTX_N_H__ */
