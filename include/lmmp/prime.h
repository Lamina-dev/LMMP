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

#ifndef LMMP_PRIME_H
#define LMMP_PRIME_H

#include <stdbool.h>

#include "lmmp.h"

#ifdef __cplusplus
extern "C" {
#endif // __cplusplus

/**
 * @brief 素性检验不透明上下文
 * @note 用于概率性与确定性素性检验之间共享数学事实、输入前提与可重算缓存。
 */
typedef struct lmmp_prime_1_ctx_t lmmp_prime_1_ctx_t;
/**
 * @brief 素性检验不透明上下文
 * @note 用于概率性与确定性素性检验之间共享数学事实、输入前提与可重算缓存。
 */
typedef struct lmmp_prime_2_ctx_t lmmp_prime_2_ctx_t;
/**
 * @brief 素性检验不透明上下文
 * @note 用于概率性与确定性素性检验之间共享数学事实、输入前提与可重算缓存。
 */
typedef struct lmmp_prime_n_ctx_t lmmp_prime_n_ctx_t;

/**
 * @brief 综合素性检验与上下文总体结论
 */
typedef enum {
    LMMP_PRIME_UNKNOWN   = -1, /**< 尚未取得结论（仅证明尝试或查询返回；prob_prime 不返回此值） */
    LMMP_PRIME_COMPOSITE =  0, /**< 已确定为合数 */
    LMMP_PRIME_PROVEN    =  1, /**< 已由确定性判据证明为素数 */
    LMMP_PRIME_PROBABLE  =  2  /**< 已满足概率性素性检验要求，极可能为素数 */
} lmmp_prime_result_t;

/**
 * @brief 上下文三态真值查询结果
 */
typedef enum {
    LMMP_PRIME_TRUTH_UNKNOWN = -1, /**< 上下文中尚无该性质的已确认信息 */
    LMMP_PRIME_TRUTH_NO      =  0, /**< 已确认该性质不成立 */
    LMMP_PRIME_TRUTH_YES     =  1  /**< 已确认该性质成立 */
} lmmp_prime_truth_t;

/**
 * @brief 上下文初始化选项标志
 */
typedef enum {
    LMMP_PRIME_CTX_DEFAULT    = 0,      /**< 默认模式：不保留完整证明记录 */
    LMMP_PRIME_CTX_KEEP_PROOF = 1u << 0 /**< 多 limb 预留标志：初始化时指定保留证明记录 */
} lmmp_prime_ctx_flags_t;

/**
 * @brief 概率性检验强度预期（仅表达调用者期望，不构成算法、轮数或误判率契约）
 */
typedef enum {
    LMMP_PRIME_EFFORT_FAST     = 0, /**< 低成本优先：仅跑基 2 与强 Lucas（不可信来源补 1 轮全域随机 MR） */
    LMMP_PRIME_EFFORT_DEFAULT  = 1, /**< 默认均衡：BPSW 叠适度随机 MR 轮以尽早拦截伪素数 */
    LMMP_PRIME_EFFORT_THOROUGH = 2  /**< 充分检验：增加更多随机 MR 轮以进一步排除合数 */
} lmmp_prime_effort_t;

/**
 * @brief 输入来源提示
 */
typedef enum {
    LMMP_PRIME_SOURCE_GENERAL   = 0, /**< 一般来源输入：使用均衡策略（允许 1 limb 与全域混合基底） */
    LMMP_PRIME_SOURCE_UNTRUSTED = 1  /**< 不可信或潜在对抗输入：避免仅依赖窄基底，优先采用全域随机基底 */
} lmmp_prime_source_t;

/**
 * @brief 强 Lucas-Selfridge 单项判据模式
 */
typedef enum {
    LMMP_PRIME_LUCAS_STANDARD = 0, /**< 标准强 Lucas-Selfridge 判据（不含 BFW 附加同余检查） */
    LMMP_PRIME_LUCAS_BFW      = 1  /**< 加强版 Lucas-Selfridge 判据（叠加 BFW vpsp 与 Q-Euler 检查） */
} lmmp_prime_lucas_mode_t;

/** @brief 创建非绑定的 1 limb 上下文。每次检验开始时重置当前整数的事实，flags 取 LMMP_PRIME_CTX_DEFAULT。 */
LMMP_API lmmp_prime_1_ctx_t* lmmp_prime_1_ctx_init_(unsigned flags);

/** @brief 按值绑定 n。后续检验须传入相同整数，flags 取 LMMP_PRIME_CTX_DEFAULT。 */
LMMP_API lmmp_prime_1_ctx_t* lmmp_prime_1_ctx_init_bind_(mp_limb_t n, unsigned flags);

/**
 * @brief 重置当前整数状态与计算缓存值，保留配置、共同前提与绑定关系
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 */
LMMP_API void lmmp_prime_1_ctx_reset_(lmmp_prime_1_ctx_t* ctx);

/**
 * @brief 使内嵌的蒙域与指数分解缓存失效
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @note 不影响已有数学事实、素性结论
 */
LMMP_API void lmmp_prime_1_ctx_clear_cache_(lmmp_prime_1_ctx_t* ctx);

/**
 * @brief 销毁素性检验上下文并释放其持有的全部内存
 * @param ctx 素性检验上下文，可以为 NULL
 */
LMMP_API void lmmp_prime_1_ctx_free_(lmmp_prime_1_ctx_t* ctx);

/**
 * @brief 设置强 Lucas 单项判据模式
 * @param ctx 素性检验上下文
 * @param mode 标准版或 BFW 加强版
 * @warning ctx!=NULL
 */
LMMP_API void lmmp_prime_1_ctx_set_lucas_mode_(lmmp_prime_1_ctx_t* ctx, lmmp_prime_lucas_mode_t mode);

/**
 * @brief 设置外部试除上界提示
 * @param ctx 素性检验上下文
 * @param bound 提示已排除不超过 bound 的素因子（传 LIMB_MAX 表示跳过全部小素数试除）
 * @warning ctx!=NULL
 * @note 仅作跳过重复试除的优化提示，不计入已证最小素因子下界
 */
LMMP_API void lmmp_prime_1_ctx_set_sieved_hint_(lmmp_prime_1_ctx_t* ctx, mp_limb_t bound);

/**
 * @brief 设置调用者按契约保证的试除上界前提
 * @param ctx 素性检验上下文
 * @param bound 调用者保证输入不含不超过 bound 的素因子
 * @warning ctx!=NULL
 * @note 与库内实测上界分开记录，同时更新最小素因子下界查询结果
 */
LMMP_API void lmmp_prime_1_ctx_set_sieved_proven_(lmmp_prime_1_ctx_t* ctx, mp_limb_t bound);

/**
 * @brief 查询当前上下文已取得的总体素性结论
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return LMMP_PRIME_UNKNOWN / LMMP_PRIME_COMPOSITE / LMMP_PRIME_PROVEN / LMMP_PRIME_PROBABLE
 */
LMMP_API int lmmp_prime_1_ctx_result_(const lmmp_prime_1_ctx_t* ctx);

/**
 * @brief 查询库内部实际验证过的试除上界
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @note 只计从 3 开始连续验证的奇素数，外部提示与调用者保证的部分均不计入
 * @return 已实测排除了所有不超过该值的奇素数因子；未知返回 0
 */
LMMP_API mp_limb_t lmmp_prime_1_ctx_sieved_verified_(const lmmp_prime_1_ctx_t* ctx);

/**
 * @brief 查询调用者保证的试除上界前提
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return 调用者保证不含不超过该值的素因子；未设置返回 0
 */
LMMP_API mp_limb_t lmmp_prime_1_ctx_sieved_premise_(const lmmp_prime_1_ctx_t* ctx);

/**
 * @brief 查询当前已知的最小素因子下界
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @note 调用者保证的前提可与库内实测区间连续合并，单独的试除提示不能提高下界
 * @return 返回下界 B，表示已确认或按契约保证无不超过 B 的素因子
 */
LMMP_API mp_limb_t lmmp_prime_1_ctx_min_factor_bound_(const lmmp_prime_1_ctx_t* ctx);

/**
 * @brief 查询是否已知当前整数为完全平方数（只读，不触发计算）
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return LMMP_PRIME_TRUTH_UNKNOWN / LMMP_PRIME_TRUTH_NO / LMMP_PRIME_TRUTH_YES
 */
LMMP_API int lmmp_prime_1_ctx_query_square_(const lmmp_prime_1_ctx_t* ctx);

/**
 * @brief 只读查询指定单 limb 基底的强可能素数测试结果
 * @param ctx 素性检验上下文
 * @param base 查询的基底
 * @warning ctx!=NULL, base>=2
 * @return LMMP_PRIME_TRUTH_UNKNOWN / LMMP_PRIME_TRUTH_NO / LMMP_PRIME_TRUTH_YES
 */
LMMP_API int lmmp_prime_1_ctx_query_sprp_1_(const lmmp_prime_1_ctx_t* ctx, mp_limb_t base);

/**
 * @brief 查询标准强 Lucas-Selfridge 测试结果（只读，不触发计算）
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return LMMP_PRIME_TRUTH_UNKNOWN / LMMP_PRIME_TRUTH_NO / LMMP_PRIME_TRUTH_YES
 */
LMMP_API int lmmp_prime_1_ctx_query_strong_lucas_(const lmmp_prime_1_ctx_t* ctx);

/**
 * @brief 查询加强版 Lucas-Selfridge 测试结果（只读，不触发计算）
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @note 仅查询单项判据使用的 Selfridge 方法 A 参数，2 limb 概率入口在 D=5 时使用的 A* 参数另计
 * @return LMMP_PRIME_TRUTH_UNKNOWN / LMMP_PRIME_TRUTH_NO / LMMP_PRIME_TRUTH_YES
 */
LMMP_API int lmmp_prime_1_ctx_query_bfw_lucas_(const lmmp_prime_1_ctx_t* ctx);

/**
 * @brief 查询已知的 n-1 的 2 进赋值 v2(n-1)（只读，不触发计算）
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return 未知返回 -1，否则返回非负整数 v2(n-1)
 */
LMMP_API mp_ssize_t lmmp_prime_1_ctx_v2_nm1_(const lmmp_prime_1_ctx_t* ctx);


/** @brief 创建非绑定的 2 limb 上下文。每次检验开始时重置当前整数的事实，flags 取 LMMP_PRIME_CTX_DEFAULT。 */
LMMP_API lmmp_prime_2_ctx_t* lmmp_prime_2_ctx_init_(unsigned flags);

/** @brief 按值绑定 [lo,hi]，要求 hi > 0。后续检验须传入相同整数，flags 取 LMMP_PRIME_CTX_DEFAULT。 */
LMMP_API lmmp_prime_2_ctx_t* lmmp_prime_2_ctx_init_bind_(mp_limb_t lo, mp_limb_t hi, unsigned flags);

/**
 * @brief 重置当前整数状态与计算缓存值，保留配置、共同前提与绑定关系
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 */
LMMP_API void lmmp_prime_2_ctx_reset_(lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 使内嵌的蒙域与指数分解缓存失效
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @note 不影响已有数学事实、素性结论
 */
LMMP_API void lmmp_prime_2_ctx_clear_cache_(lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 销毁素性检验上下文并释放其持有的全部内存
 * @param ctx 素性检验上下文，可以为 NULL
 */
LMMP_API void lmmp_prime_2_ctx_free_(lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 设置强 Lucas 单项判据模式
 * @param ctx 素性检验上下文
 * @param mode 标准版或 BFW 加强版
 * @warning ctx!=NULL
 */
LMMP_API void lmmp_prime_2_ctx_set_lucas_mode_(lmmp_prime_2_ctx_t* ctx, lmmp_prime_lucas_mode_t mode);

/**
 * @brief 设置外部试除上界提示
 * @param ctx 素性检验上下文
 * @param bound 提示已排除不超过 bound 的素因子（传 LIMB_MAX 表示跳过全部小素数试除）
 * @warning ctx!=NULL
 * @note 仅作跳过重复试除的优化提示，不计入已证最小素因子下界
 */
LMMP_API void lmmp_prime_2_ctx_set_sieved_hint_(lmmp_prime_2_ctx_t* ctx, mp_limb_t bound);

/**
 * @brief 设置调用者按契约保证的试除上界前提
 * @param ctx 素性检验上下文
 * @param bound 调用者保证输入不含不超过 bound 的素因子
 * @warning ctx!=NULL
 * @note 与库内实测上界分开记录，同时更新最小素因子下界查询结果
 */
LMMP_API void lmmp_prime_2_ctx_set_sieved_proven_(lmmp_prime_2_ctx_t* ctx, mp_limb_t bound);

/**
 * @brief 查询当前上下文已取得的总体素性结论
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return LMMP_PRIME_UNKNOWN / LMMP_PRIME_COMPOSITE / LMMP_PRIME_PROVEN / LMMP_PRIME_PROBABLE
 */
LMMP_API int lmmp_prime_2_ctx_result_(const lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 查询库内部实际验证过的试除上界
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @note 只计从 3 开始连续验证的奇素数，外部提示与调用者保证的部分均不计入
 * @return 已实测排除了所有不超过该值的奇素数因子；未知返回 0
 */
LMMP_API mp_limb_t lmmp_prime_2_ctx_sieved_verified_(const lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 查询调用者保证的试除上界前提
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return 调用者保证不含不超过该值的素因子；未设置返回 0
 */
LMMP_API mp_limb_t lmmp_prime_2_ctx_sieved_premise_(const lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 查询当前已知的最小素因子下界
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @note 调用者保证的前提可与库内实测区间连续合并，单独的试除提示不能提高下界
 * @return 返回下界 B，表示已确认或按契约保证无不超过 B 的素因子
 */
LMMP_API mp_limb_t lmmp_prime_2_ctx_min_factor_bound_(const lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 查询是否已知当前整数为完全平方数（只读，不触发计算）
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return LMMP_PRIME_TRUTH_UNKNOWN / LMMP_PRIME_TRUTH_NO / LMMP_PRIME_TRUTH_YES
 */
LMMP_API int lmmp_prime_2_ctx_query_square_(const lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 只读查询指定单 limb 基底的强可能素数测试结果
 * @param ctx 素性检验上下文
 * @param base 查询的基底
 * @warning ctx!=NULL, base>=2
 * @return LMMP_PRIME_TRUTH_UNKNOWN / LMMP_PRIME_TRUTH_NO / LMMP_PRIME_TRUTH_YES
 */
LMMP_API int lmmp_prime_2_ctx_query_sprp_1_(const lmmp_prime_2_ctx_t* ctx, mp_limb_t base);

/**
 * @brief 查询标准强 Lucas-Selfridge 测试结果（只读，不触发计算）
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return LMMP_PRIME_TRUTH_UNKNOWN / LMMP_PRIME_TRUTH_NO / LMMP_PRIME_TRUTH_YES
 */
LMMP_API int lmmp_prime_2_ctx_query_strong_lucas_(const lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 查询加强版 Lucas-Selfridge 测试结果（只读，不触发计算）
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @note 仅查询单项判据使用的 Selfridge 方法 A 参数，2 limb 概率入口在 D=5 时使用的 A* 参数另计
 * @return LMMP_PRIME_TRUTH_UNKNOWN / LMMP_PRIME_TRUTH_NO / LMMP_PRIME_TRUTH_YES
 */
LMMP_API int lmmp_prime_2_ctx_query_bfw_lucas_(const lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 查询已知的 n-1 的 2 进赋值 v2(n-1)（只读，不触发计算）
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return 未知返回 -1，否则返回非负整数 v2(n-1)
 */
LMMP_API mp_ssize_t lmmp_prime_2_ctx_v2_nm1_(const lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 创建素性检验上下文
 * @param np 绑定整数指针（非绑定模式传 NULL）
 * @param nn 绑定整数的 limb 长度（非绑定模式传 0）
 * @param flags 初始化选项（LMMP_PRIME_CTX_DEFAULT 或 LMMP_PRIME_CTX_KEEP_PROOF）
 * @warning 非绑定时须 np==NULL 且 nn==0；绑定时须 np!=NULL 且 nn>=3，且 np[nn-1]>0；
 *          绑定期间调用者须保证 [np,nn] 内存有效且内容不变
 * @return 新建的上下文指针
 */
LMMP_API lmmp_prime_n_ctx_t* lmmp_prime_n_ctx_init_(mp_srcptr np, mp_size_t nn, unsigned flags);

/**
 * @brief 重置当前整数状态与计算缓存值，保留配置、共同前提、绑定关系与已分配缓冲容量
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 */
LMMP_API void lmmp_prime_n_ctx_reset_(lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 释放可重算的计算缓存与临时工作缓冲
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @note 不影响已有数学事实、素性结论及已保留的证明记录
 */
LMMP_API void lmmp_prime_n_ctx_clear_cache_(lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 销毁素性检验上下文并释放其持有的全部内存
 * @param ctx 素性检验上下文，可以为 NULL
 */
LMMP_API void lmmp_prime_n_ctx_free_(lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 设置概率性检验强度预期
 * @param ctx 素性检验上下文
 * @param effort 期望档位
 * @warning ctx!=NULL
 */
LMMP_API void lmmp_prime_n_ctx_set_effort_(lmmp_prime_n_ctx_t* ctx, lmmp_prime_effort_t effort);

/**
 * @brief 设置输入来源提示
 * @param ctx 素性检验上下文
 * @param source 输入来源类型
 * @warning ctx!=NULL
 */
LMMP_API void lmmp_prime_n_ctx_set_source_(lmmp_prime_n_ctx_t* ctx, lmmp_prime_source_t source);

/**
 * @brief 设置强 Lucas 单项判据模式
 * @param ctx 素性检验上下文
 * @param mode 标准版或 BFW 加强版
 * @warning ctx!=NULL
 */
LMMP_API void lmmp_prime_n_ctx_set_lucas_mode_(lmmp_prime_n_ctx_t* ctx, lmmp_prime_lucas_mode_t mode);

/**
 * @brief 设置外部试除上界提示
 * @param ctx 素性检验上下文
 * @param bound 提示已排除不超过 bound 的素因子（传 LIMB_MAX 表示跳过全部小素数试除）
 * @warning ctx!=NULL
 * @note 仅作跳过重复试除的优化提示，不计入已证最小素因子下界
 */
LMMP_API void lmmp_prime_n_ctx_set_sieved_hint_(lmmp_prime_n_ctx_t* ctx, mp_limb_t bound);

/**
 * @brief 设置调用者按契约保证的试除上界前提
 * @param ctx 素性检验上下文
 * @param bound 调用者保证输入不含不超过 bound 的素因子
 * @warning ctx!=NULL
 * @note 与库内实测上界分开记录，同时更新最小素因子下界查询结果
 */
LMMP_API void lmmp_prime_n_ctx_set_sieved_proven_(lmmp_prime_n_ctx_t* ctx, mp_limb_t bound);

/**
 * @brief 登记调用者保证的 gcd(base,n)=1 前提，清缓存保留，reset 清除
 * @param ctx 绑定奇数 n 的上下文，模数至少 3 limb
 * @param base 单 limb 正基底，base>=2
 * @warning ctx!=NULL，调用者保证前提成立。库不重新验证，错误前提可导致判素错误。
 * @return 成功返回 true，无可用槽位时返回 false 且不修改上下文
 */
LMMP_API bool lmmp_prime_n_ctx_assume_coprime_1_(lmmp_prime_n_ctx_t* ctx, mp_limb_t base);

/**
 * @brief 登记调用者保证的 Jacobi 符号 (base/n)，清缓存保留，reset 清除
 * @param ctx 绑定奇数 n 的上下文，模数至少 3 limb
 * @param base 单 limb 正基底，base>=2
 * @param j 符号，取 -1、0 或 1
 * @warning ctx!=NULL，调用者保证符号正确。库不重新验证，错误前提可导致判素错误。
 * @return 成功返回 true，无可用槽位时返回 false 且不修改上下文
 */
LMMP_API bool lmmp_prime_n_ctx_assume_jacobi_1_(lmmp_prime_n_ctx_t* ctx, mp_limb_t base, int j);

/**
 * @brief 查询本次是否接收过上述基底前提，不含共同试除前提
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return 是否登记过基底前提，不追踪各项结论的依赖
 */
LMMP_API bool lmmp_prime_n_ctx_has_external_facts_(const lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 查询当前上下文已取得的总体素性结论
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return LMMP_PRIME_UNKNOWN / LMMP_PRIME_COMPOSITE / LMMP_PRIME_PROVEN / LMMP_PRIME_PROBABLE
 */
LMMP_API int lmmp_prime_n_ctx_result_(const lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 查询库内部实际验证过的试除上界
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @note 只计从 3 开始连续验证的奇素数，外部提示与调用者保证的部分均不计入
 * @return 已实测排除了所有不超过该值的奇素数因子；未知返回 0
 */
LMMP_API mp_limb_t lmmp_prime_n_ctx_sieved_verified_(const lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 查询调用者保证的试除上界前提
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return 调用者保证不含不超过该值的素因子；未设置返回 0
 */
LMMP_API mp_limb_t lmmp_prime_n_ctx_sieved_premise_(const lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 查询当前已知的最小素因子下界
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @note 调用者保证的前提可与库内实测区间连续合并，单独的试除提示不能提高下界
 * @return 返回下界 B，表示已确认或按契约保证无不超过 B 的素因子
 */
LMMP_API mp_limb_t lmmp_prime_n_ctx_min_factor_bound_(const lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 查询是否已知当前整数为完全平方数（只读，不触发计算）
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return LMMP_PRIME_TRUTH_UNKNOWN / LMMP_PRIME_TRUTH_NO / LMMP_PRIME_TRUTH_YES
 */
LMMP_API int lmmp_prime_n_ctx_query_square_(const lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 只读查询指定单 limb 基底的强可能素数测试结果
 * @note 可由已有事实有限推导，不写回、不分配工作区、不执行新的大整数模幂。
 *       纯推导项可能在表满时被替换，查询可退回 UNKNOWN。
 * @param ctx 素性检验上下文
 * @param base 查询的基底
 * @warning ctx!=NULL, base>=2
 * @return LMMP_PRIME_TRUTH_UNKNOWN / LMMP_PRIME_TRUTH_NO / LMMP_PRIME_TRUTH_YES
 */
LMMP_API int lmmp_prime_n_ctx_query_sprp_1_(const lmmp_prime_n_ctx_t* ctx, mp_limb_t base);

/**
 * @brief 查询标准强 Lucas-Selfridge 测试结果（只读，不触发计算）
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return LMMP_PRIME_TRUTH_UNKNOWN / LMMP_PRIME_TRUTH_NO / LMMP_PRIME_TRUTH_YES
 */
LMMP_API int lmmp_prime_n_ctx_query_strong_lucas_(const lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 查询加强版 Lucas-Selfridge 测试结果（只读，不触发计算）
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @note 仅查询单项判据使用的 Selfridge 方法 A 参数，2 limb 概率入口在 D=5 时使用的 A* 参数另计
 * @return LMMP_PRIME_TRUTH_UNKNOWN / LMMP_PRIME_TRUTH_NO / LMMP_PRIME_TRUTH_YES
 */
LMMP_API int lmmp_prime_n_ctx_query_bfw_lucas_(const lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 查询已知的 n-1 的 2 进赋值 v2(n-1)（只读，不触发计算）
 * @param ctx 素性检验上下文
 * @warning ctx!=NULL
 * @return 未知返回 -1，否则返回非负整数 v2(n-1)
 */
LMMP_API mp_ssize_t lmmp_prime_n_ctx_v2_nm1_(const lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 大于 n 的下一个素数
 * @param n 起始点（不含）
 * @warning 如果 n 大于等于 mp_limb_t 可表示最大的质数，则返回 LIMB_MAX
 * @return 大于n的下一个素数
 */
LMMP_API mp_limb_t lmmp_next_prime_ulong_(mp_limb_t n);

/**
 * @brief 小于等于 n 的上一个素数
 * @param n 起始点（含）
 * @warning 如果 n 小于2，则返回 0
 * @return 小于等于n的上一个素数，如果n恰好为素数，则返回 n
 */
LMMP_API mp_limb_t lmmp_prev_prime_ulong_(mp_limb_t n);

/**
 * @brief 判断 32 位素数
 * @param n 待判断的数
 * @return 若 n 为素数，返回 true，否则返回 false
 */
LMMP_API bool lmmp_is_prime_uint_(mp_hlimb_t n);

/**
 * @brief 判断 32 位素数（支持上下文与试除提示）
 * @param n 待判断的数
 * @param ctx 素性检验上下文，可以为 NULL
 * @return 若 n 为素数，返回 true，否则返回 false
 */
LMMP_API bool lmmp_is_prime_uint_ctx_(mp_hlimb_t n, lmmp_prime_1_ctx_t* ctx);

/**
 * @brief 判断 64 位素数
 * @param n 待判断的数
 * @return 若 n 为素数，返回 true，否则返回 false
 */
LMMP_API bool lmmp_is_prime_ulong_(mp_limb_t n);

/**
 * @brief 判断 64 位素数（支持上下文与试除提示）
 * @param n 待判断的数
 * @param ctx 素性检验上下文，可以为 NULL
 * @return 若 n 为素数，返回 true，否则返回 false
 */
LMMP_API bool lmmp_is_prime_ulong_ctx_(mp_limb_t n, lmmp_prime_1_ctx_t* ctx);

/**
 * @brief 判断 128 位素数（强 BPSW 概率测试）
 * @param lo 待判断数的低 64 位
 * @param hi 待判断数的高 64 位
 * @param ctx 素性检验上下文，可以为 NULL
 * @warning hi>0
 * @return 0 = 合数；1 = 素数；2 = 极大概率为素数
 */
LMMP_API int lmmp_prob_prime_2_(mp_limb_t lo, mp_limb_t hi, lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 判断 128 位素数（分派 SW、相邻 n-1 平方根界缩减、伪平方与 GRH-MR）
 * @param lo 待判断数的低 64 位
 * @param hi 待判断数的高 64 位
 * @param ctx 素性检验上下文，可以为 NULL
 * @warning hi>0, lo%2==1
 * @note 不进行对 n 的小素数试除，要求输入为奇数
 * @return 若 n 为素数，返回 true，否则返回 false
 */
LMMP_API bool lmmp_is_prime_2_(mp_limb_t lo, mp_limb_t hi, lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 大整数概率性素性检验（大于 128 位）
 * @param np 待测数指针（nn 个limb）
 * @param nn 待测数的 limb 长度
 * @param ctx 素性检验上下文，可以为 NULL
 * @warning np!=NULL, nn>2, np[nn-1]>0
 * @return 0 = 合数；1 = 素数；2 = 极大概率为素数
 */
LMMP_API int lmmp_prob_prime_n_(mp_srcptr np, mp_size_t nn, lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 大整数确定性素性证明尝试（大于 128 位）
 * @param np 待测数指针（nn 个limb）
 * @param nn 待测数的 limb 长度
 * @param ctx 素性检验上下文，可以为 NULL
 * @warning np!=NULL, nn>2, np[nn-1]>0
 * @note 当前版本对未完成证明的大整数返回 LMMP_PRIME_UNKNOWN，且不覆盖 ctx 内已有概率性结论
 * @return -1 = 未得结论；0 = 合数；1 = 已证明素数
 */
LMMP_API int lmmp_prove_prime_n_(mp_srcptr np, mp_size_t nn, lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 统一概率性素性检验入口（覆盖全部位宽 nn >= 1）
 * @param np 待测数指针（nn 个limb）
 * @param nn 待测数的 limb 长度
 * @warning np!=NULL, nn>0，且 nn>1 时 np[nn-1]>0
 * @return 0 = 合数；1 = 素数；2 = 极大概率为素数
 */
LMMP_API int lmmp_prob_prime_(mp_srcptr np, mp_size_t nn);

/**
 * @brief 统一素性证明入口（覆盖全部位宽 nn >= 1）
 * @param np 待测数指针（nn 个limb）
 * @param nn 待测数的 limb 长度
 * @warning np!=NULL, nn>0，且 nn>1 时 np[nn-1]>0
 * @return -1 = 未得结论；0 = 合数；1 = 已证明素数
 */
LMMP_API int lmmp_prove_prime_(mp_srcptr np, mp_size_t nn);

/**
 * @brief Proth 数 k*2^n+1 的确定性素性判定（普罗斯定理）
 * @param k 系数
 * @param n 指数（2 的幂次，bit 数）
 * @warning k>0, k%2==1, n>0
 * @return 0 = 合数；1 = 素数（确定性判据）；-1 = （极低概率）未搜到有效见证，无法判定
 */
LMMP_API int lmmp_is_proth_prime_(mp_hlimb_t k, mp_bitcnt_t n);

/**
 * @brief Proth 数 k*2^n+1 的确定性素性判定（普罗斯定理）
 * @param k 系数
 * @param n 指数（2 的幂次，bit 数）
 * @param ctx 素性检验上下文，可以为 NULL
 * @warning k>0, k%2==1, n>0，实际整数须恰为 2 limb，绑定时须与绑定值相等
 * @return 0 = 合数；1 = 素数（确定性判据）；-1 = （极低概率）未搜到有效见证，无法判定
 */
LMMP_API int lmmp_is_proth_prime_2_ctx_(mp_hlimb_t k, mp_bitcnt_t n, lmmp_prime_2_ctx_t* ctx);

/**
 * @brief Proth 数 k*2^n+1 的确定性素性判定（普罗斯定理）
 * @param k 系数
 * @param n 指数（2 的幂次，bit 数）
 * @param ctx 素性检验上下文，可以为 NULL
 * @warning k>0, k%2==1, n>0，实际整数须至少 3 limb，绑定时须与绑定值相等
 * @return 0 = 合数；1 = 素数（确定性判据）；-1 = （极低概率）未搜到有效见证，无法判定
 */
LMMP_API int lmmp_is_proth_prime_n_ctx_(mp_hlimb_t k, mp_bitcnt_t n, lmmp_prime_n_ctx_t* ctx);

/**
 * @brief Riesel 数 k*2^n-1 的确定性素性判定（Atnashev 2023 Lucas V 判据）
 * @param k 系数
 * @param n 指数（2 的幂次，bit 数）
 * @warning k>0, k%2==1, n>0
 * @return 0 = 合数；1 = 素数（确定性判据）；-1 = （极低概率）未搜到有效见证，无法判定
 */
LMMP_API int lmmp_is_riesel_prime_(mp_hlimb_t k, mp_bitcnt_t n);

/**
 * @brief Riesel 数 k*2^n-1 的确定性素性判定（Atnashev 2023 Lucas V 判据）
 * @param k 系数
 * @param n 指数（2 的幂次，bit 数）
 * @param ctx 素性检验上下文，可以为 NULL
 * @warning k>0, k%2==1, n>0，实际整数须恰为 2 limb，绑定时须与绑定值相等
 * @return 0 = 合数；1 = 素数（确定性判据）；-1 = （极低概率）未搜到有效见证，无法判定
 */
LMMP_API int lmmp_is_riesel_prime_2_ctx_(mp_hlimb_t k, mp_bitcnt_t n, lmmp_prime_2_ctx_t* ctx);

/**
 * @brief Riesel 数 k*2^n-1 的确定性素性判定（Atnashev 2023 Lucas V 判据）
 * @param k 系数
 * @param n 指数（2 的幂次，bit 数）
 * @param ctx 素性检验上下文，可以为 NULL
 * @warning k>0, k%2==1, n>0，实际整数须至少 3 limb，绑定时须与绑定值相等
 * @return 0 = 合数；1 = 素数（确定性判据）；-1 = （极低概率）未搜到有效见证，无法判定
 */
LMMP_API int lmmp_is_riesel_prime_n_ctx_(mp_hlimb_t k, mp_bitcnt_t n, lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 单 limb 整数的指定单 limb 基底强可能素数测试（Miller-Rabin）
 * @param n 待测奇数
 * @param base 指定基底
 * @param ctx 素性检验上下文，可以为 NULL
 * @warning n>2, n%2==1, 2<=base<=n-2
 * @return 通过该基底强测试返回 true，否则返回 false
 */
LMMP_API bool lmmp_sprp_test_ulong_(mp_limb_t n, mp_limb_t base, lmmp_prime_1_ctx_t* ctx);

/**
 * @brief 单 limb 整数的强 Lucas-Selfridge 单项测试
 * @param n 待测奇数
 * @param ctx 素性检验上下文，可以为 NULL（默认标准强 Lucas；可通过 ctx 切换 BFW 加强版）
 * @warning n>2, n%2==1
 * @return 通过返回 true，拒绝返回 false
 */
LMMP_API bool lmmp_strong_lucas_test_ulong_(mp_limb_t n, lmmp_prime_1_ctx_t* ctx);

/**
 * @brief 2 limb 整数的指定单 limb 基底强可能素数测试（Miller-Rabin）
 * @param lo 待测奇数低 64 位
 * @param hi 待测奇数高 64 位
 * @param base 指定单 limb 基底
 * @param ctx 素性检验上下文，可以为 NULL
 * @warning hi>0, lo%2==1, base>=2
 * @return 通过该基底强测试返回 true，否则返回 false
 */
LMMP_API bool lmmp_sprp_test_2_1_(mp_limb_t lo, mp_limb_t hi, mp_limb_t base, lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 2 limb 整数的指定双 limb 基底强可能素数测试（Miller-Rabin）
 * @param lo 待测奇数低 64 位
 * @param hi 待测奇数高 64 位
 * @param blo 指定基底低 64 位
 * @param bhi 指定基底高 64 位
 * @param ctx 素性检验上下文，可以为 NULL
 * @warning hi>0, lo%2==1, 2 <= [blo|bhi] <= [lo|hi]-2
 * @return 通过该基底强测试返回 true，否则返回 false
 */
LMMP_API bool lmmp_sprp_test_2_(mp_limb_t lo, mp_limb_t hi, mp_limb_t blo, mp_limb_t bhi, lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 2 limb 整数的强 Lucas-Selfridge 单项测试
 * @param lo 待测奇数低 64 位
 * @param hi 待测奇数高 64 位
 * @param ctx 素性检验上下文，可以为 NULL（默认标准强 Lucas；可通过 ctx 切换 BFW 加强版）
 * @warning hi>0, lo%2==1
 * @return 通过返回 true，拒绝返回 false
 */
LMMP_API bool lmmp_strong_lucas_test_2_(mp_limb_t lo, mp_limb_t hi, lmmp_prime_2_ctx_t* ctx);

/**
 * @brief 大整数（nn >= 3）的指定单 limb 基底强可能素数测试（Miller-Rabin）
 * @param np 待测奇数指针（nn 个limb）
 * @param nn 待测数的 limb 长度
 * @param base 指定单 limb 基底
 * @param ctx 素性检验上下文，可以为 NULL
 * @warning np!=NULL, nn>2, np[nn-1]>0, np[0]%2==1, base>=2
 * @return 通过该基底强测试返回 true，否则返回 false
 */
LMMP_API bool lmmp_sprp_test_n_1_(mp_srcptr np, mp_size_t nn, mp_limb_t base, lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 大整数（nn >= 3）的指定多 limb 基底强可能素数测试（Miller-Rabin）
 * @param np 待测奇数指针（nn 个limb）
 * @param nn 待测数的 limb 长度
 * @param base 指定基底指针（bn 个limb）
 * @param bn 基底的 limb 长度
 * @param ctx 素性检验上下文，可以为 NULL
 * @warning np!=NULL, nn>2, np[nn-1]>0, np[0]%2==1, base!=NULL, bn>0, (bn==1 || base[bn-1]>0), 2 <= [base,bn] <= [np,nn]-2
 * @return 通过该基底强测试返回 true，否则返回 false
 */
LMMP_API bool lmmp_sprp_test_n_(mp_srcptr np, mp_size_t nn, mp_srcptr base, mp_size_t bn, lmmp_prime_n_ctx_t* ctx);

/**
 * @brief 大整数（nn >= 3）的强 Lucas-Selfridge 单项测试
 * @param np 待测奇数指针（nn 个limb）
 * @param nn 待测数的 limb 长度
 * @param ctx 素性检验上下文，可以为 NULL（默认标准强 Lucas；可通过 ctx 切换 BFW 加强版）
 * @warning np!=NULL, nn>2, np[nn-1]>0, np[0]%2==1
 * @return 通过返回 true，拒绝返回 false
 */
LMMP_API bool lmmp_strong_lucas_test_n_(mp_srcptr np, mp_size_t nn, lmmp_prime_n_ctx_t* ctx);

#ifdef __cplusplus
}
#endif // __cplusplus

#endif // LMMP_PRIME_H
