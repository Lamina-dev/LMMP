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

#ifndef __LMMP_TRIALDIV_H__
#define __LMMP_TRIALDIV_H__

#include "lmmp/numth.h"
#include "lmmp/lmmpn.h"


/**
 * @brief 区间试除法：判定 [np,nn] 是否存在 prime_short_table[start_pi ..] 中 <= N 档位的奇素数因子
 * @param np 被除数（长度为 nn 个limb）
 * @param nn 被除数的 limb 长度
 * @param start_pi 起始素数下标（>=1，跳过已试除的素数前缀，素数2即下标0）
 * @param N 试除上界提示
 * @warning np!=NULL, nn>0, start_pi>=1
 * @note 同 lmmp_trialdiv_，跳过末尾下标 <= start_pi 的整块；边界块从 max(b->p0, start_pi)
 *       开始检查。若 start_pi >= lmmp_prime_cnt16_(N)（待测区间为空），直接返回 false
 * @return 存在整除素数则返回 true，否则返回 false
 */
bool lmmp_trialdiv_range_(mp_srcptr np, mp_size_t nn, mp_qlimb_t start_pi, mp_qlimb_t N);

/**
 * @brief 试除法：判定 [np,nn] 是否存在小奇素数因子
 * @param np 被除数（长度为 nn 个limb）
 * @param nn 被除数的 limb 长度
 * @param N 试除上界提示
 * @warning np!=NULL, nn>0
 * @note 试除素数自 3 起（因子 2 由调用方自理）；N 仅为上界提示——实际试除
 *       范围为所有含 <=N 素数的块之并（块粒度向上取整，可能试除 N 之后的
 *       素数）
 * @return 存在能整除 [np,nn] 的试除素数则返回true，否则返回false
 */
static inline bool lmmp_trialdiv_(mp_srcptr np, mp_size_t nn, mp_qlimb_t N) {
    return lmmp_trialdiv_range_(np, nn, 1, N);
}

/**
 * @brief 双 limb 试除法：判定 [lo|hi] 是否存在 prime_short_table[start_pi ..] 中 <= N 档位的奇素数因子
 * @param lo 被除数低 64 位
 * @param hi 被除数高 64 位
 * @param start_pi 起始素数下标（>=1，跳过已试除的素数前缀，素数2即下标0）
 * @param N 试除上界提示
 * @warning hi>0, start_pi>=1
 * @note 复用全局试除块表，按块用 mont1_redc 两次约减至 64 位后做无分支 GM 判定；
 *       同 lmmp_trialdiv_，实际覆盖范围为所有含 <=N 素数的完整块之并；
 *       要求 start_pi 对应的素数不超过 N，若 start_pi >= lmmp_prime_cnt16_(N)
 *       （待测区间为空），则直接返回 false
 * @return 存在整除素数则返回 true，否则返回 false
 */
bool lmmp_trialdiv_2_range_(mp_limb_t lo, mp_limb_t hi, mp_qlimb_t start_pi, mp_qlimb_t N);

/**
 * @brief 双 limb 小素因子提取：从 [q,2] 中除尽所有 <= N 完整块内的奇素数，并累乘至 [F,2]
 * @param q 待分解奇余因子（2 limb，就地写回剩余余因子 [q,2]）
 * @param F 已提取因子积（2 limb，就地更新 [F,2]，调用方须预先初始化如 2^t）
 * @param N 试除上界提示（实际覆盖所有含 <=N 素数的完整块之并）
 * @warning q!=NULL, F!=NULL, (q[0] | q[1]) != 0, (q[0] & 1) == 1
 * @note 复用全局素数块积表与 64 位 GM 表，块内用 mont1_redc 过滤并用两步 64 位 Hensel
 *       精确除法除尽素数幂；一旦 F >= q 即提前结束。
 */
void lmmp_trialdiv_2_extract_(mp_ptr q, mp_ptr F, mp_qlimb_t N);

/**
 * @brief Proth/Riesel 专用试除法：利用 B^w mod t 判定 k*2^n + sign 是否存在 <= N 档位的奇素数因子
 * @param k 奇数系数（> 0，通常 < 2^32）
 * @param n 指数（2 的幂次，> 0）
 * @param sign 符号（+1 表 k*2^n+1，-1 表 k*2^n-1）
 * @param N 试除上界提示
 * @warning k>0, n>0, sign==1 || sign==-1
 * @note 不必先装配 [np, nn] 数组；复用全局试除块表与 GM64 表，块内按 B^w mod t 算余
 * @return 存在整除素数则返回 true，否则返回 false
 */
bool lmmp_trialdiv_k2n_pm1_(mp_limb_t k, mp_bitcnt_t n, int sign, mp_qlimb_t N);

/**
 * @brief 释放全局试除块表
 */
void lmmp_trialdiv_table_free_(void);

/**
 * @brief 64 位 Granlund-Montgomery 试除表项（单素数无分支整除判据）
 */
typedef struct trialdiv_gm64 {
    mp_limb_t inv;    // p^(-1) mod 2^64
    mp_limb_t bound;  // floor((2^64 - 1) / p)
} trialdiv_gm64;

/**
 * @brief 获取至少覆盖前 cnt 个素数的 64 位 GM 试除表
 * @param cnt 目标素数计数（含素数 2，下标 [1, cnt) 保证已就绪）
 * @return 指向共享只读缓冲区的指针（与 prime_short_table 同下标）
 * @note 若表未覆盖至当前输入，则会自动扩容。
 */
const trialdiv_gm64* lmmp_trialdiv_gm64_get_(mp_qlimb_t cnt);

/**
 * @brief 释放全局 64 位 GM 试除表
 */
void lmmp_trialdiv_gm64_free_(void);

/**
 * @brief 4 条链并行的取模：r = [numa,na] mod d。[numa,na] 去掉最低 na mod 4 个 limb 后
 *        分成连续的 4 段，每段用一条互不依赖的链各自累加，最后按各段位置加权合并
 * @param numa 被除数（长度为 na 个limb）
 * @param na 被除数的 limb 长度
 * @param d 除数（单个 limb）
 * @param dinv 除数的逆元（d*dinv==1 mod 2^64）
 * @param r2 蒙域预处理（r2=B^2 mod d）
 * @param base 蒙域预处理（base=B mod d）
 * @warning na>0, numa!=NULL, d%2==1, d*dinv==1 mod 2^64, r2=B^2 mod d, base=B mod d
 * @return [numa,na] mod d
 */
mp_limb_t lmmp_mod_4chunk_1_(mp_srcptr numa, mp_size_t na, mp_limb_t d, mp_limb_t dinv,
                             mp_limb_t r2, mp_limb_t base);

/**
 * @brief 8 条链并行的取模：r = [numa,na] mod d。[numa,na] 去掉最低 na mod 8 个 limb 后
 *        分成连续的 8 段，每段用一条互不依赖的链各自累加，最后按各段位置加权合并
 * @param numa 被除数（长度为 na 个limb）
 * @param na 被除数的 limb 长度
 * @param d 除数（单个 limb）
 * @param dinv 除数的逆元（d*dinv==1 mod 2^64）
 * @param r2 蒙域预处理（r2=B^2 mod d）
 * @param base 蒙域预处理（base=B mod d）
 * @warning na>0, numa!=NULL, d%2==1, d*dinv==1 mod 2^64, r2=B^2 mod d, base=B mod d
 * @return [numa,na] mod d
 */
mp_limb_t lmmp_mod_8chunk_1_(mp_srcptr numa, mp_size_t na, mp_limb_t d, mp_limb_t dinv,
                             mp_limb_t r2, mp_limb_t base);

// 3,5,7,11的余数掩码表
extern const mp_limb_t r35711_mask_map[19];

/**
 * @brief 校验是否能被3,5,7,11整除，能够整除则返回1，否则返回0
 */
static inline int trial_div35711(mp_limb_t n) {
    mp_hlimb_t rem = n % 1155;  // 1155 = 3 * 5 * 7 * 11
    mp_hlimb_t idx = rem / LIMB_BITS;
    mp_hlimb_t bit = rem % LIMB_BITS;
    return (r35711_mask_map[idx] >> bit) & 1ULL;
}

/**
 * @brief 8 路批量求模 2^64 逆元（dst[i] * src[i] == 1 mod 2^64，i = 0..7）
 * @param dst 输出数组（长度 8 limb，允许与 src 重叠）
 * @param src 输入数组（长度 8 limb，每项均须为奇数）
 * @warning dst != NULL, src != NULL, src[0..7] 均为奇数
 */
void lmmp_binvert_ulong_x8_(mp_ptr dst, mp_srcptr src);

/**
 * @brief 8 路批量计算归一化单 limb 2-by-1 倒数（占位：arm64 暂空缺，待补齐后取消注释）
 * @param dst 输出数组（长度 8 limb，允许与 src 重叠）
 * @param src 输入数组（长度 8 limb，每项均须满足 >= 2^63）
 * @warning dst != NULL, src != NULL, src[0..7] >= 2^63
 */
// void lmmp_inv_1_x8_(mp_ptr dst, mp_srcptr src);

#endif /* __LMMP_TRIALDIV_H__ */
