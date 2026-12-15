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
 * @brief 大于n的下一个素数
 * @param n 起始点（不含）
 * @warning 如果 n 大于等于 mp_limb_t 可表示最大的质数，则返回 LIMB_MAX
 * @return 大于n的下一个素数
 */
LMMP_API mp_limb_t lmmp_next_prime_ulong_(mp_limb_t n);

/**
 * @brief 小于等于n的上一个素数
 * @param n 起始点（含）
 * @warning 如果 n 小于2，则返回 0
 * @return 小于等于n的上一个素数，如果n恰好为素数，则返回 n
 */
LMMP_API mp_limb_t lmmp_prev_prime_ulong_(mp_limb_t n);

/**
 * @brief 判断素数
 * @param n 待判断的数
 * @return 若 n 为素数，返回 true，否则返回 false
 */
LMMP_API bool lmmp_is_prime_uint_(mp_hlimb_t n);

/**
 * @brief 判断素数
 * @param n 待判断的数
 * @return 若 n 为素数，返回 true，否则返回 false
 */
LMMP_API bool lmmp_is_prime_ulong_(mp_limb_t n);

/**
 * @brief 判断素数（无试除法，单 limb 档）
 * @param n 待判断的数（建议为极有可能为素数的数）
 * @note 不进行试除法过滤，适用于判断已被小素数试除法过滤的数或强伪素数
 * @warning n>2, n%2==1
 * @return 若 n 为素数，返回 true，否则返回 false
 */
LMMP_API bool lmmp_is_prime_ulong_notrial_(mp_limb_t n);

/**
 * @brief 判断 128 位素数（强 BPSW 概率测试）
 * @param lo 待判断数的低 64 位
 * @param hi 待判断数的高 64 位
 * @warning hi>0
 * @note 在 lmmp_prob_prime_2_notrial_ 前进行 2..137 试除。适合随机输入或一般情况。
 * @return 0 = 合数；1 = 素数（确定性判据，本契约域不可达）；2 = 极可能是素数（强 BPSW 型非确定性判据）
 */
LMMP_API int lmmp_prob_prime_2_(mp_limb_t lo, mp_limb_t hi);

/**
 * @brief 判断 128 位素数（强 BPSW 概率测试，无试除法）
 * @param lo 待判断数的低 64 位
 * @param hi 待判断数的高 64 位
 * @warning hi>0, lo%2==1
 * @note 不进行试除法，对于含有明显小因子的输入不会早退。建议输入
 *       不含小因子或强伪素数、半素数等。
 * @return 0 = 合数；1 = 素数（确定性判据，本契约域不可达）；2 = 极可能是素数（强 BPSW 型非确定性判据）
 */
LMMP_API int lmmp_prob_prime_2_notrial_(mp_limb_t lo, mp_limb_t hi);

/**
 * @brief 判断 128 位素数（分派 SW、相邻 n-1 平方根界缩减、伪平方与 GRH-MR）
 * @param lo 待判断数的低 64 位
 * @param hi 待判断数的高 64 位
 * @warning hi>0, lo%2==1
 * @note 不进行对 n 的小素数试除，要求输入为奇数。
 * @return 若 n 为素数，返回 true，否则返回 false
 */
LMMP_API bool lmmp_is_prime_2_(mp_limb_t lo, mp_limb_t hi);

/**
 * @brief 强 Lucas-Selfridge 测试（大于 128 位）
 * @param np 待测奇数指针（nn 个limb）
 * @param nn 待测数的 limb 长度
 * @warning np!=NULL, nn>2, np[nn-1]>0, np[0]%2==1
 * @note Selfridge 方法 A：P=1，Q=(1-D)/4，D 取 5,-7,9,-11,... 中首个
 *       (D|n)=-1 者；V-only 阶梯实现，判据与标准 U/V 强 Lucas 测试精确一致
 *       （U_d=0 经 P=1 恒等式 D*U_d = 2V_{d+1} - V_d 以 2V_{d+1}=V_d 检出），
 *       判据命中后叠加 BFW vpsp（V_{n+1}=2Q）与 Q-Euler（Q^{(n+1)/2}=+-Q）
 *       两项强化检查（Baillie-Fiori-Wagstaff 2021，素数必然全过）。
 *       判定合数的情形含 gcd(|D|,n)>1 与 n 为完全平方数。
 *       单轮成本约为单轮 MR 的 1.6~2 倍
 * @return 1 = 通过强 Lucas 测试；0 = 合数
 */
LMMP_API int lmmp_strong_lucas_test_(mp_srcptr np, mp_size_t nn);

/**
 * @brief 大整数素性检验（强度分档，大于 128 位）
 * @param np 待测数指针（nn 个limb）
 * @param nn 待测数的 limb 长度
 * @param strength 检测强度 [0,7]，语义同 lmmp_prob_prime_n_notrial_，强度越高理论误判率越低。
 *                 强度>=4时，已是接受集为标准 BPSW 素性（学界目前无已知反例）接受集的子集。
 * @warning np!=NULL, nn>2, np[nn-1]>0, 0<=strength<=7
 * @note 在 lmmp_prob_prime_n_notrial_ 前进行小素数试除，适合随机输入或者一般情况。
 *       建议使用强度 5 档，能够很好的平衡伪素数和素数的平均耗时。素性强度可以参照
 *       lmmp_prob_prime_n_notrial_中的说明。
 * @return 0 = 合数；1 = 素数（确定性判据，本契约域不可达）；
 *         2 = 极大概率为素数
 */
LMMP_API int lmmp_prob_prime_n_(mp_srcptr np, mp_size_t nn, int strength);

/**
 * @brief 大整数素性检验（无试除法，强度分档，大于 128 位）
 * @param np 待测数指针（nn 个limb）
 * @param nn 待测数的 limb 长度
 * @param strength 检测强度 [0,7]。随机基底 MR 分两层："1+n" 搭配指先跑至多
 *        x 轮 1 limb 随机基底（a in [3,B) 均匀，廉价，可尽早拒判）再跑至多 y 轮
 *        全域（n limb 随机基底，[2,n-2] 均匀）基底。各层均为“至多”轮数，任一轮检出
 *        合数即提前终止：
 *        | 强度| 基底2 MR | 1 limb 基底 MR | n limb 基底 MR | 强 Lucas |
 *        | --- | ------- | -------------- | -------------- | -------- |
 *        |  0  |   √     |       3        |       2        |    -     |
 *        |  1  |   √     |       4        |       3        |    -     |
 *        |  2  |   √     |       5        |       4        |    -     |
 *        |  3  |   √     |       6        |       5        |    -     |
 *        |  4  |   √     |       0        |       0        |    √     |
 *        |  5  |   √     |       2        |       0        |    √     |
 *        |  6  |   √     |       3        |       1        |    √     |
 *        |  7  |   √     |       4        |       2        |    √     |
 * @warning np!=NULL, nn>2, np[nn-1]>0, np[0]%2==1, 0<=strength<=7
 * @note 1. 不进行试除法，对于含有明显小因子的输入不会早退。建议输入不含小因子或强伪素数、半素数等。
 *       2. 建议实际使用强度 5 档，能够很好的平衡伪素数和素数的平均耗时，对于真素数不会耗费过长的时间，
 *          且可以更快的过滤伪素数。该档为 BPSW 型判据（基底 2 MR 叠加强 Lucas）之上增加 2 轮
 *          1 limb 随机基底 MR；其中 Lucas 半部含 BFW vpsp 与 Q-Euler 两项强化检查
 *          （Baillie-Fiori-Wagstaff 2021，素数必然全过），故接受集为标准 BPSW 接受集的子集
 *          （合数只可能多拒、不可能少拒）。
 *       3. 强卢卡斯判据本身和 MR 测量相当正交，因此强度档大于4时，增加更多轮次 MR 测试存在边际效应，
 *          并不能无条件的降低 BPSW 条件下的实际误判率。更多的 MR 轮次，只承担早退的任务，对于部分
 *          伪素数可以更早的返回，而不是进行卢卡斯检验。但对于可能通过的（伪）素数，总时间反而增加。
 * @attention 1 limb 基底空间仅 2^64，可能存在精心构造的伪素数，使其可以通过 1 limb 基底空间的所有
 *            MR 测试。此测试主要用于搭配全基底空间快速过滤，不承诺对抗性输入下的强度保证。
 * @return 0 = 合数；1 = 素数（确定性判据，本契约域不可达）；2 = 极大概率为素数
 */
LMMP_API int lmmp_prob_prime_n_notrial_(mp_srcptr np, mp_size_t nn, int strength);

/**
 * @brief Proth 数 k*2^n+1 的确定性素性判定（普罗斯定理）
 * @param k 系数
 * @param n 指数（2 的幂次，bit 数）
 * @warning k>0, k%2==1, n>0
 * @return 0 = 合数；1 = 素数（确定性判据）；-1 = （极低概率）未搜到有效见证，无法判定
 * @note 本函数远快于概率性或通用确定性测试，且函数内部存在试除法，此形状建议直接调用本函数即可
 */
LMMP_API int lmmp_is_proth_prime_(mp_hlimb_t k, mp_bitcnt_t n);

/**
 * @brief Riesel 数 k*2^n-1 的确定性素性判定（Atnashev 2023 Lucas V 判据）
 * @param k 系数
 * @param n 指数（2 的幂次，bit 数）
 * @warning k>0, k%2==1, n>0
 * @return 0 = 合数；1 = 素数（确定性判据）；-1 = （极低概率）未搜到有效见证，无法判定
 * @note 本函数远快于概率性或通用确定性测试，且函数内部存在试除法，此形状建议直接调用本函数即可
 */
LMMP_API int lmmp_is_riesel_prime_(mp_hlimb_t k, mp_bitcnt_t n);

#ifdef __cplusplus
}
#endif // __cplusplus

#endif // LMMP_PRIME_H
