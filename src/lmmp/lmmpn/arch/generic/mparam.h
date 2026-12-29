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

// 单 limb 取余：按除数范围选择预计算的幂数，再按被除数长度切换到 8 链
#define MOD_1_1P_THRESHOLD 14
#define MOD_1S_2P_THRESHOLD 10
#define MOD_1S_4P_THRESHOLD 14
#define MOD_1_4P_THRESHOLD 48
#define MOD_1_MID_4P_THRESHOLD 384
#define MOD_1_CHUNK_THRESHOLD 80
#define MOD_1_MID_CHUNK_THRESHOLD 384
#define MOD_1_SMALL_CHUNK_THRESHOLD 1025
// 奇除数的幂表已就绪，按小于 B/4、介于 B/4 和 B/2、至少 B/2 分档
#define MOD_1_PRE_4P_THRESHOLD 2
#define MOD_1_PRE_SMALL_CHUNK_THRESHOLD 513
#define MOD_1_PRE_MID_CHUNK_THRESHOLD 384
#define MOD_1_PRE_CHUNK_THRESHOLD 80

// 除法阈值：当操作数规模超过此值时，使用分治除法算法
#define DIV_DIVIDE_THRESHOLD 50
// 预逆除法阈值：除数长度不低于 L 且被除数长度不低于 2*N 时改走 lmmp_div_mulinv_
#define DIV_MULINV_L_THRESHOLD 427
#define DIV_MULINV_N_THRESHOLD 1736
// 牛顿迭代求逆阈值：超过此规模使用牛顿迭代法求逆
#define INV_NEWTON_THRESHOLD 21
// Toom-22乘法阈值：超过此规模使用Toom-22乘法
#define MUL_TOOM22_THRESHOLD 20
// Toom-33乘法阈值：超过此规模使用Toom-33乘法
#define MUL_TOOM33_THRESHOLD 115
// Toom-44乘法阈值：超过此规模使用Toom-44乘法
#define MUL_TOOM44_THRESHOLD 305
// Toom-6.5乘法阈值：超过此规模使用 toom6h
#define MUL_TOOM6H_THRESHOLD 459
// Toom-8.5乘法阈值：超过此规模使用 toom8h
#define MUL_TOOM8H_THRESHOLD 602
// 平方 Toom 阈值：平方与乘法在各 toom 层的交叉点不完全一致，分立调优。
// SQR_TOOM22 上限受硬编码平方 LMMP_MUL_HARD_MAX_N 限制(与乘法同构)
#define SQR_TOOM22_THRESHOLD 20
#define SQR_TOOM33_THRESHOLD 268
#define SQR_TOOM44_THRESHOLD 454
// 平方 Toom-6/8 阈值
#define SQR_TOOM6_THRESHOLD 609
#define SQR_TOOM8_THRESHOLD 646
// FFT乘法阈值：超过此规模使用快速傅里叶变换(FFT)乘法
#define MUL_FFT_THRESHOLD 1883
// FFT平方阈值：超过此规模使用FFT平方。平方与乘法的 toom8/FFT 交叉点
#define SQR_FFT_THRESHOLD 1551
// 低位乘法阈值：低于此规模使用朴素乘法
#define MULLO_BASECASE_THRESHOLD 32
// 低位平方阈值：低于此规模使用朴素平方
#define SQRLO_BASECASE_THRESHOLD 32
// 低位乘法阈值：低于此规模使用分治乘法
#define MULLO_DC_THRESHOLD 5953
// 低位平方阈值：低于此规模使用分治平方
#define SQRLO_DC_THRESHOLD 5985
// 精确逆元阈值：高于此规模使用牛顿迭代法
#define BNINV_NEWTON_THRESHOLD 20
// 费马变换阈值：低于此规模使用直接乘法而不再进行递归
#define MUL_FFT_MODF_THRESHOLD 320
// SSA 变换的每系数附加开销（limb）与叶子代价权重
#define FFT_SSA_B 20
#define FFT_SSA_LAMBDA 4.5
// 转字符串除法阈值：字符串转换时选择除法算法的临界值
#define TO_STR_DIVIDE_THRESHOLD 20
// 转字符串基数幂阈值：字符串转换时基数幂计算的策略选择临界值
#define TO_STR_BASEPOW_THRESHOLD 30
// 从字符串解析除法阈值：字符串解析时选择除法算法的临界值
#define FROM_STR_DIVIDE_THRESHOLD 45
// 从字符串解析基数幂阈值：字符串解析时基数幂计算的策略选择临界值
#define FROM_STR_BASEPOW_THRESHOLD 100
// 分治梅森乘法（lmmp_mul_mersenne_dc_）递归入口阈值：rn 为偶且不低于此值时使用
#define MUL_MERSENNE_DC_THRESHOLD 72
// 分治梅森平方（lmmp_sqr_mersenne_dc_）递归入口阈值
#define SQR_MERSENNE_DC_THRESHOLD 72
// dc 递归内 mod B^n+1 半域积切换阈值：n 不低于此值且按 best_k 粒度对齐时走
// lmmp_mul_fermat_，否则用普通乘法再对 B^n+1 取余
#define MUL_MERSENNE_FERMAT_THRESHOLD 318
#define SQR_MERSENNE_FERMAT_THRESHOLD 308
// 梅森乘法分发阈值（lmmp_mul_mersenne_）：rn 低于此值走分治 dc，否则走 SSA FFT
#define MUL_MERSENNE_FFT_THRESHOLD 789
#define SQR_MERSENNE_FFT_THRESHOLD 649
// 变换缓存渐近端点阈值（R -> inf）
#define MUL_MERSENNE_CACHE_INF_THRESHOLD 385
#define MUL_FFT_CACHE_INF_THRESHOLD 1665
#define MULLO_CACHE_INF_THRESHOLD 1729
// 2:1 中段乘与带号窄带残差阈值
#define MULMID_SPLIT_THRESHOLD 8
#define MULMID_MODM_THRESHOLD 256
// 某些计算中，一次性处理的64位数组的长度（此大小为64位数组的长度）
#define PART_SIZE 256
// 保守的 L3 缓存容量预算（以 64 位数组长度计，81920 limb 对应 640 KiB，
// 兼顾多核共享 L3、异构芯片与较老架构；不可调优）
#define L3_CACHE_SIZE 81920
