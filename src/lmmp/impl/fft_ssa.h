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

#ifndef __LMMP_FFT_SSA_H__
#define __LMMP_FFT_SSA_H__

#include "lmmp/lmmpn.h"

/**
 * @brief SSA 数据面轻量上下文，仅携带临时交换槽与当前系数 limb 长度
 */
typedef struct {
    mp_ptr    temp_coef; /* 长度至少为 lenw + 1 limb 的临时交换槽 */
    mp_size_t lenw;      /* 系数 limb 长度（模 B^lenw + 1） */
} lmmp_fft_ctx_t;

/**
 * @brief 查找对于 m >= n 的模 B^m + 1 FFT 运算的最优 k 值
 * @param n 输入的 limb 长度
 * @return 最优的 k 值
 */
mp_size_t lmmp_fft_best_k_(mp_size_t n);

/**
 * @brief 计算满足 >= n 的最小费马/梅森 FFT 可行尺寸
 * @param n 输入的目标 limb 长度
 * @return 满足条件的 SSA 最小可行尺寸
 */
mp_size_t lmmp_fft_next_size_(mp_size_t n);

/**
 * @brief 等长 FFT 全积或低半积的半模长 h。仅 h < n 时须补算低 2(n-h) limb。
 * @param n 每个输入的 limb 长度，n > 0
 * @warning 仅供无缓存等长乘法、平方及 mullo（含 mullo 计划）使用。固定模长及全积/梅森缓存计划仍用 lmmp_fft_next_size_。
 */
mp_size_t lmmp_mul_fft_half_size_(mp_size_t n);

/**
 * @brief 计算满足 >= n 的最小分治梅森乘法可行尺寸
 * @param n 输入的目标 limb 长度
 * @return 满足条件的分治梅森最小尺寸
 * @note 梅森缓存与 FFT 算法须使用 lmmp_fft_next_size_
 */
mp_size_t lmmp_mersenne_next_size_(mp_size_t n);

/**
 * @brief 预计算 SSA 点乘递归树所需的全部临时工作区 limb 数
 * @param rn 顶层系数 limb 长度
 * @param nsqr 1 表示乘法递归，0 表示平方递归
 * @return 所需工作区 limb 总数
 */
mp_size_t lmmp_fft_recurse_limbs_(mp_size_t rn, int nsqr);

/**
 * @brief 就地平方 K0 个模 B^rn+1 的系数，scratch 需 lmmp_fft_recurse_limbs_(rn, 0) 个 limb。
 */
void lmmp_sqr_fermat_recurse_(mp_ptr* pc1, mp_size_t K0, mp_size_t rn, mp_ptr scratch);

/**
 * @brief 费马数模乘法 [dst,rn+1] = [numa,na] * [numb,nb] mod (B^rn + 1)
 * @param dst 输出结果缓冲区，长度至少为 rn + 1
 * @param rn 模阶数，须满足 lmmp_fft_next_size_(rn) == rn
 * @param numa 第一操作数指针
 * @param na 第一操作数 limb 长度
 * @param numb 第二操作数指针
 * @param nb 第二操作数 limb 长度
 * @warning eqsep(dst,[numa|numb]), 0<=[numa,na]<2*B^rn, 0<=[numb,nb]<2*B^rn
 */
void lmmp_mul_fermat_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb);

/**
 * @brief 费马数模平方 [dst,rn+1] = [numa,na]^2 mod (B^rn + 1)
 * @param dst 输出结果缓冲区，长度至少为 rn + 1
 * @param rn 模阶数，须满足 lmmp_fft_next_size_(rn) == rn
 * @param numa 操作数指针
 * @param na 操作数 limb 长度
 * @warning eqsep(dst,numa), 0<=[numa,na]<2*B^rn
 */
void lmmp_sqr_fermat_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na);

/**
 * @brief FFT 梅森数模乘法 [dst,rn] = [numa,na] * [numb,nb] mod (B^rn - 1)
 * @param dst 输出结果缓冲区，长度至少为 rn
 * @param rn 模阶数，须满足 lmmp_fft_next_size_(rn) == rn
 * @param numa 第一操作数指针
 * @param na 第一操作数 limb 长度
 * @param numb 第二操作数指针
 * @param nb 第二操作数 limb 长度
 * @warning eqsep(dst,[numa|numb]), 0<=[numa,na]<B^rn, 0<=[numb,nb]<B^rn
 */
void lmmp_mul_mersenne_fft_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb);

/**
 * @brief 分治梅森数模乘法 [dst,rn] = [numa,na] * [numb,nb] mod (B^rn - 1)
 * @param dst 输出结果缓冲区，长度至少为 rn
 * @param rn 模阶数
 * @param numa 第一操作数指针
 * @param na 第一操作数 limb 长度
 * @param numb 第二操作数指针
 * @param nb 第二操作数 limb 长度
 * @warning sep(dst,[numa|numb]), 0<nb<=na<=rn, na+nb>rn/2
 */
void lmmp_mul_mersenne_dc_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb);

/**
 * @brief 梅森数模乘法分派入口 [dst,rn] = [numa,na] * [numb,nb] mod (B^rn - 1)
 * @param dst 输出结果缓冲区，长度至少为 rn
 * @param rn 模阶数（任意正尺寸均可，未对齐 FFT 粒度时回落 dc）
 * @param numa 第一操作数指针
 * @param na 第一操作数 limb 长度
 * @param numb 第二操作数指针
 * @param nb 第二操作数 limb 长度
 * @warning sep(dst,[numa|numb]), 0<=[numa,na]<B^rn, 0<=[numb,nb]<B^rn
 */
void lmmp_mul_mersenne_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb);

/**
 * @brief FFT 梅森数模平方 [dst,rn] = [numa,na]^2 mod (B^rn - 1)
 * @param dst 输出结果缓冲区，长度至少为 rn
 * @param rn 模阶数，须满足 lmmp_fft_next_size_(rn) == rn
 * @param numa 操作数指针
 * @param na 操作数 limb 长度
 * @warning eqsep(dst,numa), 0<=[numa,na]<B^rn
 */
void lmmp_sqr_mersenne_fft_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na);

/**
 * @brief 分治梅森数模平方 [dst,rn] = [numa,na]^2 mod (B^rn - 1)
 * @param dst 输出结果缓冲区，长度至少为 rn
 * @param rn 模阶数
 * @param numa 操作数指针
 * @param na 操作数 limb 长度
 * @warning sep(dst,numa), 0<na<=rn, 4*na>rn
 */
void lmmp_sqr_mersenne_dc_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na);

/**
 * @brief 梅森数模平方分派入口 [dst,rn] = [numa,na]^2 mod (B^rn - 1)
 * @param dst 输出结果缓冲区，长度至少为 rn
 * @param rn 模阶数（任意正尺寸均可，未对齐 FFT 粒度时回落 dc）
 * @param numa 操作数指针
 * @param na 操作数 limb 长度
 * @warning sep(dst,numa), 0<=[numa,na]<B^rn
 */
void lmmp_sqr_mersenne_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na);

/**
 * @brief [dst,lenw+1] = [(bit*)numa + bitoffset, bits]
 * @param dst 输出系数数组，长度 lenw + 1
 * @param numa 输入大数指针
 * @param bitoffset 起始比特偏移量（>=0）
 * @param bits 提取比特数（0 < bits <= LIMB_BITS * lenw）
 * @param lenw 输出系数 limb 长度
 * @warning sep(dst,numa)
 */
void lmmp_fft_extract_coef_(mp_ptr dst, mp_srcptr numa, mp_size_t bitoffset, mp_size_t bits, mp_size_t lenw);

/**
 * @brief 对模 2^n + 1 的系数执行左移操作
 * @param ctx 数据面上下文
 * @param coef 输入输出系数数组指针（会与 ctx->temp_coef 交换）
 * @param shl 左移比特数（0 < shl < 2*n）
 */
void lmmp_fft_shl_coef_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t shl);

/**
 * @brief 对模 2^n + 1 的系数执行右移操作
 * @param ctx 数据面上下文
 * @param coef 输入输出系数数组指针
 * @param shr 右移比特数（0 < shr < 2*n）
 */
void lmmp_fft_shr_coef_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t shr);

/**
 * @brief 正向 FFT 蝶形运算 (a, b) = (a + b, (a - b) << w) mod (2^n + 1)
 * @param ctx 数据面上下文
 * @param coef 系数指针数组
 * @param wing b 的下标
 * @param w 左移比特数（0 <= w < n）
 */
void lmmp_fft_bfy_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t wing, mp_size_t w);

/**
 * @brief 逆向 FFT 蝶形运算 (a, b) = (a + (b >> w), a - (b >> w)) mod (2^n + 1)
 * @param ctx 数据面上下文
 * @param coef 系数指针数组
 * @param wing b 的下标
 * @param w 右移比特数（0 <= w < n）
 */
void lmmp_ifft_bfy_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t wing, mp_size_t w);

/**
 * @brief ifft 蝶形数据面融合内核
 */
mp_limb_t lmmp_ifft_bfy_fused_(mp_ptr numc, mp_ptr numa, mp_ptr numb,
                               mp_size_t l, mp_size_t w, mp_size_t shr);

/**
 * @brief fft 蝶形数据面融合内核
 */
void lmmp_fft_bfy_fused_(mp_ptr numc, mp_ptr numa, mp_ptr numb, mp_size_t l, mp_size_t w,
                         mp_size_t shl, mp_limb_t* out);

void lmmp_fft_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t k, mp_size_t w);

void lmmp_ifft_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t k, mp_size_t w);

/**
 * @brief 费马变换模 B^rn + 1 乘法结果重组
 */
void lmmp_mul_fermat_recombine_(lmmp_fft_ctx_t* ctx, mp_ptr dst, mp_ptr* pfca, mp_size_t K, mp_size_t k, mp_size_t n,
                                mp_size_t M, mp_size_t rn);

/**
 * @brief 梅森变换模 B^rn - 1 乘法结果重组
 */
void lmmp_mul_mersenne_recombine_(lmmp_fft_ctx_t* ctx, mp_ptr dst, mp_ptr* pfca, mp_size_t K, mp_size_t k, mp_size_t M,
                                  mp_size_t rn);

#endif /* __LMMP_FFT_SSA_H__ */
