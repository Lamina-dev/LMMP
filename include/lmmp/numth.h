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

#ifndef LMMP_NUMTH_H
#define LMMP_NUMTH_H

#include <stdbool.h>

#include "lmmp.h"

#ifdef __cplusplus
extern "C" {
#endif // __cplusplus

/**
 * @brief 计算 a 在2^32下的逆元
 * @param a 待求逆元
 * @warning a%2==1
 * @return 逆元
 */
LMMP_API mp_hlimb_t lmmp_binvert_uint_(mp_hlimb_t a);

/**
 * @brief 计算 a 在2^64下的逆元
 * @param a 待求逆元
 * @warning a%2==1
 * @return 逆元
 */
LMMP_API mp_limb_t lmmp_binvert_ulong_(mp_limb_t a);

/**
 * @brief 计算 [numa,2] 在 B^2 下的逆元
 * @param numa 待求逆元指针（长度为 2 个limb）
 * @param dst 结果指针（长度为 2 个limb）
 * @warning numa!=NULL, dst!=NULL, numa[0]%2==1, eqsep(dst,numa)
 */
LMMP_API void lmmp_binvert_2_(mp_ptr dst, mp_srcptr numa);

/**
 * @brief 计算 [numa,3] 在 B^3 下的逆元
 * @param numa 待求逆元指针（长度为 3 个limb）
 * @param dst 结果指针（长度为 3 个limb）
 * @warning numa!=NULL, dst!=NULL, numa[0]%2==1, sep(dst,numa)
 */
LMMP_API void lmmp_binvert_3_(mp_ptr dst, mp_srcptr numa);

/**
 * @brief 计算 [numa,4] 在 B^4 下的逆元
 * @param numa 待求逆元指针（长度为 4 个limb）
 * @param dst 结果指针（长度为 4 个limb）
 * @warning numa!=NULL, dst!=NULL, numa[0]%2==1, sep(dst,numa)
 */
LMMP_API void lmmp_binvert_4_(mp_ptr dst, mp_srcptr numa);

/**
 * @brief 计算 [numa,n] 在 B^n 下的逆元
 * @param numa 待求逆元指针（长度为 n 个limb）
 * @param dst 结果指针（长度为 n 个limb）
 * @param n 结果的 limb 长度
 * @param tp 临时工作区指针（长度为 5*(n+1)/2 个limb）
 * @warning numa!=NULL, dst!=NULL, numa[0]%2==1, sep(dst,numa,tp)
 */
LMMP_API void lmmp_binvert_n_dc_(mp_ptr dst, mp_srcptr numa, mp_size_t n, mp_ptr tp);

/**
 * @brief 计算 a 在 B^n 下的逆元
 * @param dst 结果指针（长度为 n 个limb）
 * @param a 待求逆元
 * @param n 结果的 limb 长度
 * @warning a%2==1, n>1, dst!=NULL
 */
LMMP_API void lmmp_binvert_unbalance_1_(mp_ptr dst, mp_limb_t a, mp_size_t n);

/**
 * @brief 计算 [numa,2] 在 B^n 下的逆元
 * @param dst 结果指针（长度为 n 个limb）
 * @param numa 待求逆元指针（长度为 2 个limb）
 * @param n 结果的 limb 长度
 * @warning numa[0]%2==1, n>2, dst!=NULL, numa!=NULL, sep(dst,numa)
 */
LMMP_API void lmmp_binvert_unbalance_2_(mp_ptr dst, mp_srcptr numa, mp_size_t n);

/**
 * @brief 计算 [numa,na] 在 B^n 下的逆元
 * @param dst 结果指针（长度为 n 个limb）
 * @param numa 待求逆元指针（长度为 na 个limb）
 * @param na 待求逆元的 limb 长度
 * @param n 结果的 limb 长度
 * @param tp 临时工作区指针（长度为 (9*na+5)/2 个limb）
 * @warning numa[0]%2==1, n>na, dst!=NULL, numa!=NULL, tp!=NULL, sep(dst,numa,tp)
 */
LMMP_API void lmmp_binvert_unbalance_(mp_ptr dst, mp_srcptr numa, mp_size_t na, mp_size_t n, mp_ptr tp);

/**
 * @brief 计算 [numa,na] 在 B^n 下的逆元
 * @param dst 结果指针（长度为 n 个limb）
 * @param numa 待求逆元指针（长度为 na 个limb）
 * @param na 待求逆元的 limb 长度
 * @param n 结果的 limb 长度
 * @warning n>=na>0, numa!=NULL, dst!=NULL, numa[0]%2==1, sep(dst,numa)
 */
LMMP_API void lmmp_binvert_(mp_ptr dst, mp_srcptr numa, mp_size_t na, mp_size_t n);

/**
 * @brief 计算 2-adic 逆 k 次根 [dst,n] = [y,n]^(-1/k) mod B^n，满足 [y,n]*[dst,n]^k == 1 (mod B^n)
 * @param dst 结果指针（长度为 n 个 limb）
 * @param y 输入整数指针（长度为 n 个 limb）
 * @param n 精度（limb 长度）
 * @param k 根指数（单 limb 奇数）
 * @warning dst!=NULL, y!=NULL, n>0, y[0]%2==1, k>=3, k%2==1, sep(dst,y)
 */
LMMP_API void lmmp_brootinv_(mp_ptr dst, mp_srcptr y, mp_size_t n, mp_limb_t k);

/**
 * @brief 精确除法（[dst,nn]=[np,nn]/d，且余数必须为0）
 * @param dst 结果指针（长度为 nn 个limb）
 * @param np 被除数指针（长度为 nn 个limb）
 * @param nn 被除数的 limb 长度
 * @param d 除数
 * @param dinv 除数的逆元（d*dinv==1 mod 2^64）
 * @warning d%2==1, d*dinv==1 mod 2^64, nn>0, dst!=NULL, np!=NULL, eqsep(dst,np)
 */
LMMP_API void lmmp_divexact_1_(mp_ptr dst, mp_srcptr np, mp_size_t nn, mp_limb_t d, mp_limb_t dinv);

/**
 * @brief 精确除法（[dst,nn]=[np,nn]/[dp,2]，且余数必须为0）
 * @param dst 结果指针（长度为 nn-1 个limb）
 * @param np 被除数指针（长度为 nn 个limb）
 * @param nn 被除数的 limb 长度
 * @param dp 除数指针（长度为 2 个limb）
 * @param dinv 除数的逆元指针（长度为 2 个limb）
 * @warning dp[0]%2==1, dp*dinv==1 mod 2^128, nn>1, dst!=NULL, np!=NULL, dp!=NULL, dinv!=NULL
 *          eqsep(dst,np), sep(dp,dinv,[dst|np])
 */
LMMP_API void lmmp_divexact_2_(mp_ptr dst, mp_srcptr np, mp_size_t nn, mp_srcptr dp, mp_srcptr dinv);

/**
 * @brief 精确除法（[dst,nn]=[np,nn]/[dp,dn]，且余数必须为0）
 * @param dst 结果指针（长度为 nn-dn+1 个limb）
 * @param np 被除数指针（长度为 nn 个limb），将会被修改为全零
 * @param nn 被除数的 limb 长度
 * @param dp 除数指针（长度为 dn 个limb）
 * @param dn 结除数的 limb 长度
 * @param dinv 除数[dp,dn]关于B^dn的逆元，若为NULL，则自动计算
 * @warning dp[0]%2==1, nn>=dn>0, dst!=NULL, np!=NULL, dp!=NULL, eqsep(dst,np), sep(dp,dinv,[dst|np])
 * @note 若dst==np，只会覆写 [dst,nn-dn+1] 区域
 */
LMMP_API void lmmp_divexact_unbalance_(mp_ptr dst, mp_srcptr np, mp_size_t nn, mp_srcptr dp, mp_size_t dn, mp_ptr dinv);

/**
 * @brief 精确除法（[dst,nn-dn+1]=[np,nn]/[dp,dn]，且余数必须为0），朴素算法
 * @param dst 结果指针（长度为 nn-dn+1 个limb）
 * @param np 被除数指针（长度为 nn 个limb），将会被覆写为全零
 * @param nn 被除数的 limb 长度
 * @param dp 除数指针（长度为 dn 个limb）
 * @param dn 除数的 limb 长度
 * @warning dp[0]%2==1, nn>=dn>0, dst!=NULL, np!=NULL, dp!=NULL, eqsep(dst,np), sep(dp,[dst|np])
 * @note 若dst==np，将会覆写 [dst,nn] 区域，其中 [dst,nn-dn+1] 为商，[dst+nn-dn+1,dn-1] 将会被覆写为0
 */
LMMP_API void lmmp_divexact_basecase_(mp_ptr dst, mp_ptr np, mp_size_t nn, mp_srcptr dp, mp_size_t dn);

/**
 * @brief 精确除法（[dst,nn]=[np,nn]/[dp,dn]，且余数必须为0），分治算法
 * @param dst 结果指针（长度为 nn-dn+1 个limb）
 * @param np 被除数指针（长度为 nn 个limb）
 * @param nn 被除数的 limb 长度
 * @param dp 除数指针（长度为 dn 个limb）
 * @param dn 结除数的 limb 长度
 * @warning dp[0]%2==1, nn>=dn>0, dn>=nn-dn+1, dst!=NULL, np!=NULL, dp!=NULL, sep(dst,np,dp)
 */
LMMP_API void lmmp_divexact_divide_(mp_ptr dst, mp_srcptr np, mp_size_t nn, mp_srcptr dp, mp_size_t dn);

/**
 * @brief 精确除法（[dst,nn]=[np,nn]/[dp,dn]，且余数必须为0）
 * @param dst 结果指针（长度为 nn-dn+1 个limb）
 * @param np 被除数指针（长度为 nn 个limb）
 * @param nn 被除数的 limb 长度
 * @param dp 除数指针（长度为 dn 个limb）
 * @param dn 结除数的 limb 长度
 * @warning dp[0]%2==1, dp[dn-1]>0, nn>=dn>0, dst!=NULL, np!=NULL, dp!=NULL, eqsep(dst,np), sep([dst|np],dp)
 */
LMMP_API void lmmp_divexact_(mp_ptr dst, mp_srcptr np, mp_size_t nn, mp_srcptr dp, mp_size_t dn);

/**
 * @brief 计算两个无符号整数的最大公约数
 * @param u 第一个无符号整数
 * @param v 第二个无符号整数
 * @return 最大公约数
 * @warning u!=0, v!=0
 */
LMMP_API mp_limb_t lmmp_gcd_11_(mp_limb_t u, mp_limb_t v);

/**
 * @brief 计算两个无符号整数的最大公约数
 * @param up 第一个无符号整数指针
 * @param un 第一个无符号整数的 limb 长度
 * @param v 第二个无符号整数
 * @warning v!=0, up!=NULL, un>0
 * @return 最大公约数
 */
LMMP_API mp_limb_t lmmp_gcd_1_(mp_srcptr up, mp_size_t un, mp_limb_t v);

/**
 * @brief 计算两个无符号整数的最大公约数
 * @param up 第一个无符号整数指针，长度为 2
 * @param vp 第二个无符号整数指针，长度为 2
 * @param dst 结果指针（长度为 2，两个 limb 都会进行写入，即使最高位可能为0）
 * @warning up!=NULL, vp!=NULL, [up,2]!=0, [vp,2]!=0, dst!=NULL, eqsep(dst,[up|vp])
 * @note up 和 vp 的高位允许为 0，但要求任一个数的高低位不能全为 0
 * @return dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_gcd_22_(mp_ptr dst, mp_srcptr up, mp_srcptr vp);

/**
 * @brief 计算两个无符号整数的最大公约数
 * @param up 第一个无符号整数指针
 * @param un 第一个无符号整数的 limb 长度
 * @param vp 第二个无符号整数指针，长度为 2
 * @param dst 结果指针（长度至少为 2，两个 limb 都会进行写入，即使最高位可能为0）
 * @warning up!=NULL, un>2, vp!=NULL, vp[1]!=0, dst!=NULL, eqsep(dst,[up|vp])
 * @return dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_gcd_2_(mp_ptr dst, mp_srcptr up, mp_size_t un, mp_srcptr vp);

/**
 * @brief 计算两个无符号整数的最大公约数（Lehmer算法）
 * @param dst 结果指针（长度至少为 min(un,vn)）
 * @param up 第一个无符号整数指针
 * @param un 第一个无符号整数的 limb 长度
 * @param vp 第二个无符号整数指针
 * @param vn 第二个无符号整数的 limb 长度
 * @warning up!=NULL, un>0, vp!=NULL, vn>0, eqsep(dst,[up|vp]), dst!=NULL, up[un-1]!=0, vp[vn-1]!=0
 * @return dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_gcd_lehmer_(mp_ptr dst, mp_srcptr up, mp_size_t un, mp_srcptr vp, mp_size_t vn);

/**
 * @brief HGCD 变换矩阵 M，满足 (a, b)^T = M * (a', b')^T。
 * @note 矩阵元素均为非负整数，行列式 det(M) 取值 [1|-1]，且各元素不超过入口较大分量的规模。
 *       每个元素 [m[i][j],n[i][j]] 显式维护去除高位零后的真实长度，不超过 alloc；
 *       零元素的长度 n[i][j] 为 0，数组 [m[i][j]+n[i][j], alloc-n[i][j]] 的内容未定义。
 */
typedef struct {
    mp_ptr m[2][2];     /* 元素指针，各指向 alloc limbs 的连续区域 */
    mp_size_t n[2][2];  /* 各元素真实长度（归一化；0 表示零元素） */
    mp_size_t alloc;    /* 每元素容量（limb） */
} lmmp_hgcd_matrix_t;

/**
 * @brief 初始化 hgcd 变换矩阵为单位矩阵（堆分配元素缓冲）
 * @param M 变换矩阵
 * @param alloc 每元素容量（limb）。若随后用于 n limb 数对的 hgcd，需 alloc >= n+2
 * @warning M!=NULL, alloc>0
 * @note 使用完毕须调用 lmmp_hgcd_matrix_free_ 释放
 */
LMMP_API void lmmp_hgcd_matrix_init_(lmmp_hgcd_matrix_t* M, mp_size_t alloc);

/**
 * @brief 释放 hgcd 变换矩阵的元素缓冲
 * @param M 变换矩阵
 * @warning M!=NULL, M 须由 lmmp_hgcd_matrix_init_ 初始化且未被释放
 */
LMMP_API void lmmp_hgcd_matrix_free_(lmmp_hgcd_matrix_t* M);

/**
 * @brief 半扩展欧几里得（HGCD）：将数对原地归约至约一半规模，并累积变换矩阵 M。
 * @param M 变换矩阵（入口应为单位矩阵，出口满足 (a, b)^T = M * (a', b')^T）
 * @param ap 较大分量输入兼输出数组（长度为 n 个 limb，出口保证较大者位于 ap）
 * @param bp 较小分量输入兼输出数组（长度为 n 个 limb，允许高位零填充）
 * @param n ap 与 bp 的公共 limb 长度
 * @warning M!=NULL, ap!=NULL, bp!=NULL, sep(ap,bp), n>0, M->alloc>=n+2,
 *          ap[n-1]!=0, bp 非全零（允许高位零填充）, [ap,n]>[bp,n]
 * @return 归约后的公共长度（成功时一般不超过 n/2+2）；若未做任何归约则返回 0 并保持单位矩阵
 * @note 归约保持 gcd(a, b) = gcd(a', b')。若归约过程中遇到整除则提前返回，
 *       调用者应检查出口时第二分量是否为零。
 */
LMMP_API mp_size_t lmmp_hgcd_(lmmp_hgcd_matrix_t* M, mp_ptr ap, mp_ptr bp, mp_size_t n);

/**
 * @brief 计算两个无符号整数的最大公约数（HGCD 分治，适合长输入）
 * @param dst 结果指针（容量至少为 vn 个 limb）
 * @param up 第一个无符号整数数组（长度为 un 个 limb）
 * @param un 第一个无符号整数的 limb 长度
 * @param vp 第二个无符号整数数组（长度为 vn 个 limb）
 * @param vn 第二个无符号整数的 limb 长度
 * @warning up!=NULL, vp!=NULL, dst!=NULL, un>=vn>0, eqsep(dst,[up|vp]), up[un-1]!=0, vp[vn-1]!=0
 * @return dst 的实际 limb 长度（去除高位零后的长度，至少为 1）
 * @note 当 un >= 2*vn 时先做取余预归约，缩短两个操作数的长度差后再进入分治主路径。
 */
LMMP_API mp_size_t lmmp_gcd_hgcd_(mp_ptr dst, mp_srcptr up, mp_size_t un, mp_srcptr vp, mp_size_t vn);

/**
 * @brief 计算两个无符号整数的最大公约数（通用分发入口）
 * @param dst 结果指针（长度至少为 min(un,vn)）
 * @param up 第一个无符号整数指针
 * @param un 第一个无符号整数的 limb 长度
 * @param vp 第二个无符号整数指针
 * @param vn 第二个无符号整数的 limb 长度
 * @warning up!=NULL, un>0, vp!=NULL, vn>0, eqsep(dst,[up|vp]), dst!=NULL, up[un-1]!=0, vp[vn-1]!=0
 * @return dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_gcd_(mp_ptr dst, mp_srcptr up, mp_size_t un, mp_srcptr vp, mp_size_t vn);

/**
 * @brief 求两个单 limb 无符号整数的最大公约数 g 及满足 s*u + t*v = g 的贝祖系数。
 * @param u 第一个无符号整数
 * @param v 第二个无符号整数
 * @param s 输出 u 的贝祖系数（带符号）
 * @param t 输出 v 的贝祖系数（带符号；可为 NULL 表示不需要该系数）
 * @warning u!=0, v!=0, s!=NULL, sep(s,t)
 * @return 最大公约数 g
 * @note 当 u != v 时，返回满足 |s| <= v/(2*g) 且 |t| <= u/(2*g) 的唯一极小系数
 *       （若某项等号成立则平局取正）；当 u == v 时，取 s = 0, t = 1。
 */
LMMP_API mp_limb_t lmmp_gcdext_11_(mp_limb_t u, mp_limb_t v, mp_slimb_t* s, mp_slimb_t* t);

/**
 * @brief 扩展欧几里得（任意长度对单 limb）：求 g = gcd([up,un], v) 及满足 s*u + t*v = g 的极小贝祖系数。
 * @param dstg 结果指针（长度为 1 个 limb）
 * @param dsts u 的贝祖系数幅度（长度为 1 个 limb；s == 0 时写入 0）
 * @param sn 输出 s 的带符号 limb 长度，取值 [1|-1|0]
 * @param dstt v 的贝祖系数幅度（容量至少为 un 个 limb；可为 NULL 表示不需要该系数）
 * @param tn 输出 t 的带符号 limb 长度（dstt == NULL 时忽略，可为 NULL）
 * @param up 第一个无符号整数指针（长度为 un 个 limb）
 * @param un 第一个无符号整数的 limb 长度
 * @param v 第二个无符号整数（单 limb）
 * @warning up!=NULL, un>0, v!=0, dstg!=NULL, dsts!=NULL, sn!=NULL,
 *          (dstt==NULL || tn!=NULL), sep(dstg,dsts,dstt), sep(sn,tn),
 *          sep([sn|tn],[dstg|dsts|dstt|up]), eqsep([dstg|dsts|dstt],up)
 * @return g 的 limb 长度（恒为 1）
 * @note 极小系数选取规则见 lmmp_gcdext_11_。当 v 整除 [up,un] 时取 s = 0, t = 1。
 *       所有输出缓冲都在读取完 up 之后才写入，因此 dstg、dsts、dstt 允许与 up 为同一块内存，
 *       但三个输出缓冲区之间以及 sn 与 tn 之间必须完全分离。
 */
LMMP_API mp_size_t lmmp_gcdext_1_(mp_ptr dstg, mp_ptr dsts, mp_ssize_t* sn, mp_ptr dstt, mp_ssize_t* tn,
    mp_srcptr up, mp_size_t un, mp_limb_t v);

/**
 * @brief 扩展欧几里得（任意长度对双 limb）：求 g = gcd([up,un], [vp,2]) 及满足 s*u + t*v = g 的极小贝祖系数。
 * @param dstg 结果指针（容量至少为 2 个 limb）
 * @param dsts u 的贝祖系数幅度（容量至少为 2 个 limb；s == 0 时写入 0）
 * @param sn 输出 s 的带符号 limb 长度（符号表示 s 的正负，绝对值为幅度长度）
 * @param dstt v 的贝祖系数幅度（容量至少为 un 个 limb；可为 NULL 表示不需要该系数）
 * @param tn 输出 t 的带符号 limb 长度（dstt == NULL 时忽略，可为 NULL）
 * @param up 第一个无符号整数指针（长度为 un 个 limb）
 * @param un 第一个无符号整数的 limb 长度
 * @param vp 第二个无符号整数指针（长度为 2 个 limb）
 * @warning up!=NULL, un>2, vp!=NULL, vp[1]!=0, dstg!=NULL, dsts!=NULL, sn!=NULL,
 *          (dstt==NULL || tn!=NULL), sep(dstg,dsts,dstt), sep(sn,tn),
 *          sep([sn|tn],[dstg|dsts|dstt|up|vp]), eqsep([dstg|dsts|dstt],[up|vp])
 * @return g 的实际 limb 长度（1 或 2）
 * @note 极小系数选取规则见 lmmp_gcdext_11_。当 [vp,2] 整除 [up,un] 时取 s = 0, t = 1。
 *       所有输出缓冲都在读取完 up 与 vp 之后才写入，三个输出缓冲区之间以及 sn 与 tn 之间必须完全分离。
 */
LMMP_API mp_size_t lmmp_gcdext_2_(mp_ptr dstg, mp_ptr dsts, mp_ssize_t* sn, mp_ptr dstt, mp_ssize_t* tn,
    mp_srcptr up, mp_size_t un, mp_srcptr vp);

/**
 * @brief 扩展欧几里得（Lehmer 算法）：求 g = gcd([up,un], [vp,vn]) 及满足 s*u + t*v = g 的极小贝祖系数。
 * @param dstg 结果指针（容量至少为 min(un,vn) 个 limb）
 * @param dsts u 的贝祖系数幅度（容量至少为 vn 个 limb；s == 0 时写入 0）
 * @param sn 输出 s 的带符号 limb 长度（符号表示 s 的正负，绝对值为幅度长度）
 * @param dstt v 的贝祖系数幅度（容量至少为 un 个 limb；可为 NULL 表示不需要该系数）
 * @param tn 输出 t 的带符号 limb 长度（dstt == NULL 时忽略，可为 NULL）
 * @param up 第一个无符号整数指针（长度为 un 个 limb）
 * @param un 第一个无符号整数的 limb 长度
 * @param vp 第二个无符号整数指针（长度为 vn 个 limb）
 * @param vn 第二个无符号整数的 limb 长度
 * @warning up!=NULL, un>0, vp!=NULL, vn>0, dstg!=NULL, dsts!=NULL, sn!=NULL,
 *          (dstt==NULL || tn!=NULL), up[un-1]!=0, vp[vn-1]!=0,
 *          sep(dstg,dsts,dstt), sep(sn,tn),
 *          sep([sn|tn],[dstg|dsts|dstt|up|vp]), eqsep([dstg|dsts|dstt],[up|vp])
 * @return g 的实际 limb 长度（去除高位零后的长度，至少为 1）
 * @note 极小系数选取规则见 lmmp_gcdext_11_，且按原参数顺序 (u, v) 输出；
 *       un 与 vn 的大小关系任意。所有输出缓冲都在读取完 up 与 vp 之后才写入。
 */
LMMP_API mp_size_t lmmp_gcdext_lehmer_(mp_ptr dstg, mp_ptr dsts, mp_ssize_t* sn, mp_ptr dstt, mp_ssize_t* tn,
    mp_srcptr up, mp_size_t un, mp_srcptr vp, mp_size_t vn);

/**
 * @brief 扩展欧几里得（HGCD 分治，适合长输入）：求 g = gcd([up,un], [vp,vn]) 及满足 s*u + t*v = g 的极小贝祖系数。
 * @param dstg 结果指针（容量至少为 min(un,vn) 个 limb）
 * @param dsts u 的贝祖系数幅度（容量至少为 vn 个 limb；s == 0 时写入 0）
 * @param sn 输出 s 的带符号 limb 长度（符号表示 s 的正负，绝对值为幅度长度）
 * @param dstt v 的贝祖系数幅度（容量至少为 un 个 limb；可为 NULL 表示不需要该系数）
 * @param tn 输出 t 的带符号 limb 长度（dstt == NULL 时忽略，可为 NULL）
 * @param up 第一个无符号整数指针（长度为 un 个 limb）
 * @param un 第一个无符号整数的 limb 长度
 * @param vp 第二个无符号整数指针（长度为 vn 个 limb）
 * @param vn 第二个无符号整数的 limb 长度
 * @warning up!=NULL, un>0, vp!=NULL, vn>0, dstg!=NULL, dsts!=NULL, sn!=NULL,
 *          (dstt==NULL || tn!=NULL), up[un-1]!=0, vp[vn-1]!=0,
 *          sep(dstg,dsts,dstt), sep(sn,tn),
 *          sep([sn|tn],[dstg|dsts|dstt|up|vp]), eqsep([dstg|dsts|dstt],[up|vp])
 * @return g 的实际 limb 长度（去除高位零后的长度，至少为 1）
 * @note 极小系数选取规则见 lmmp_gcdext_11_，且按原参数顺序 (u, v) 输出；
 *       un 与 vn 的大小关系任意。所有输出缓冲都在读取完 up 与 vp 之后才写入。
 */
LMMP_API mp_size_t lmmp_gcdext_hgcd_(mp_ptr dstg, mp_ptr dsts, mp_ssize_t* sn, mp_ptr dstt, mp_ssize_t* tn,
    mp_srcptr up, mp_size_t un, mp_srcptr vp, mp_size_t vn);

/**
 * @brief 扩展欧几里得（通用分发入口）：求 g = gcd([up,un], [vp,vn]) 及满足 s*u + t*v = g 的极小贝祖系数。
 * @param dstg 结果指针（容量至少为 min(un,vn) 个 limb）
 * @param dsts u 的贝祖系数幅度（容量至少为 vn 个 limb；s == 0 时写入 0）
 * @param sn 输出 s 的带符号 limb 长度（符号表示 s 的正负，绝对值为幅度长度）
 * @param dstt v 的贝祖系数幅度（容量至少为 un 个 limb；可为 NULL 表示不需要该系数）
 * @param tn 输出 t 的带符号 limb 长度（dstt == NULL 时忽略，可为 NULL）
 * @param up 第一个无符号整数指针（长度为 un 个 limb）
 * @param un 第一个无符号整数的 limb 长度
 * @param vp 第二个无符号整数指针（长度为 vn 个 limb）
 * @param vn 第二个无符号整数的 limb 长度
 * @warning up!=NULL, un>0, vp!=NULL, vn>0, dstg!=NULL, dsts!=NULL, sn!=NULL,
 *          (dstt==NULL || tn!=NULL), up[un-1]!=0, vp[vn-1]!=0,
 *          sep(dstg,dsts,dstt), sep(sn,tn),
 *          sep([sn|tn],[dstg|dsts|dstt|up|vp]), eqsep([dstg|dsts|dstt],[up|vp])
 * @return g 的实际 limb 长度（去除高位零后的长度，至少为 1）
 * @note vn == 1 时转入 lmmp_gcdext_1_；vn == 2 且 un > 2 时转入 lmmp_gcdext_2_；
 *       两侧长度均达到 GCDEXT_HGCD_THRESHOLD 时使用 HGCD 分治，否则使用 Lehmer 算法。
 *       极小系数按原参数顺序输出，选取规则见 lmmp_gcdext_11_。
 */
LMMP_API mp_size_t lmmp_gcdext_(mp_ptr dstg, mp_ptr dsts, mp_ssize_t* sn, mp_ptr dstt, mp_ssize_t* tn,
    mp_srcptr up, mp_size_t un, mp_srcptr vp, mp_size_t vn);

/**
 * @brief 模逆元（单 limb）：求 u^{-1} mod m
 * @param u 被求逆元数
 * @param m 模数
 * @warning u!=0, m!=0
 * @return 逆元（落在 [0,m)）；m>1 且 gcd(u,m)>1（不存在）时返回 0；m==1 时返回 0（模 1 下逆元为 0）
 */
LMMP_API mp_limb_t lmmp_modinv_ulong_(mp_limb_t u, mp_limb_t m);

/**
 * @brief 模逆元（任意长度）：求 [up,un]^{-1} mod [mp,mn]
 * @param dst 结果指针（长度至少为 mn 个limb）
 * @param up 被求逆元数指针
 * @param un 被求逆元数的 limb 长度
 * @param mp 模数指针
 * @param mn 模数的 limb 长度
 * @warning up!=NULL, un>0, mp!=NULL, mn>0, dst!=NULL, up[un-1]!=0, mp[mn-1]!=0,
 *          sep(dst,[up|mp])
 * @return dst 的实际 limb 长度；0 表示逆元不存在（gcd(u,m)>1）
 * @note 结果落在 [0,m)。mn==1 时约化为标量路径。dst 允许与 up 别名（eqsep）
 */
LMMP_API mp_size_t lmmp_modinv_(mp_ptr dst, mp_srcptr up, mp_size_t un, mp_srcptr mp, mp_size_t mn);

/**
 * @brief 计算单 limb 无符号整数的 Jacobi 符号 (a | b)
 * @param a 分子（无符号单 limb）
 * @param b 分母（正奇数）
 * @warning b>1, b%2==1
 * @return Jacobi 符号值（[-1|0|1]）
 */
LMMP_API int lmmp_jacobi_11_(mp_limb_t a, mp_limb_t b);

/**
 * @brief 计算单 limb 有符号分子的 Jacobi 符号 (a | b)
 * @param a 分子（有符号单 limb）
 * @param b 分母（正奇数）
 * @warning b>1, b%2==1
 * @return Jacobi 符号值（[-1|0|1]）
 */
LMMP_API int lmmp_jacobi_s11_(mp_slimb_t a, mp_limb_t b);

/**
 * @brief 计算双 limb 无符号整数的 Jacobi 符号 ([ap,2] | [bp,2])
 * @param ap 分子指针（长度为 2 个 limb）
 * @param bp 分母指针（长度为 2 个 limb）
 * @warning ap!=NULL, bp!=NULL, bp[0]%2==1, (bp[1]|bp[0]>>1)!=0, (ap[1]|bp[1])!=0
 * @note 支持一方高 limb 为 0 的混合形态，但两输入高 limb 不可同时为 0
 * @return Jacobi 符号值（[-1|0|1]）
 */
LMMP_API int lmmp_jacobi_22_(mp_srcptr ap, mp_srcptr bp);

/**
 * @brief 计算任意长度无符号整数对单 limb 正奇数的 Jacobi 符号 ([ap,an] | b)
 * @param ap 分子指针（长度为 an 个 limb）
 * @param an 分子的 limb 长度
 * @param b 分母（正奇数）
 * @warning ap!=NULL, an>0, b>1, b%2==1
 * @return Jacobi 符号值（[-1|0|1]）
 */
LMMP_API int lmmp_jacobi_1_(mp_srcptr ap, mp_size_t an, mp_limb_t b);

/**
 * @brief 计算任意长度无符号整数对双 limb 正奇数的 Jacobi 符号 ([ap,an] | [bp,2])
 * @param ap 分子指针（长度为 an 个 limb）
 * @param an 分子的 limb 长度
 * @param bp 分母指针（长度为 2 个 limb）
 * @warning ap!=NULL, an>2, ap[an-1]!=0, bp!=NULL, bp[1]!=0, bp[0]%2==1
 * @return Jacobi 符号值（[-1|0|1]）
 */
LMMP_API int lmmp_jacobi_2_(mp_srcptr ap, mp_size_t an, mp_srcptr bp);

/**
 * @brief 计算任意长度无符号整数的 Jacobi 符号（Lehmer 算法）
 * @param ap 分子指针（长度为 an 个 limb）
 * @param an 分子的 limb 长度
 * @param bp 分母指针（长度为 bn 个 limb）
 * @param bn 分母的 limb 长度
 * @warning ap!=NULL, an>0, ap[an-1]!=0, bp!=NULL, bn>0, bp[bn-1]!=0, bp[0]%2==1, (bn>1 || bp[0]>1)
 * @return Jacobi 符号值（[-1|0|1]）
 */
LMMP_API int lmmp_jacobi_lehmer_(mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn);

/**
 * @brief 计算任意长度无符号整数的 Jacobi 符号（hgcd 分治，长输入优选）
 * @param ap 分子指针（长度为 an 个 limb）
 * @param an 分子的 limb 长度
 * @param bp 分母指针（长度为 bn 个 limb）
 * @param bn 分母的 limb 长度
 * @warning ap!=NULL, an>0, ap[an-1]!=0, bp!=NULL, bn>0, bp[bn-1]!=0, bp[0]%2==1, (bn>1 || bp[0]>1)
 * @return Jacobi 符号值（[-1|0|1]）
 */
LMMP_API int lmmp_jacobi_hgcd_(mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn);

/**
 * @brief 计算任意长度无符号整数的 Jacobi 符号（通用分发入口）
 * @param ap 分子指针（长度为 an 个 limb）
 * @param an 分子的 limb 长度
 * @param bp 分母指针（长度为 bn 个 limb）
 * @param bn 分母的 limb 长度
 * @warning ap!=NULL, an>0, ap[an-1]!=0, bp!=NULL, bn>0, bp[bn-1]!=0, bp[0]%2==1, (bn>1 || bp[0]>1)
 * @return Jacobi 符号值（[-1|0|1]）
 */
LMMP_API int lmmp_jacobi_(mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn);

/**
 * @brief 计算两个无符号整数的乘积，对mod取模，商放入 q 中
 * @param a 第一个无符号整数
 * @param b 第二个无符号整数
 * @param q 商的结果指针
 * @param mod 取模数
 * @warning a < mod, b < mod, q!=NULL
 * @return 余数
 */
LMMP_API mp_limb_t lmmp_mulmod_ulong_(mp_limb_t a, mp_limb_t b, mp_limb_t mod, mp_limb_t* q);

/**
 * @brief 计算 base^exp 对 mod 取模
 * @param base 底数
 * @param exp 指数
 * @param mod 模数
 * @warning base<mod, mod>1, mod%2==1
 * @return base^exp 对 mod 取模的结果
 */
LMMP_API mp_hlimb_t lmmp_powmod_uint_odd_(mp_hlimb_t base, mp_limb_t exp, mp_hlimb_t mod);

/**
 * @brief 计算 base^exp 对 mod 取模
 * @param base 底数
 * @param exp 指数
 * @param mod 模数
 * @warning base<mod, mod>1, mod%2==1
 * @return base^exp 对 mod 取模的结果
 */
LMMP_API mp_limb_t lmmp_powmod_ulong_odd_(mp_limb_t base, mp_limb_t exp, mp_limb_t mod);

/**
 * @brief 计算 [bp,n]^[ep,en] mod B^n，并将结果写入 [dst,n]
 * @param dst 结果指针（长度为 n 个limb）
 * @param bp 底数指针
 * @param n 底数的 limb 长度
 * @param ep 指数指针
 * @param en 指数的 limb 长度
 * @warning dst!=NULL, bp!=NULL, ep!=NULL, en>0, n>0, ep[en-1]>0, sep(dst,[bp|ep])
 */
LMMP_API void lmmp_powlo_(mp_ptr dst, mp_srcptr bp, mp_size_t n, mp_srcptr ep, mp_size_t en);

/**
 * @brief 计算 [bp,1]^[ep,en] mod B，并将结果写入 [dst,1]（lmmp_powlo_ 的 1 limb 特化）
 * @param dst 结果指针（长度为 1 个limb）
 * @param bp 底数指针（长度为 1 个limb）
 * @param ep 指数指针
 * @param en 指数的 limb 长度
 * @warning dst!=NULL, bp!=NULL, ep!=NULL, en>0, ep[en-1]>0, sep(dst,[bp|ep])
 * @note 指数为 1 时直接截断取 [bp,1]；单 limb 乘法 mod B 即自然回绕，
 *       全程无归约开销
 */
LMMP_API void lmmp_powlo_1_(mp_ptr dst, mp_srcptr bp, mp_srcptr ep, mp_size_t en);

/**
 * @brief 计算 [bp,2]^[ep,en] mod B^2，并将结果写入 [dst,2]（lmmp_powlo_ 的 2 limb 特化）
 * @param dst 结果指针（长度为 2 个limb）
 * @param bp 底数指针（长度为 2 个limb）
 * @param ep 指数指针
 * @param en 指数的 limb 长度
 * @warning dst!=NULL, bp!=NULL, ep!=NULL, en>0, ep[en-1]>0, sep(dst,[bp|ep])
 * @note 指数为 1 时直接截断取 [bp,2]；乘法与平方均走 longlong.h 的
 *       128 位低位积内联（_umul128to128_），全程无归约开销
 */
LMMP_API void lmmp_powlo_2_(mp_ptr dst, mp_srcptr bp, mp_srcptr ep, mp_size_t en);

/**
 * @brief Montgomery 归约（REDC）：计算 ([tp,2n] + q*[mp,n]) / B^n，其中
 *        q = [tp,n] * [ninv,n] mod B^n，即结果为 [tp,2n] * B^(-n) % [mp,n]
 * @param dst 结果指针（长度为 n 个limb）
 * @param tp 被归约数指针（长度为 2n 个limb）
 * @param ninv -[mp,n]^(-1) mod B^n（长度为 n 个limb）
 * @param mp 模数指针（长度为 n 个limb）
 * @param n 模数的 limb 长度
 * @warning dst!=NULL, tp!=NULL, ninv!=NULL, mp!=NULL, n>0, mp[0]%2==1, mp[n-1]>0,
 *          [ninv,n] == -[mp,n]^(-1) mod B^n, sep(dst,[tp|ninv|mp]), [tp,2n] < B^n*[mp,n]
 * @return 结果最高位（第 n+1 limb 的值，[0|1]），返回值:[dst,n] 即归约结果，且结果 < 2*[mp,n]
 * @note 典型用法（蒙域乘法）：a_m = a*B^n mod m 与 b_m = b*B^n mod m（均 < m）的
 *       全积 [tp,2n] = a_m*b_m 经本函数得 (a*b)*B^n mod m（仍在蒙域），随后若
 *       结果 >= m 再减一次 m 即得 < m 的规范蒙域剩余。
 *       注意：对普通整数 a、b 的全积直接调用得到的是 a*b*B^(-n) mod m（带
 *       Montgomery 缩放因子，条件减法不能将其消去），并非 a*b mod m；如需单次
 *       REDC 完成普通模乘，一操作数取普通域、另一取蒙域：REDC(a*b_m) = a*b mod m
 */
LMMP_API mp_limb_t lmmp_redc_(mp_ptr dst, mp_srcptr tp, mp_srcptr ninv, mp_srcptr mp, mp_size_t n);

/**
 * @brief 计算奇模数模幂 [dst,1] = [bp,1]^[ep,en] % mod
 * @param dst 结果指针（长度为 1 个limb）
 * @param bp 底数指针（长度为 1 个limb）
 * @param ep 指数指针
 * @param en 指数的 limb 长度
 * @param mod 模数
 * @warning dst!=NULL, bp!=NULL, ep!=NULL, en>0, ep[en-1]>0, mod%2==1, mod>1, [bp,1]<mod
 */
LMMP_API void lmmp_powmod_1_(mp_ptr dst, mp_srcptr bp, mp_srcptr ep, mp_size_t en, mp_limb_t mod);

/**
 * @brief 计算奇模数模幂 [dst,2] = [bp,2]^[ep,en] % [mod,2]
 * @param dst 结果指针（长度为 2 个limb）
 * @param bp 底数指针（长度为 2 个limb）
 * @param ep 指数指针
 * @param en 指数的 limb 长度
 * @param mod 模数指针（长度为 2 个limb）
 * @warning dst!=NULL, bp!=NULL, ep!=NULL, mod!=NULL, en>0, ep[en-1]>0, mod[0]%2==1,
 *          mod[1]!=0, [mod,2]>1, [bp,2]<[mod,2]
 */
LMMP_API void lmmp_powmod_2_(mp_ptr dst, mp_srcptr bp, mp_srcptr ep, mp_size_t en, mp_srcptr mod);

/**
 * @brief 计算奇模数模幂 [dst,n] = [bp,n]^[ep,en] % [mp,n]
 * @param dst 结果指针（长度为 n 个limb，规范剩余 < [mp,n]，高位可能为 0）
 * @param bp 底数指针（长度为 n 个limb）
 * @param ep 指数指针
 * @param en 指数的 limb 长度
 * @param mp 模数指针（长度为 n 个limb）
 * @param n 模数的 limb 长度
 * @warning dst!=NULL, bp!=NULL, ep!=NULL, mp!=NULL, en>0, ep[en-1]>0, n>0,
 *          mp[0]%2==1, mp[n-1]>0, [mp,n]>1, [bp,n]<[mp,n], sep(dst,[bp|ep|mp])
 */
LMMP_API void lmmp_powmod_odd_(mp_ptr dst, mp_srcptr bp, mp_srcptr ep, mp_size_t en, mp_srcptr mp, mp_size_t n);

/**
 * @brief 计算任意模数模幂 [dst,n] = [bp,n]^[ep,en] % [mp,n]
 * @param dst 结果指针（长度为 n 个limb，规范剩余 < [mp,n]，高位可能为 0）
 * @param bp 底数指针（长度为 n 个limb）
 * @param ep 指数指针
 * @param en 指数的 limb 长度
 * @param mp 模数指针（长度为 n 个limb，奇偶皆可）
 * @param n 模数的 limb 长度
 * @warning dst!=NULL, bp!=NULL, ep!=NULL, mp!=NULL, en>0, ep[en-1]>0, n>0,
 *          mp[n-1]>0, [mp,n]>1, [bp,n]<[mp,n], sep(dst,[bp|ep|mp])
 */
LMMP_API void lmmp_powmod_(mp_ptr dst, mp_srcptr bp, mp_srcptr ep, mp_size_t en, mp_srcptr mp, mp_size_t n);

/**
 * @brief 计算幂次方需要的limb缓冲区长度 [base,n] ^ exp
 * @param base 底数指针
 * @param n 底数 limb 长度
 * @param exp 指数
 * @warning n>0, base[n-1]!=0, [base,n]>1
 * @return 返回值为 [base,n]^exp 需要的 limb 缓冲区长度（比实际长度多）
 */
LMMP_API mp_size_t lmmp_pow_size_(mp_srcptr base, mp_size_t n, mp_limb_t exp);

/**
 * @brief 计算幂次方需要的limb缓冲区长度 base ^ exp
 * @param base 底数
 * @param exp 指数
 * @warning exp>0, base>=1
 * @return 返回值为 base^exp 需要的 limb 缓冲区长度（比实际长度多）
 */
LMMP_API mp_size_t lmmp_pow_1_size_(mp_limb_t base, mp_limb_t exp);

/**
 * @brief 计算奇数次幂算法 [dst,rn] = [base,n] ^ exp
 * @param dst 结果指针
 * @param rn 结果指针的 limb 缓冲区长度
 * @param base 底数指针
 * @param n 底数指针的 limb 长度
 * @param exp 指数
 * @warning n>0, base[n-1]!=0, sep(dst,base), [base,n]>1, exp>=3, exp%2==1
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_pow_basecase_(mp_ptr dst, mp_size_t rn, mp_srcptr base, mp_size_t n, mp_limb_t exp);

/**
 * @brief 计算幂次方 [dst,rn] = [base,1] ^ exp
 * @param dst 结果指针
 * @param rn 结果指针的 limb 长度
 * @param base 底数（4位无符号整数）
 * @param exp 指数
 * @warning 1<=base<=0xf, exp>0
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_u4_pow_1_(mp_ptr dst, mp_size_t rn, mp_byte_t base, mp_limb_t exp);

/**
 * @brief 计算幂次方 [dst,rn] = [base,1] ^ exp
 * @param dst 结果指针
 * @param rn 结果指针的 limb 长度
 * @param base 底数（8位无符号整数）
 * @param exp 指数
 * @warning 0<base<=0xff, exp>0
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_u8_pow_1_(mp_ptr dst, mp_size_t rn, mp_byte_t base, mp_limb_t exp);

/**
 * @brief 计算幂次方 [dst,rn] = [base,1] ^ exp
 * @param dst 结果指针
 * @param rn 结果指针的 limb 长度
 * @param base 底数（16位无符号整数）
 * @param exp 指数
 * @warning 0<base<=0xffff, exp>0
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_u16_pow_1_(mp_ptr dst, mp_size_t rn, mp_qlimb_t base, mp_limb_t exp);

/**
 * @brief 计算幂次方 [dst,rn] = [base,1] ^ exp
 * @param dst 结果指针
 * @param rn 结果指针的 limb 长度
 * @param base 底数（32位无符号整数）
 * @param exp 指数
 * @warning 0<base<=2^32-1, exp>0
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_u32_pow_1_(mp_ptr dst, mp_size_t rn, mp_hlimb_t base, mp_limb_t exp);

/**
 * @brief 计算幂次方 [dst,rn] = [base,1] ^ exp
 * @param dst 结果指针
 * @param rn 结果指针的 limb 长度
 * @param base 底数（64位无符号整数）
 * @param exp 指数
 * @warning 2^32<=base<=2^64-1, exp>0
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_u64_pow_1_(mp_ptr dst, mp_size_t rn, mp_limb_t base, mp_limb_t exp);

/**
 * @brief 计算幂次方 [dst,rn] = [base,1] ^ exp
 * @param dst 结果指针
 * @param base 底数
 * @param exp 指数
 * @warning base>=1, exp>0
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_pow_1_(mp_ptr dst, mp_size_t rn, mp_limb_t base, mp_limb_t exp);

/**
 * @brief 计算幂次方2比特窗口快速幂算法 [dst,rn] = [base,n] ^ exp
 * @param dst 结果指针
 * @param rn 结果指针的 limb 长度
 * @param base 底数指针
 * @param n 底数指针的 limb 长度
 * @param exp 指数
 * @warning n>0, base[n-1]!=0, sep(dst,base), exp>0
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_pow_win2_(mp_ptr dst, mp_size_t rn, mp_srcptr base, mp_size_t n, mp_limb_t exp);

/**
 * @brief 计算大整数幂 [dst,rn] = [base,n] ^ exp
 * @param dst 结果指针
 * @param rn 结果指针的 limb 长度
 * @param base 底数指针
 * @param n 底数指针的 limb 长度
 * @param exp 指数
 * @warning n>0, base[n-1]!=0, sep(dst,base), exp>0
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_pow_(mp_ptr dst, mp_size_t rn, mp_srcptr base, mp_size_t n, mp_limb_t exp);

/**
 * @brief 计算 Fibonacci 数 F[n]（及 F[n-1]）所需的 limb 缓冲区长度
 * @param n Fibonacci 数列的下标
 * @return 缓冲区长度，比 F[n] 的实际长度多 2-4 个 limb
 */
LMMP_API mp_size_t lmmp_fibonacci_size_(mp_limb_t n);

/**
 * @brief 计算 Fibonacci 数 [dst,rn] = F[n]
 * @param dst 结果指针
 * @param rn dst 的 limb 缓冲区长度
 * @param n Fibonacci 数列的下标
 * @warning dst!=NULL, rn>=lmmp_fibonacci_size_(n)
 * @return F[n] 的实际 limb 长度（n==0 时 返回 0）
 */
LMMP_API mp_size_t lmmp_fibonacci_(mp_ptr dst, mp_size_t rn, mp_limb_t n);

/**
 * @brief 计算 Fibonacci 数对：[dst,rn] = F[n]，[dst2,rn] = F[n-1]
 * @param dst F[n] 结果指针
 * @param dst2 F[n-1] 结果指针
 * @param rn dst 与 dst2 各自的 limb 缓冲区长度
 * @param n Fibonacci 数列的下标
 * @warning dst!=NULL, dst2!=NULL, sep(dst,dst2), rn>=lmmp_fibonacci_size_(n)
 * @return F[n] 的实际 limb 长度（n==0时，返回1）；F[n-1] 的实际长度为ret-(dst2[ret-1]==0)，至多比返回值少1
 */
LMMP_API mp_size_t lmmp_fibonacci2_(mp_ptr dst, mp_ptr dst2, mp_size_t rn, mp_limb_t n);

/**
 * @brief 计算 nPr 排列数的 limb 缓冲区长度
 * @param n 排列数的总数
 * @param r 排列数的选择数
 * @param bits 被修改为 nPr 的2的因子数
 * @warning r<=n, bits!=NULL
 * @return nPr 排列数的 limb 缓冲区长度（比实际长度多）
 */
LMMP_API mp_size_t lmmp_nPr_size_(mp_limb_t n, mp_limb_t r, mp_bitcnt_t* bits);

/**
 * @brief 计算 nPr 排列数的奇数部分
 * @param dst 结果指针
 * @param rn 结果指针的 limb 长度（nPr_size_ 函数的返回值 - bits/LIMB_BITS）
 * @param n 排列数的总数
 * @param r 排列数的选择数
 * @warning 0xffff>=n>=r, dst!=NULL, rn>0
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_odd_nPr_ushort_(mp_ptr dst, mp_size_t rn, mp_qlimb_t n, mp_qlimb_t r);

/**
 * @brief 计算 nPr 排列数的奇数部分
 * @param dst 结果指针
 * @param rn 结果指针的 limb 长度（nPr_size_ 函数的返回值 - bits/LIMB_BITS）
 * @param n 排列数的总数
 * @param r 排列数的选择数
 * @warning 0xffff<n<=0xffffffff, r<=n, dst!=NULL, rn>0
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_odd_nPr_uint_(mp_ptr dst, mp_size_t rn, mp_hlimb_t n, mp_hlimb_t r);

/**
 * @brief 计算 nPr 排列数的奇数部分
 * @param dst 结果指针
 * @param rn 结果指针的 limb 长度（nPr_size_ 函数的返回值 - bits/LIMB_BITS）
 * @param n 排列数的总数
 * @param r 排列数的选择数
 * @warning n>=r, dst!=NULL, rn>0
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_odd_nPr_ulong_(mp_ptr dst, mp_size_t rn, mp_limb_t n, mp_limb_t r);

/**
 * @brief 计算 nPr 排列数 ( nPr = n! / (n-r)! )
 * @param dst 结果指针
 * @param bits nPr 的2的因子数
 * @param rn 结果指针的 limb 长度
 * @param n 排列数的总数
 * @param r 排列数的选择数
 * @warning n>=r, dst!=NULL, rn>0
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_nPr_(mp_ptr dst, mp_bitcnt_t bits, mp_size_t rn, mp_limb_t n, mp_limb_t r);

/**
 * @brief 计算 n! 阶乘的 limb 缓冲区长度
 * @param n 阶乘的阶数
 * @param bits 被修改为 n! 的2的因子数
 * @warning bits!=NULL
 * @return n! 阶乘的 limb 缓冲区长度（比实际长度多）
 */
LMMP_API mp_size_t lmmp_factorial_size_(mp_hlimb_t n, mp_bitcnt_t* bits);

/**
 * @brief 计算 n! 阶乘的奇数部分
 * @param dst 结果指针
 * @param rn 结果指针的 limb 长度（factorial_size_ 函数的返回值 - bits/LIMB_BITS）
 * @param n 阶乘的阶数
 * @warning n>0xffff, dst!=NULL, rn>0
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_odd_factorial_uint_(mp_ptr dst, mp_size_t rn, mp_hlimb_t n);

/**
 * @brief 计算 n! 阶乘
 * @param dst 结果指针
 * @param bits n! 的2的因子数
 * @param rn 结果指针的 limb 长度
 * @param n 阶乘的阶数
 * @warning dst!=NULL, rn>0
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_factorial_(mp_ptr dst, mp_bitcnt_t bits, mp_size_t rn, mp_hlimb_t n);

/**
 * @brief 计算 n!! 双阶乘的 limb 缓冲区长度
 * @param n 双阶乘的阶数
 * @param bits 被修改为 n!! 的2的因子数
 * @warning bits!=NULL
 * @return n!! 双阶乘的 limb 缓冲区长度
 */
LMMP_API mp_size_t lmmp_2factorial_size_(mp_hlimb_t n, mp_bitcnt_t* bits);

/**
 * @brief 计算 n!! 双阶乘
 * @param dst 结果指针
 * @param bits n!! 的2的因子数
 * @param rn 结果指针的 limb 长度
 * @param n 双阶乘的阶数
 * @warning dst!=NULL, rn>0
 * @note 0的双阶乘为1，n为偶数时，n!!=2*4*...*n，n为奇数时，n!!=1*3*...*n
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_2factorial_(mp_ptr dst, mp_bitcnt_t bits, mp_size_t rn, mp_hlimb_t n);

/**
 * @brief 计算hyper阶乘的 limb 缓冲区长度
 * @param n hyper阶乘的阶数
 * @param bits 被修改为 hyper阶乘的2的因子数
 * @warning bits!=NULL
 * @return hyper阶乘的 limb 缓冲区长度
 */
LMMP_API mp_size_t lmmp_hyperfac_size_(mp_qlimb_t n, mp_bitcnt_t* bits);

/**
 * @brief 计算hyper阶乘（k^k累乘至n）
 * @param dst 结果指针
 * @param bits hyper阶乘的2的因子数
 * @param rn 结果指针的 limb 长度
 * @param n hyper阶乘的阶数
 * @warning dst!=NULL, rn>0
 * @return dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_hyperfac_(mp_ptr dst, mp_bitcnt_t bits, mp_size_t rn, mp_qlimb_t n);

/**
 * @brief 计算super阶乘的 limb 缓冲区长度
 * @param n super阶乘的阶数
 * @param bits 被修改为 super阶乘的2的因子数
 * @warning bits!=NULL
 * @return super阶乘的 limb 缓冲区长度
 */
LMMP_API mp_size_t lmmp_superfac_size_(mp_qlimb_t n, mp_bitcnt_t* bits);

/**
 * @brief 计算super阶乘（k!累乘至n）
 * @param dst 结果指针
 * @param bits super阶乘的2的因子数
 * @param rn 结果指针的 limb 长度
 * @param n super阶乘的阶数
 * @warning dst!=NULL, rn>0
 * @return dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_superfac_(mp_ptr dst, mp_bitcnt_t bits, mp_size_t rn, mp_qlimb_t n);

/**
 * @brief 计算质数阶乘的 limb 缓冲区长度
 * @param n 质数阶乘的阶数
 * @return 质数阶乘的 limb 缓冲区长度
 */
LMMP_API mp_size_t lmmp_primefac_size_(mp_hlimb_t n);

/**
* @brief 计算质数阶乘（不超过n的质数累乘）
* @param dst 结果指针
* @param rn 结果指针的 limb 长度
* @param n 质数阶乘的阶数
* @warning dst!=NULL, rn>0
* @return dst 的实际 limb 长度
*/
LMMP_API mp_size_t lmmp_primefac_(mp_ptr dst, mp_size_t rn, mp_hlimb_t n);

/**
 * @brief 计算 nCr 组合数的 limb 缓冲区长度
 * @param n 组合数的总数
 * @param r 组合数的选择数
 * @param bits 被修改为 nCr 的2的因子数
 * @warning r<=n/2, bits!=NULL
 * @return nCr 组合数的 limb 缓冲区长度（比实际长度多 1-2 个 limb）
 */
LMMP_API mp_size_t lmmp_nCr_size_(mp_hlimb_t n, mp_hlimb_t r, mp_bitcnt_t* bits);

/**
 * @brief 计算 nCr 组合数的奇数部分
 * @param dst 结果指针
 * @param rn 结果指针的 limb 长度
 * @param n 组合数的总数
 * @param r 组合数的选择数
 * @return 返回 dst 的实际 limb 长度
 * @warning r<=n/2, n<=0xffff, dst!=NULL, rn>0
 */
LMMP_API mp_size_t lmmp_odd_nCr_ushort_(mp_ptr dst, mp_size_t rn, mp_qlimb_t n, mp_qlimb_t r);

/**
 * @brief 计算 nCr 组合数的奇数部分
 * @param dst 结果指针
 * @param rn 结果指针的 limb 长度
 * @param n 组合数的总数
 * @param r 组合数的选择数
 * @return 返回 dst 的实际 limb 长度
 * @warning r<=n/2, 0xffff<n, dst!=NULL, rn>0
 */
LMMP_API mp_size_t lmmp_odd_nCr_uint_(mp_ptr dst, mp_size_t rn, mp_hlimb_t n, mp_hlimb_t r);

/**
 * @brief 计算 nCr 组合数 ( nCr = n! / (r!(n-r)!) )
 * @param dst 结果指针
 * @param bits nCr 的2的因子数
 * @param rn 结果指针的 limb 长度
 * @param n 组合数的总数
 * @param r 组合数的选择数
 * @return 返回 dst 的实际 limb 长度
 * @warning r<=n/2, n<=0xffffffff, dst!=NULL, rn>0
 */
LMMP_API mp_size_t lmmp_nCr_(mp_ptr dst, mp_bitcnt_t bits, mp_size_t rn, mp_hlimb_t n, mp_hlimb_t r);

/**
 * @brief 计算多项式系数的 limb 缓冲区长度
 * @param r 需要计算的系数的数组
 * @param m 系数的个数
 * @param n 输出变量，将会被修改为 r[i] 的总和，即r1+r2+...+rm
 * @return 多项式系数的 limb 缓冲区长度（比实际长度多 1-2 个 limb）
 * @note 多项式系数为 ( r1+r2+...+rm )! / ( r1! * r2! * ... * rm!)
 * @warning 我们使用 mp_limb_t* n 来同时计算 r[i] 的总和，因为 n 可能超过 0xffffffff。
 *          我们预计算 n，这不仅可以作为后续多项式系数函数的参数传入。
 *          同时也请调用者注意判断 n 是否超过了 0xffffffff
 *          这是 lmmp_multinomial_ 函数的限制。
 */
LMMP_API mp_size_t lmmp_multinomial_size_(const mp_hlimb_t* r, mp_hlimb_t m, mp_limb_t* n);

/**
 * @brief 计算多项式系数
 * @param dst 结果指针
 * @param rn 结果指针的 limb 长度
 * @param n r[i] 的总和
 * @param r 需要计算的系数的数组
 * @param m 系数的个数
 * @warning m>1, n>0
 * @note 多项式系数为 ( r1+r2+...+rm )! / ( r1! * r2! * ... * rm!)
 * @return 返回 dst 的实际 limb 长度
 */
LMMP_API mp_size_t lmmp_multinomial_(mp_ptr dst, mp_size_t rn, mp_hlimb_t n, const mp_hlimb_t* r, mp_hlimb_t m);

/**
 * @brief 计算等差数列乘积 x(x+m)...(x+n*m)的 limb 缓冲区长度
 * @param x 首项
 * @param n 等差数列共n+1项
 * @param m 公差
 * @warning x>0, m>1, n>0, x+n*m<=0xffffffff
 * @return 等差数列乘积的 limb 缓冲区长度（比实际长度多 1-2 个 limb）
 */
LMMP_API mp_size_t lmmp_arith_seqprod_size_(mp_hlimb_t x, mp_hlimb_t n, mp_hlimb_t m);

/**
 * @brief 计算等差数列乘积 x(x+m)...(x+n*m)
 * @param dst 结果指针
 * @param rn 结果指针的 limb 长度
 * @param x 首项
 * @param n 等差数列共n+1项
 * @param m 公差（大于1）
 * @warning x>0, m>1, n>0, dst!=NULL, rn>0, x+n*m<=0xffffffff
 * @return 结果的实际的 limb 缓冲区长度
 */
LMMP_API mp_size_t lmmp_arith_seqprod_(mp_ptr dst, mp_size_t rn, mp_hlimb_t x, mp_hlimb_t n, mp_hlimb_t m);

/**
 * @brief 就地除尽 [np,*nn] 中的单 limb 因子 d
 * @param np 被除数，成功时写入商
 * @param nn 输入 limb 长度，成功时写入商的实际长度
 * @param d 要剥离的因子
 * @warning np!=NULL, nn!=NULL, *nn>0, d>1
 * @note 被除数为零或不能整除时，np 和 *nn 保持不变。
 * @return 剥离的因子个数
 */
LMMP_API mp_size_t lmmp_remove_1_(mp_ptr np, mp_size_t* nn, mp_limb_t d);

/**
 * @brief 就地除尽 [np,*nn] 中的因子 [dp,dn]
 * @param np 被除数，成功时写入商
 * @param nn 输入 limb 长度，成功时写入商的实际长度
 * @param dp 要剥离的因子
 * @param dn 因子的 limb 长度
 * @warning np!=NULL, nn!=NULL, *nn>0, dp!=NULL, dn>0, [dp,dn]>1
 * @note 被除数为零或不能整除时，np 和 *nn 保持不变。
 * @return 剥离的因子个数
 */
LMMP_API mp_size_t lmmp_remove_(mp_ptr np, mp_size_t* nn, mp_srcptr dp, mp_size_t dn);

/**
 * @brief 计算算术平方根 floor(sqrt(a))
 * @param a 被开方数
 * @return floor(sqrt(a))
 */
LMMP_API mp_limb_t lmmp_sqrt_ulong_(mp_limb_t a);

/**
 * @brief 计算算术平方根 floor(sqrt(x))
 * @param dstr 余数指针（1个limb）
 * @param x 被开方数
 * @warning x>=B/4, dstr!=NULL
 * @note [dstr,1]=sqrtrem(x), return floor(sqrt(x))
 * @return floor(sqrt(x))
 */
LMMP_API mp_limb_t lmmp_sqrt_1_(mp_ptr dstr, mp_limb_t x);

/**
 * @brief 计算算术平方根 floor(sqrt([numa,2]))
 * @param dstr 余数指针（2个limb）
 * @param numa 被开方数指针
 * @warning numa[1]>=B/4, dstr!=NULL, numa!=NULL, eqsep(dstr,numa)
 * @note return: floor(sqrt([numa,2])), [dstr,2]=remainder
 * @return floor(sqrt([numa,2]))
 */
LMMP_API mp_limb_t lmmp_sqrt_2_(mp_ptr dstr, mp_srcptr numa);

/**
 * @brief 计算算术平方根 floor(sqrt([numa,3]))
 * @param dsts 结果指针（2个limb）
 * @param dstr 余数指针（3个limb，最高位补零），传 NULL 表示不计算余数
 * @param numa 被开方数指针
 * @warning numa[2]>=B/4, dsts!=NULL, numa!=NULL, eqsep(dsts,numa), eqsep(dstr,numa)
 * @note [dstr,3] = [numa,3] - [dsts,2]^2 <= 2*[dsts,2]
 */
LMMP_API void lmmp_sqrt_3_(mp_ptr dsts, mp_ptr dstr, mp_srcptr numa);

/**
 * @brief 计算算术平方根 floor(sqrt([numa,4]))
 * @param dsts 结果指针（2个limb）
 * @param dstr 余数指针（3个limb），传 NULL 表示不计算余数
 * @param numa 被开方数指针
 * @warning numa[3]>=B/4, dsts!=NULL, numa!=NULL, eqsep(dsts,numa), eqsep(dstr,numa)
 * @note [dstr,3] = [numa,4] - [dsts,2]^2 <= 2*[dsts,2]
 */
LMMP_API void lmmp_sqrt_4_(mp_ptr dsts, mp_ptr dstr, mp_srcptr numa);

/**
 * @brief 计算算术平方根 floor(sqrt([numa,2*ns]))
 * @param dst 结果指针（ns个limb）
 * @param numa 被开方数指针（2*ns个limb，且会被修改，若计算余数，余数存储在[numa,ns+1]中）
 * @param ns 结果指针的 limb 长度
 * @param tp 临时指针（3*ns/2+1个limb）
 * @param calr 是否计算余数（0表示不计算余数，1表示计算余数）
 * @warning numa[2*ns-1]>=B/4, dst!=NULL, numa!=NULL, tp!=NULL, sep(dst,numa,tp)
 * @note 即使输入calr=0，numa也会被修改，如果calr=1，则[numa,ns+1]将会储存余数。
 */
LMMP_API void lmmp_sqrt_divide_(mp_ptr dst, mp_ptr numa, mp_size_t ns, mp_ptr tp, int calr);

/**
 * @brief 计算逆平方根的定点下近似：记 I=floor(sqrt(B^(2*ns+na)/[numa,na]))，
 *        则 [dstis,ns+1] 满足 I-1 <= [dstis,ns+1] <= I，且 dstis[ns]=1
 * @param dstis 目标数组
 * @param ns dstis数组的 limb 长度为 ns+1
 * @param numa 输入数组
 * @param na numa数组的 limb 长度
 * @warning ns>=3, na>0, ns>=na（否则语义变化，见@note）, numa[na-1]>=B/4,
 *          dstis!=NULL, numa!=NULL, sep(dstis,numa)
 * @note 结果是 I 的至多低估 1 的下近似，绝不高估；随机输入实测几乎恒等于 I，
 *       仅当 I 邻近 B^ns 或 2*B^ns 的构造输入（如 [numa,na]=B^na/4、B^na-1 等）
 *       会得到 I-1。
 *       恒有 dstis[ns]=1，即结果落在 [B^ns, 2*B^ns) 内。
 *       当 ns<na 时语义不同：仅使用 numa 的最高 ns 个 limb（记为 a_top），
 *       结果变为 floor(sqrt(B^(3*ns)/a_top))-[0|1]，与 I 相差 B^((ns-na)/2) 倍。
 */
LMMP_API void lmmp_invsqrt_newton_(mp_ptr dstis, mp_size_t ns, mp_srcptr numa, mp_size_t na);

/**
 * @brief 计算近似平方根 [dsts,nf+na/2+1]=[floor|round](sqrt([numa,na]*B^(2*nf)))
 * @param dsts 目标数组（长度为 nf+na/2+1 个limb）
 * @param numa 输入数组（长度为 na 个limb）
 * @param na numa数组的 limb 长度
 * @param nf 精度因子
 * @warning na>0, nf>=2, nf+na/2+1>=na, dsts!=NULL, numa!=NULL, eqsep(dsts,numa)
 * @note 设 x = sqrt([numa,na]*B^(2*nf))（实数），round 为四舍五入（恰为 1/2 时进位），
 *       则结果恰为 round(x-eps)，其中 0 <= eps < 2^-31（na 为奇数）或 2^-63（na 为偶数）。
 *       eps 非负，故结果绝不超过 round(x)；仅当 x 的小数部分落在 [1/2, 1/2+eps)
 *       时得到 floor(x) 而非 floor(x)+1（随机输入下概率 < 2^-30），此即
 *       [floor|round] 的确切含义。
 */
LMMP_API void lmmp_sqrt_newton_(mp_ptr dsts, mp_srcptr numa, mp_size_t na, mp_size_t nf);

/**
 * @brief 计算 [numa,na] * B^(2*nf) 的平方根和余数
 * @param dsts 平方根结果输出指针（长度为 nf+na/2+1 个limb）
 * @param dstr 余数结果输出指针（NULL表示不计算余数）
 * @param numa 源操作数指针（长度为 na 个limb）
 * @param na 操作数的 limb 长度
 * @param nf 精度因子
 * @note if (dstr != NULL) {
 *           [dsts,nf+na/2+1], [dstr,nf+na/2+1] = sqrtrem([numa,na]*B^(2*nf))
 *       } else {
 *           if (nf == 0) {
 *               [dsts,na/2+1] = floor(sqrt([numa,na]))
 *           } else {
 *               [dsts,nf+na/2+1] = [floor|round](sqrt([numa,na]*B^(2*nf)))
 *           }
 *       }
 * @attention 如你需要精确的floor(sqrt(x))语义，请确保nf==0
 * @warning na>0, numa[na-1]!=0, eqsep(dsts,numa), eqsep(dstr,numa)
 */
LMMP_API void lmmp_sqrt_(mp_ptr dsts, mp_ptr dstr, mp_srcptr numa, mp_size_t na, mp_size_t nf);

/**
 * @brief 计算算数立方根 floor(cbrt(n))
 * @param n 被开方数
 * @return floor(cbrt(n))
 * @warning n>0
 * @note 使用Chebyshev估计，当n较大时，此算法更占优势
 */
LMMP_API mp_limb_t lmmp_cbrt_chebyshev_(mp_limb_t n);

/**
 * @brief 计算算数立方根 floor(cbrt(n))
 * @param n 被开方数
 * @return floor(cbrt(n))
 * @note 会依据n的大小，选择合适的算法
 */
LMMP_API mp_limb_t lmmp_cbrt_ulong_(mp_limb_t n);

/**
 * @brief 计算算数立方根 floor(cbrt(a0+a1*B+a2*B^2))
 * @param a0 低位 limb
 * @param a1 中位 limb
 * @param a2 高位 limb
 * @warning a1和a2应至少有一个大于0
 * @note a2可以为0，但a1需要大于0，即这个数至少应有65个bit
 * @return floor(cbrt(a0+a1*B+a2*B^2))
 */
LMMP_API mp_limb_t lmmp_cbrt_3_(mp_limb_t a0, mp_limb_t a1, mp_limb_t a2);

/**
 * @brief 计算算术立方根 floor(cbrt([numa,na]))
 * @param dst 结果指针（2个limb）
 * @param numa 被开方数指针
 * @param na 被开方数的 limb 长度
 * @warning 3<na<=6, numa[na-1]!=0, dst!=NULL, numa!=NULL, sep(dst,numa)
 */
LMMP_API void lmmp_cbrt_6_(mp_ptr dst, mp_srcptr numa, mp_size_t na);

/**
 * @brief 计算算术立方根 [dst,2] = floor(cbrt([numa,6]))
 * @param dst 结果指针（2个limb）
 * @param numa 被开方数指针（6个limb，会被修改；返回时 [numa,5] 储存余数，即[numa,6] - [dst,2]^3）
 * @param tp 临时指针（至少8个limb）
 * @warning numa[5]>=0x6000000000000000, dst!=NULL, numa!=NULL, tp!=NULL, sep(dst,numa,tp)
 * @note cbrt_6_ 的 na==6 快速路径；余数是修正循环的副产物，无需额外计算。
 */
LMMP_API void lmmp_cbrt_6_fast_(mp_ptr dst, mp_ptr numa, mp_ptr tp);

/**
 * @brief 计算算术立方根 floor(cbrt([numa,3*ns]))
 * @param dst 结果指针（ns个limb）
 * @param numa 被开方数指针（3*ns个limb，且会被修改，若计算余数，余数存储在[numa,2*ns+1]中）
 * @param ns 结果指针的 limb 长度
 * @param tp 临时指针（6*ns+4个limb）
 * @param calr 是否计算余数（0表示不计算余数，1表示计算余数）
 * @warning numa[3*ns-1]>=0x6000000000000000, dst!=NULL, numa!=NULL, tp!=NULL, sep(dst,numa,tp)
 * @note 即使输入calr=0，numa也会被修改，如果calr=1，则[numa,2*ns+1]将会储存余数。
 */
LMMP_API void lmmp_cbrt_divide_(mp_ptr dst, mp_ptr numa, mp_size_t ns, mp_ptr tp, int calr);

/**
 * @brief 计算逆立方根的定点下近似：记 I=floor(cbrt(B^(3*ns+na)/[numa,na]))，
 *        则 [dstis,ns+1] 满足 I-1 <= [dstis,ns+1] <= I，且 dstis[ns]>=1
 * @param dstis 目标数组（长度为 ns+1 个limb）
 * @param ns dstis数组的 limb 长度为 ns+1
 * @param numa 输入数组
 * @param na numa数组的 limb 长度
 * @warning ns>=3, na>0, ns>=na, numa[na-1]>=B/8 (0x2000000000000000),
 *          dstis!=NULL, numa!=NULL, sep(dstis,numa)
 * @note 结果是 I 的至多低估 1 的下近似，绝不高估；随机输入实测几乎恒等于 I，
 *       仅当 I 邻近 B^ns 或 2*B^ns 的构造输入（如 [numa,na]=B^na-1、B^na/8
 *       等）会得到 I-1。
 *       恒有 dstis[ns]>=1，即结果落在 [B^ns, 2*B^ns] 内。
 *       当 ns<na 时语义不同：仅使用 numa 的最高 ns 个 limb（记为 a_top），
 *       结果变为 floor(cbrt(B^(4*ns)/a_top))-[0|1]，与 I 相差 B^((ns-na)/3) 倍。
 */
LMMP_API void lmmp_invcbrt_newton_(mp_ptr dstis, mp_size_t ns, mp_srcptr numa, mp_size_t na);

/**
 * @brief 计算近似立方根 [dsts,na/3+nf+1]=[floor|round](cbrt([numa,na]*B^(3*nf)))，
 *        输入须已归一化：na ≡ 0 (mod 3) 且顶 limb >= B/8
 * @param dsts 目标数组（长度至少 na/3+nf+1 个limb）
 * @param numa 输入数组（长度为 na 个limb，已 3 对齐归一化）
 * @param na numa数组的 limb 长度（3 的倍数）
 * @param nf 精度因子
 * @warning na>0, na%3==0, numa[na-1]>=B/8, nf>=2, 3*nf>=2*na+3, dsts!=NULL,
 *          numa!=NULL, sep(dsts,numa)
 * @note 设 x = cbrt([numa,na]*B^(3*nf))（实数），round 为四舍五入（恰为 1/2 时进位），
 *       则结果恰为 round(x-eps)，其中 0 <= eps < 2^-62。eps 非负，故结果绝不超过
 *       round(x)；仅当 x 的小数部分落在 [1/2, 1/2+eps) 时得到 floor(x) 而非
 *       floor(x)+1（随机输入下概率 < 2^-62），此即 [floor|round] 的确切含义。
 */
LMMP_API void lmmp_cbrt_newton_(mp_ptr dsts, mp_srcptr numa, mp_size_t na, mp_size_t nf);

/**
 * @brief 计算 [numa,na] * B^(3*nf) 的立方根和余数
 * @param dsts 立方根结果输出指针（缓冲区长度至少 nf+na/3+3 个limb）
 * @param dstr 余数结果输出指针（缓冲区长度至少 2*(nf+na/3)+3 个limb，NULL 表示不计算余数）
 * @param numa 源操作数指针（长度为 na 个limb）
 * @param na 操作数的 limb 长度
 * @param nf 精度因子
 * @warning na>0, numa[na-1]!=0, eqsep(dsts,numa), eqsep(dstr,numa)
 * @note if (dstr != NULL) {
 *           [dsts],[dstr] = cbrtrem([numa,na]*B^(3*nf))，即精确 floor 立方根
 *           与余数 [numa,na]*B^(3*nf) - [dsts]^3（长度 2*ns+1，ns 为根长）
 *       } else {
 *           if (nf == 0) {
 *               [dsts] = floor(cbrt([numa,na]))
 *           } else {
 *               [dsts] = [floor|round](cbrt([numa,na]*B^(3*nf)))
 *           }
 *       }
 * @attention 如你需要精确的floor(cbrt(x))语义，请确保nf==0或传入dstr
 */
LMMP_API void lmmp_cbrt_(mp_ptr dsts, mp_ptr dstr, mp_srcptr numa, mp_size_t na, mp_size_t nf);

/**
 * @brief 计算 floor(n^(1/root))
 * @param n 被开方数
 * @param root 开方次数
 * @return floor(n^(1/root))
 * @note root=0时，返回0
 */
LMMP_API mp_limb_t lmmp_nthroot_ulong_(mp_limb_t n, mp_limb_t root);

/**
 * @brief 计算 lmmp_nthroot_ 所需的 tp 缓冲区长度（任意长度输入入口）
 * @param na 被开方数的 limb 长度
 * @param root 开方次数
 * @return tp 至少需要的 limb 数
 * @warning na>0, root>=4, root<=2^56
 */
LMMP_API mp_size_t lmmp_nthroot_size_(mp_size_t na, mp_limb_t root);

/**
 * @brief 计算算术根 [dsts,nr] = floor([numa,na]^(1/root))（任意 na/任意顶 limb）
 * @param dsts 结果指针（nr = ceil(na/root) 个 limb，顶 limb 恒非零）
 * @param dstr 余数结果输出指针（(root-1)*nr+1 个 limb，NULL 表示不计算余数）
 * @param numa 被开方数指针（只读）
 * @param na 被开方数的 limb 长度
 * @param root 开方次数
 * @param tp 临时区（至少 lmmp_nthroot_size_(na,root) 个 limb）
 * @warning na>0, numa[na-1]!=0, root>=4, root<=2^56, sep(dsts,dstr,numa,tp)
 * @note 任意长度输入的统一入口，恒为精确 floor 语义（dstr=NULL 不牺牲
 *       精度，与 lmmp_cbrt_/lmmp_sqrt_ 的 [floor|round] 口径不同）。
 *       对虚拟 Ã = A·2^root 求根后纯移位恢复 S（嵌套 floor 恒等式）：
 *       log2/exp2 128bit 定点种子 + 位窗牛顿精化（层成本 M(e2/64) 与
 *       root 解耦）+ 认证式窗口探针/全幂端点修正。root=4 走
 *       sqrt∘sqrt 专用路线（嵌套 floor 恒等式，余数由两级 sqrtrem
 *       代数展开）。ns<=1 域分派至 lmmp_nthroot_ulong_。
 */
LMMP_API void lmmp_nthroot_(mp_ptr dsts, mp_ptr dstr, mp_srcptr numa, mp_size_t na, mp_limb_t root, mp_ptr tp);

/**
 * @brief 判断单个 64 位无符号整数是否为完全平方数
 * @param x 输入整数（允许 x==0）
 * @return 为完全平方数返回 true，否则返回 false
 */
LMMP_API bool lmmp_perfsqr_ulong_(mp_limb_t x);

/**
 * @brief 判断 2 limb 整数 lo + hi*B 是否为完全平方数
 * @param lo 低位 limb
 * @param hi 高位 limb
 * @warning hi>0
 * @return 为完全平方数返回 true，否则返回 false
 */
LMMP_API bool lmmp_perfsqr_2_(mp_limb_t lo, mp_limb_t hi);

/**
 * @brief 判断 [p,n] 是否为完全平方数，可同时返回平方根
 * @param root 根的输出缓冲区，长度为 n/2+1 个 limb，仅判定时可为 NULL
 * @param p 输入指针
 * @param n 输入的 limb 长度
 * @warning p!=NULL, n>0, p[n-1]>0, if(root!=NULL) sep(root,p)
 * @note 返回 true 时根的高位补零。返回 false 时 root 的内容未指定。
 * @return 为完全平方数返回 true，否则返回 false
 */
LMMP_API bool lmmp_perfsqr_root_(mp_ptr root, mp_srcptr p, mp_size_t n);

/**
 * @brief 判断单个 64 位无符号整数是否为完美幂
 * @param x 输入整数
 * @warning x>1
 * @return 为完美幂返回 true，否则返回 false
 */
LMMP_API bool lmmp_perfpow_ulong_(mp_limb_t x);

/**
 * @brief 判断 2 limb 整数 lo + hi*B 是否为完美幂
 * @param lo 低位 limb
 * @param hi 高位 limb
 * @warning hi>0
 * @return 为完美幂返回 true，否则返回 false
 */
LMMP_API bool lmmp_perfpow_2_(mp_limb_t lo, mp_limb_t hi);

/**
 * @brief 判断 [p,n] 是否为完美幂，可选求最大幂次及对应底数 [dst,*dn]
 * @param dst 底数输出指针（容量至少 (n+1)/2 个 limb；可为 NULL，仅当 find_max 为 true 且返回值 > 0 时写入）
 * @param dn 底数实际 limb 长度输出指针（dst != NULL 时不得为 NULL；返回值为 0 时不修改）
 * @param p 输入指针
 * @param n 输入的 limb 长度
 * @param find_max true 表示求最大幂次（及可选底数）；false 表示命中任意幂次即短路返回
 * @warning p!=NULL, n>0, p[n-1]>0, [p,n]>1, (dst==NULL || (find_max && dn!=NULL)), eqsep(dst,p)
 * @note find_max 为 false 时，返回非 0 仅保证 [p,n] 是该幂次的整数幂，不保证幂次最大。
 * @return 若为完美幂返回幂次 k>=2（find_max 为 true 时保证最大），否则返回 0 且不修改 dst 与 *dn
 */
LMMP_API mp_limb_t lmmp_perfpow_root_(mp_ptr dst, mp_size_t* dn, mp_srcptr p, mp_size_t n, bool find_max);

#ifdef __cplusplus
}
#endif // __cplusplus

#endif // LMMP_NUMTH_H
