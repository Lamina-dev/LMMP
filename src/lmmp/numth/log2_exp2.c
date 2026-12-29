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

#include "numth/log2_exp2.h"

#include "impl/lmmp_macro.h"
#include "impl/longlong.h"

/*
    记 B = 2^64，x 为 [0,1) 上的小数（64bit 或 128bit 定点），本文件计算
    log2(1+x) 与 2^x - 1 的定点值。结构为“未居中查表约简 + 平移 Chebyshev
    截断多项式 + 128bit 渐进精度尾部”：

      log2(1+x) = L[i] + log2(1+u)，u = xl/(2^k*(32+i)) < 2^-5
      2^x - 1   = Q + (1+Q)*(2^t - 1)，Q = 2^(i/128) - 1，t < 2^-7

    设计要点：
    1. 未居中区间 [0, h] 上的平移 Chebyshev 截断多项式与中点对称区间
       具有相同项数（log2 9/18 项，exp2 6/11 项），且奇偶拆分后系数
       仍全为正，同时完全消除 neg/cmov/下溢钳位与 mid - xl 减法；
       常数项 p0 远低于输出预算直接丢弃。
    2. lg2_LR32 合并为 32 字节对齐结构体（L 存 2 limb floor 以居中于
       floor 契约，R 预左移 5 位存 2 limb round，i=0 钳位为 2^128-1），
       零跨缓存行，单次冷调用仅 1 次 D-cache 缺失，并消去 log2_64 的
       i==0 分支/shldq 与 log2_128 的 xls 左移；xp2_T8 离线预舍入为
       2 limb，零跨行并省去运行时 T8[0]>>63。
    3. 128bit 级数高阶尾部降为 64bit 单 limb（log2 m=15..18；exp2
       m=8..11 左移 19 bit）；头部用无交叉和进位检查、无舍入位的 3 乘法
       floor hi128（umul128_tohi128_f；链内乘子前导零 >= 10，交叉和
       恒 < 2^128）。求值策略采用混合形态：log2_128 用 7 步全展开交错
       Horner（x64 零额外存栈、体积更小），exp2_128 用 2 级 Estrin
       （含 2 乘法平方 usqr128_tohi128_f，双编译器均更快）。
    4. exp2_128 终步复用 T16*T8 与 S 已算出的 64 bit 保护 limb，以
       192 bit 合成 q + S + (q_hi * S_hi)>>64 后再舍入至 128 bit，
       零额外乘法确保严格 |e| <= 2 ulp。

    常量表由纯整数高精度脚本离线生成（scripts/lmmp/gen_log2_exp2.py），
    接口承诺 |e| <= 2 ulp（相对于 floor 真值）。
*/

__extension__ typedef __uint128_t lg2_u128_t;

typedef struct {
    uint64_t L[2];
    uint64_t R[2];
} lg2_lr_t;

/* L = floor(log2(1+i/32)*2^128)，R = (i==0 ? 2^128-1 : round(2^133/(32+i)))，32B/行零跨行 */
_Alignas(64) static const lg2_lr_t lg2_LR32[32] = {
    {{0x0000000000000000ull, 0x0000000000000000ull}, {0xffffffffffffffffull, 0xffffffffffffffffull}},
    {{0x9b03784b5be08490ull, 0x0b5d69bac77ec398ull}, {0x83e0f83e0f83e0f8ull, 0xf83e0f83e0f83e0full}},
    {{0xcc53826144575ac3ull, 0x1663f6fac913167cull}, {0xf0f0f0f0f0f0f0f1ull, 0xf0f0f0f0f0f0f0f0ull}},
    {{0x4f78dfa14aa5157aull, 0x2118b119b4f3c72cull}, {0xa0ea0ea0ea0ea0eaull, 0xea0ea0ea0ea0ea0eull}},
    {{0x401624140d175ba2ull, 0x2b803473f7ad0f3full}, {0x38e38e38e38e38e4ull, 0xe38e38e38e38e38eull}},
    {{0xc23d9780306c696aull, 0x359ebc5b69d927dfull}, {0x60dd67c8a60dd67dull, 0xdd67c8a60dd67c8aull}},
    {{0x51b3314f09de6be4ull, 0x3f782d7204d01447ull}, {0x50d79435e50d7943ull, 0xd79435e50d79435eull}},
    {{0x16e52e91300efeefull, 0x49101eac381ce609ull}, {0x20d20d20d20d20d2ull, 0xd20d20d20d20d20dull}},
    {{0x24afdbfd36bf6d33ull, 0x5269e12f346e2bf9ull}, {0xcccccccccccccccdull, 0xccccccccccccccccull}},
    {{0x35482d13dc0f110cull, 0x5b8887367433795eull}, {0x7ce0c7ce0c7ce0c8ull, 0xc7ce0c7ce0c7ce0cull}},
    {{0xcad415ae1a715618ull, 0x646eea247c5c22d2ull}, {0x30c30c30c30c30c3ull, 0xc30c30c30c30c30cull}},
    {{0x51bbe3f6289e3ab7ull, 0x6d1fafdce20a8290ull}, {0x82fa0be82fa0be83ull, 0xbe82fa0be82fa0beull}},
    {{0xfaf866415554d6bfull, 0x759d4f80cba83bf8ull}, {0xa2e8ba2e8ba2e8baull, 0xba2e8ba2e8ba2e8bull}},
    {{0x64c6001143d6c8d5ull, 0x7dea15a32c1b3b38ull}, {0x60b60b60b60b60b6ull, 0xb60b60b60b60b60bull}},
    {{0x12ba94db12ef0aa8ull, 0x86082806b1d532c4ull}, {0x2c8590b21642c859ull, 0xb21642c8590b2164ull}},
    {{0xa89d4ee66c3700e3ull, 0x8df988f4ae806f1dull}, {0x0572620ae4c415caull, 0xae4c415c9882b931ull}},
    {{0xa00b120a068badd1ull, 0x95c01a39fbd6879full}, {0xaaaaaaaaaaaaaaabull, 0xaaaaaaaaaaaaaaaaull}},
    {{0x5592074827cb508eull, 0x9d5d9fd5010b3666ull}, {0x4e5e0a72f0539783ull, 0xa72f05397829cbc1ull}},
    {{0x495fb7fa6d7eda66ull, 0xa4d3c25e68dc57f2ull}, {0x3d70a3d70a3d70a4ull, 0xa3d70a3d70a3d70aull}},
    {{0x6c5e946b4ae30894ull, 0xac241134c4e99e1cull}, {0xa0a0a0a0a0a0a0a1ull, 0xa0a0a0a0a0a0a0a0ull}},
    {{0x76da1c872983511eull, 0xb35004723c465e69ull}, {0xd89d89d89d89d89eull, 0x9d89d89d89d89d89ull}},
    {{0x2bc1fe8a8648e9ebull, 0xba58feb2703a9e37ull}, {0x0e7d95bc609a90e8ull, 0x9a90e7d95bc609a9ull}},
    {{0xe021361e13a30973ull, 0xc1404eadf38396deull}, {0xd097b425ed097b42ull, 0x97b425ed097b425eull}},
    {{0x1fa8423e8c1443f2ull, 0xc80730b0001667f2ull}, {0x4f2094f2094f2095ull, 0x94f2094f2094f209ull}},
    {{0x2ac903a413e5a847ull, 0xceaecfea80859b33ull}, {0x2492492492492492ull, 0x9249249249249249ull}},
    {{0xf1be4359106a19b5ull, 0xd53847ac00a69be6ull}, {0xe08fb823ee08fb82ull, 0x8fb823ee08fb823eull}},
    {{0x5b8a19b1c637671full, 0xdba4a47aa996d25aull}, {0x3dcb08d3dcb08d3eull, 0x8d3dcb08d3dcb08dull}},
    {{0x4c5a724dbd8180f8ull, 0xe1f4e5170d02a99bull}, {0xb63cbeea4e1a08aeull, 0x8ad8f2fba9386822ull}},
    {{0xc4baee073d4b1b04ull, 0xe829fb693044b398ull}, {0x8888888888888889ull, 0x8888888888888888ull}},
    {{0x39d5d6a218c6339full, 0xee44cd59ffab62f3ull}, {0x64b8a7de6d1d6086ull, 0x864b8a7de6d1d608ull}},
    {{0x0d1e3f80fbc71454ull, 0xf446359b13539551ull}, {0x4210842108421084ull, 0x8421084210842108ull}},
    {{0x6adf27b820fd03e9ull, 0xfa2f045e7832aa72ull}, {0x2082082082082082ull, 0x8208208208208208ull}}
};

_Alignas(64) static const uint64_t xp2_T16[16][2] = {
    {0x0000000000000000ull, 0x0000000000000000ull},
    {0x8b92b71842a98364ull, 0x0b5586cf9890f629ull},
    {0xf7c8c50eb14a7920ull, 0x172b83c7d517adcdull},
    {0x1fadb1c15cb593b0ull, 0x2387a6e75623866cull},
    {0x8d5a46305c85ededull, 0x306fe0a31b7152deull},
    {0x41223e13d773fba3ull, 0x3dea64c12342235bull},
    {0x397afec42e20e036ull, 0x4bfdad5362a271d4ull},
    {0x93015191eb345d89ull, 0x5ab07dd48542958cull},
    {0xb2fb1366ea957d3eull, 0x6a09e667f3bcc908ull},
    {0x51023f6cda1f5ef4ull, 0x7a11473eb0186d7dull},
    {0x7c55a192c9bb3e6full, 0x8ace5422aa0db5baull},
    {0xc46b071f2be58ddbull, 0x9c49182a3f0901c7ull},
    {0x734d1773205a7fbcull, 0xae89f995ad3ad5e8ull},
    {0x0cb12a091ba66794ull, 0xc199bdd85529c222ull},
    {0xa05aeb66e0dca9f6ull, 0xd5818dcfba48725dull},
    {0xf73a18f5db301f87ull, 0xea4afa2a490d9858ull}
};

_Alignas(64) static const uint64_t xp2_T8[8][2] = {
    {0x0000000000000000ull, 0x0000000000000000ull},
    {0x4a66ae336dcdfa40ull, 0x0163da9fb33356d8ull},
    {0xf7caca4f7a29bde9ull, 0x02c9a3e778060ee6ull},
    {0x38f9a20da47e6ed0ull, 0x04315e86e7f84bd7ull},
    {0x7c548eb68ca417feull, 0x059b0d31585743aeull},
    {0xc403a9d87b27ed08ull, 0x0706b29ddf6ddc6dull},
    {0x35f25d9427fa2b04ull, 0x0874518759bc808cull},
    {0x1e060c584d6b74baull, 0x09e3ecac6f383452ull}
};


/* 表长必须与索引移位一致：log2 取 x>>59（5 bit，32 行）；
   exp2 取 x>>57（7 bit），拆为 k=i>>3（高 4 bit，16 行）与 m=i&7（低 3 bit，8 行）。 */
LMMP_STATIC_ASSERT(sizeof(lg2_LR32) / sizeof(lg2_LR32[0]) == (1u << (64 - 59)), "lg2_LR32 must match the >>59 index");
LMMP_STATIC_ASSERT(sizeof(lg2_lr_t) == 32, "lg2_lr_t must be 32 bytes to avoid cache-line splits");
LMMP_STATIC_ASSERT(sizeof(xp2_T16) / sizeof(xp2_T16[0]) == (1u << (64 - 57 - 3)),
                   "xp2_T16 must match the high 4 index bits");
LMMP_STATIC_ASSERT(sizeof(xp2_T8) / sizeof(xp2_T8[0]) == (1u << 3), "xp2_T8 must match the low 3 index bits");

static const uint64_t lg2_c9_64[9] = {
    0xb8aa3b295c17f0afull, 0x5c551d94ae0bc4d8ull, 0x3d8e13b873b55b61ull,
    0x2e2a8eca13b227f8ull, 0x24eed882546dc0d2ull, 0x1ec700d9adaca6f5ull,
    0x1a5fdd45e816b623ull, 0x16e93beaa57879efull, 0x11db04503dbdd949ull
};

static const uint64_t lg2_c18_lo[4] = {
    0x0c4f3ccfa91a9c99ull, 0x0b83e7af24dfdfc0ull, 0x0a8a0e0a9ff64376ull,
    0x07c4e7436bfe4ac9ull
};

static const uint64_t xp2_c6_64[6] = {
    0xb17217f7d1cf79abull, 0x3d7f7bff058b2374ull, 0x0e35846b823df6b6ull,
    0x0276556e1195c650ull, 0x005761ec569487eeull, 0x000a1f4a7b8d2a8cull
};

static const uint64_t xp2_c11_lo[4] = {
    0xb160111d2cffcb07ull, 0x0da929ea72f20d2cull, 0x00f26770fbc57640ull,
    0x000f50f07d7d5645ull
};

static const uint64_t lg2_c18_hi[14][2] = {
    {0xbe87fed0691d3e60ull, 0xb8aa3b295c17f0bbull},
    {0xdf43ff68348c3483ull, 0x5c551d94ae0bf85dull},
    {0x3f82aa4569f9d8f9ull, 0x3d8e13b87407fae9ull},
    {0xefa1ff86cf35426cull, 0x2e2a8eca5705fc2eull},
    {0x594e0f3db34aae72ull, 0x24eed8a1df37fcf2ull},
    {0x9f528b772afdd1dfull, 0x1ec709dc3a03fd74ull},
    {0x014754e6f31d530aull, 0x1a61762a7aded93full},
    {0xf037f697900557dcull, 0x171547652b82fdd6ull},
    {0x05c2ad85454cbb68ull, 0x1484b13d7c028995ull},
    {0xa7e93effd07c22b5ull, 0x12776c50ef9065d6ull},
    {0xf91d4275534f4fcaull, 0x10c9a84990b8c772ull},
    {0xf7e80bce0303acd1ull, 0x0f6384ed6550a6f9ull},
    {0x76dfbdfa67dae6f7ull, 0x0e347a9594beda20ull},
    {0xf5f0e585b4d108abull, 0x0d30b72399be55f0ull}
};

static const uint64_t xp2_c11_hi[7][2] = {
    {0xc9e3b39803f2f6b1ull, 0xb17217f7d1cf79abull},
    {0xde2d60dd92e69026ull, 0x3d7f7bff058b1d50ull},
    {0x99d3b15d9b194e32ull, 0x0e35846b82505fc5ull},
    {0x39977c0e5168bf11ull, 0x0276556df749cee5ull},
    {0x41c6155dae7d50a7ull, 0x005761ff9e299cc4ull},
    {0xb77ac370452ea200ull, 0x000a184897c363c3ull},
    {0x66f3531360eaa0b4ull, 0x0000ffe5fe2c4586ull}
};


#define C128(arr, idx) (((lg2_u128_t)(arr)[idx][1] << 64) | (arr)[idx][0])

/* 3 乘法 floor hi128(a*b)：链内 b 至少有 10 个前导零，交叉和恒 < 2^128 */
static inline lg2_u128_t umul128_tohi128_f(lg2_u128_t a, lg2_u128_t b) {
    uint64_t a0 = (uint64_t)a, a1 = (uint64_t)(a >> 64);
    uint64_t b0 = (uint64_t)b, b1 = (uint64_t)(b >> 64);
    lg2_u128_t mid = (lg2_u128_t)a0 * b1 + (lg2_u128_t)a1 * b0;
    return ((lg2_u128_t)a1 * b1) + (mid >> 64);
}

/* 2 乘法 floor hi128(a*a)：a1 < 2^54 => a0*a1 < 2^118，不溢出 */
static inline lg2_u128_t usqr128_tohi128_f(lg2_u128_t a) {
    uint64_t a0 = (uint64_t)a, a1 = (uint64_t)(a >> 64);
    lg2_u128_t cross = (lg2_u128_t)a0 * a1;
    return ((lg2_u128_t)a1 * a1) + (cross >> 63);
}

// i += j（192 位；调用点均为就地模式）
#define add_u192(i, j)                            \
    do {                                          \
        (i)[0] += (j)[0];                         \
        uint64_t _c_ = ((i)[0] < (j)[0]) ? 1 : 0; \
        (i)[1] += _c_;                            \
        _c_ = ((i)[1] < _c_) ? 1 : 0;             \
        (i)[1] += (j)[1];                         \
        _c_ += ((i)[1] < (j)[1]) ? 1 : 0;         \
        (i)[2] += _c_ + (j)[2];                   \
    } while (0)

// i -= j（192 位；同上）
#define sub_u192(i, j)                             \
    do {                                           \
        uint64_t _b_ = ((i)[0] < (j)[0]) ? 1 : 0;  \
        (i)[0] -= (j)[0];                          \
        uint64_t _b1_ = ((i)[1] < (j)[1]) ? 1 : 0; \
        (i)[1] -= (j)[1];                          \
        _b1_ += ((i)[1] < _b_) ? 1 : 0;            \
        (i)[1] -= _b_;                             \
        (i)[2] = (i)[2] - ((j)[2] + _b1_);         \
    } while (0)


uint64_t log2_fixed_64(uint64_t x) {
    unsigned i = (unsigned)(x >> 59);
    uint64_t xl = x & 0x07FFFFFFFFFFFFFFull;

    /* R 预左移 5 位（i=0 钳位为 2^128-1）：单次读 R[1]，无分支无移位 */
    uint64_t v0, v1;
    _umul64to128_(xl, lg2_LR32[i].R[1], &v0, &v1);

    /* 单条 _umul64to128_ 近似平方 */
    uint64_t wf_lo, w;
    _umul64to128_(v1, v1, &wf_lo, &w);

    /* 平移 Chebyshev D=9 Estrin 树（半尺度 2^63） */
    uint64_t w2 = _umul64to64hi_(w, w);
    uint64_t w4 = _umul64to64hi_(w2, w2);
    uint64_t b01 = _umul64to64hi_(lg2_c9_64[2], w) + lg2_c9_64[0];
    uint64_t b23 = _umul64to64hi_(lg2_c9_64[6], w) + lg2_c9_64[4];
    uint64_t a01 = _umul64to64hi_(lg2_c9_64[3], w) + lg2_c9_64[1];
    uint64_t a23 = _umul64to64hi_(lg2_c9_64[7], w) + lg2_c9_64[5];
    uint64_t B = _umul64to64hi_(lg2_c9_64[8], w4) + _umul64to64hi_(b23, w2) + b01;
    uint64_t A = _umul64to64hi_(a23, w2) + a01;

    lg2_u128_t t1 = (lg2_u128_t)v1 * B + _umul64to64hi_(v0, B);
    lg2_u128_t t2 = (lg2_u128_t)w * A + _umul64to64hi_(wf_lo, A);
    lg2_u128_t L128 = ((lg2_u128_t)lg2_LR32[i].L[1] << 64) | lg2_LR32[i].L[0];
    lg2_u128_t delta = (t1 - t2) << 1;
    lg2_u128_t res = L128 + delta;
    if (res < L128) return UINT64_MAX;
    return (uint64_t)(res >> 64);
}

uint64_t exp2_fixed_64(uint64_t x) {
    unsigned i = (unsigned)(x >> 57);
    uint64_t t = x & 0x01FFFFFFFFFFFFFFull;

    /* w = t^2*2^64，z = t^4*2^64 */
    uint64_t w = _umul64to64hi_(t, t);
    uint64_t z = _umul64to64hi_(w, w);

    /* 平移 Chebyshev D=6 Estrin 树（满尺度 2^64） */
    uint64_t B = (_umul64to64hi_(xp2_c6_64[2], w) + xp2_c6_64[0]) + _umul64to64hi_(xp2_c6_64[4], z);
    uint64_t A = (_umul64to64hi_(xp2_c6_64[3], w) + xp2_c6_64[1]) + _umul64to64hi_(xp2_c6_64[5], z);

    lg2_u128_t S = (lg2_u128_t)t * B + (lg2_u128_t)w * A;
    uint64_t sh = (uint64_t)((S + ((lg2_u128_t)1 << 63)) >> 64);

    /* 单次 64x64->128 乘法合成 Q（xp2_T8 已离线预舍入为 2 limb） */
    unsigned k = i >> 3, m = i & 7;
    uint64_t th_r = xp2_T16[k][1] + (xp2_T16[k][0] >> 63);
    uint64_t tl_r = xp2_T8[m][1] + (xp2_T8[m][0] >> 63);
    lg2_u128_t th = ((lg2_u128_t)xp2_T16[k][1] << 64) | xp2_T16[k][0];
    lg2_u128_t tl = ((lg2_u128_t)xp2_T8[m][1] << 64) | xp2_T8[m][0];
    lg2_u128_t q128 = th + tl + (lg2_u128_t)th_r * tl_r;
    uint64_t q = (uint64_t)((q128 + ((lg2_u128_t)1 << 63)) >> 64);

    uint64_t adj = sh + (uint64_t)(((lg2_u128_t)q * sh + ((lg2_u128_t)1 << 63)) >> 64);
    uint64_t r = q + adj;
    return (r < q) ? UINT64_MAX : r;
}

void log2_fixed_128(uint64_t* dst, uint64_t high, uint64_t low) {
    unsigned i = (unsigned)(high >> 59);
    uint64_t h2 = high & 0x07FFFFFFFFFFFFFFull;

    /* R 预左移 5 位，无需 xls 左移；v = round(u*2^128) */
    uint64_t rr[4], zz[4];
    _umul128to256_(h2, low, lg2_LR32[i].R[1], lg2_LR32[i].R[0], rr);
    lg2_u128_t v = (((lg2_u128_t)rr[3] << 64) | rr[2]) + (rr[1] >> 63);

    _usqr128to256_((uint64_t)(v >> 64), (uint64_t)v, rr);
    lg2_u128_t wf = ((lg2_u128_t)rr[3] << 64) | rr[2];
    uint64_t w64 = rr[3];

    /* 64bit 尾部（m=15..18） */
    uint64_t B_tail = _umul64to64hi_(lg2_c18_lo[2], w64) + lg2_c18_lo[0];
    uint64_t A_tail = _umul64to64hi_(lg2_c18_lo[3], w64) + lg2_c18_lo[1];

    /* 128bit 头部 7 步全展开交错 Horner（x64 零额外存栈） */
    lg2_u128_t B = (lg2_u128_t)B_tail << 64;
    lg2_u128_t A = (lg2_u128_t)A_tail << 64;
    B = umul128_tohi128_f(B, wf) + C128(lg2_c18_hi, 12);
    A = umul128_tohi128_f(A, wf) + C128(lg2_c18_hi, 13);
    B = umul128_tohi128_f(B, wf) + C128(lg2_c18_hi, 10);
    A = umul128_tohi128_f(A, wf) + C128(lg2_c18_hi, 11);
    B = umul128_tohi128_f(B, wf) + C128(lg2_c18_hi, 8);
    A = umul128_tohi128_f(A, wf) + C128(lg2_c18_hi, 9);
    B = umul128_tohi128_f(B, wf) + C128(lg2_c18_hi, 6);
    A = umul128_tohi128_f(A, wf) + C128(lg2_c18_hi, 7);
    B = umul128_tohi128_f(B, wf) + C128(lg2_c18_hi, 4);
    A = umul128_tohi128_f(A, wf) + C128(lg2_c18_hi, 5);
    B = umul128_tohi128_f(B, wf) + C128(lg2_c18_hi, 2);
    A = umul128_tohi128_f(A, wf) + C128(lg2_c18_hi, 3);
    B = umul128_tohi128_f(B, wf) + C128(lg2_c18_hi, 0);
    A = umul128_tohi128_f(A, wf) + C128(lg2_c18_hi, 1);

    /* P = round(2*(u*B - wf*A)/2^64) */
    uint64_t t1[3], t2[3];
    _umul128to256_((uint64_t)(v >> 64), (uint64_t)v, (uint64_t)(B >> 64), (uint64_t)B, rr);
    t1[0] = rr[1];
    t1[1] = rr[2];
    t1[2] = rr[3];
    _umul128to256_((uint64_t)(wf >> 64), (uint64_t)wf, (uint64_t)(A >> 64), (uint64_t)A, zz);
    t2[0] = zz[1];
    t2[1] = zz[2];
    t2[2] = zz[3];
    sub_u192(t1, t2);

    uint64_t p_lo = (t1[1] << 1) | (t1[0] >> 63);
    uint64_t p_hi = (t1[2] << 1) | (t1[1] >> 63);
    lg2_u128_t P = (((lg2_u128_t)p_hi << 64) | p_lo) + ((t1[0] >> 62) & 1);
    lg2_u128_t L128 = ((lg2_u128_t)lg2_LR32[i].L[1] << 64) | lg2_LR32[i].L[0];
    lg2_u128_t res = L128 + P;
    if (res < L128) res = ~(lg2_u128_t)0;
    dst[0] = (uint64_t)res;
    dst[1] = (uint64_t)(res >> 64);
}

void exp2_fixed_128(uint64_t* dst, uint64_t high, uint64_t low) {
    unsigned i = (unsigned)(high >> 57);
    uint64_t t_hi = high & 0x01FFFFFFFFFFFFFFull;
    uint64_t t_lo = low;

    uint64_t rr[4], zz[4];
    _usqr128to256_(t_hi, t_lo, rr);
    lg2_u128_t wfe = ((lg2_u128_t)rr[3] << 64) | rr[2];
    uint64_t w64 = rr[3];

    /* 64bit 缩放尾部（m=8..11，左移 19 bit => 尺度 2^83） */
    uint64_t A_tail = _umul64to64hi_(xp2_c11_lo[2], w64) + xp2_c11_lo[0];
    uint64_t B_tail = _umul64to64hi_(xp2_c11_lo[3], w64) + xp2_c11_lo[1];

    /* 128bit 头部 2 级 Estrin（m=1..7 + 尾部） */
    lg2_u128_t w2 = usqr128_tohi128_f(wfe);
    lg2_u128_t b01 = C128(xp2_c11_hi, 0) + umul128_tohi128_f(C128(xp2_c11_hi, 2), wfe);
    lg2_u128_t b23 = C128(xp2_c11_hi, 4) + umul128_tohi128_f(C128(xp2_c11_hi, 6), wfe);
    lg2_u128_t a01 = C128(xp2_c11_hi, 1) + umul128_tohi128_f(C128(xp2_c11_hi, 3), wfe);
    lg2_u128_t a2t = C128(xp2_c11_hi, 5) + umul128_tohi128_f((lg2_u128_t)A_tail << 45, wfe);

    /* w2 < 2^-28，>>36 保留有效位；bt_contrib 尺度 2^(120+83-64)=2^139，>>11 还原 2^128 */
    uint64_t w2_norm = (uint64_t)(w2 >> 36);
    uint64_t w4_norm = _umul64to64hi_(w2_norm, w2_norm);
    uint64_t bt_contrib = _umul64to64hi_(w4_norm, B_tail);
    lg2_u128_t B = b01 + umul128_tohi128_f(b23, w2) + ((lg2_u128_t)bt_contrib >> 11);
    lg2_u128_t A = a01 + umul128_tohi128_f(a2t, w2);

    uint64_t S[3], u2[3];
    _umul128to256_(t_hi, t_lo, (uint64_t)(B >> 64), (uint64_t)B, rr);
    S[0] = rr[1];
    S[1] = rr[2];
    S[2] = rr[3];
    _umul128to256_((uint64_t)(wfe >> 64), (uint64_t)wfe, (uint64_t)(A >> 64), (uint64_t)A, zz);
    u2[0] = zz[1];
    u2[1] = zz[2];
    u2[2] = zz[3];
    add_u192(S, u2);

    /* 192bit 保护 limb 合成 Q（复用 T16*T8 已算出的 rr[1]） */
    unsigned k = i >> 3, m = i & 7;
    lg2_u128_t th = ((lg2_u128_t)xp2_T16[k][1] << 64) | xp2_T16[k][0];
    lg2_u128_t tl = ((lg2_u128_t)xp2_T8[m][1] << 64) | xp2_T8[m][0];
    _umul128to256_(xp2_T16[k][1], xp2_T16[k][0], xp2_T8[m][1], xp2_T8[m][0], rr);
    lg2_u128_t q_hi = th + tl + (((lg2_u128_t)rr[3] << 64) | rr[2]);
    uint64_t q0 = rr[1];

    /* 终步 192bit q + S + (q_hi*S_hi)>>64，舍入至 128bit */
    _umul128to256_((uint64_t)(q_hi >> 64), (uint64_t)q_hi, S[2], S[1], rr);
    uint64_t m192[3] = {rr[1], rr[2], rr[3]};
    add_u192(S, m192);
    lg2_u128_t a_hi = ((lg2_u128_t)S[2] << 64) | S[1];
    uint64_t p0 = q0 + S[0];
    uint64_t c0 = (p0 < S[0]);
    lg2_u128_t rp = q_hi + a_hi;
    int ovf = (rp < q_hi);
    uint64_t inc = c0 + (p0 >> 63);
    lg2_u128_t rp2 = rp + inc;
    ovf |= (rp2 < rp);
    if (ovf) {
        dst[0] = dst[1] = UINT64_MAX;
        return;
    }
    dst[0] = (uint64_t)rp2;
    dst[1] = (uint64_t)(rp2 >> 64);
}
