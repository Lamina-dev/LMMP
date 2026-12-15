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

#include "numth/is_prime.h"


const mp_limb_t lmmp_ip2_trial_primes_[32][4] = {
    { 0xaaaaaaaaaaaaaaab, 0xaaaaaaaaaaaaaaaa, 0x5555555555555555, 0x5555555555555555 },  // 3
    { 0xcccccccccccccccd, 0xcccccccccccccccc, 0x3333333333333333, 0x3333333333333333 },  // 5
    { 0x6db6db6db6db6db7, 0xb6db6db6db6db6db, 0x4924924924924924, 0x2492492492492492 },  // 7
    { 0x2e8ba2e8ba2e8ba3, 0xa2e8ba2e8ba2e8ba, 0x745d1745d1745d17, 0x1745d1745d1745d1 },  // 11
    { 0x4ec4ec4ec4ec4ec5, 0xc4ec4ec4ec4ec4ec, 0x3b13b13b13b13b13, 0x13b13b13b13b13b1 },  // 13
    { 0xf0f0f0f0f0f0f0f1, 0xf0f0f0f0f0f0f0f0, 0x0f0f0f0f0f0f0f0f, 0x0f0f0f0f0f0f0f0f },  // 17
    { 0x86bca1af286bca1b, 0xbca1af286bca1af2, 0xe50d79435e50d794, 0x0d79435e50d79435 },  // 19
    { 0xd37a6f4de9bd37a7, 0x4de9bd37a6f4de9b, 0x42c8590b21642c85, 0x0b21642c8590b216 },  // 23
    { 0x34f72c234f72c235, 0xc234f72c234f72c2, 0xd3dcb08d3dcb08d3, 0x08d3dcb08d3dcb08 },  // 29
    { 0xef7bdef7bdef7bdf, 0xdef7bdef7bdef7bd, 0x8421084210842108, 0x0842108421084210 },  // 31
    { 0x14c1bacf914c1bad, 0xc1bacf914c1bacf9, 0x5306eb3e45306eb3, 0x06eb3e45306eb3e4 },  // 37
    { 0x8f9c18f9c18f9c19, 0x18f9c18f9c18f9c1, 0x63e7063e7063e706, 0x063e7063e7063e70 },  // 41
    { 0x82fa0be82fa0be83, 0xbe82fa0be82fa0be, 0xf417d05f417d05f4, 0x05f417d05f417d05 },  // 43
    { 0x51b3bea3677d46cf, 0x3677d46cefa8d9df, 0x882b9310572620ae, 0x0572620ae4c415c9 },  // 47
    { 0x21cfb2b78c13521d, 0x13521cfb2b78c135, 0x4873ecade304d487, 0x04d4873ecade304d },  // 53
    { 0xcbeea4e1a08ad8f3, 0x8f2fba9386822b63, 0x15b1e5f75270d045, 0x0456c797dd49c341 },  // 59
    { 0x4fbcda3ac10c9715, 0x14fbcda3ac10c971, 0x4325c53ef368eb04, 0x04325c53ef368eb0 },  // 61
    { 0xf0b7672a07a44c6b, 0xc2dd9ca81e9131ab, 0x40f4898d5f85bb39, 0x03d226357e16ece5 },  // 67
    { 0x193d4bb7e327a977, 0x4f52edf8c9ea5dbf, 0x240e6c2b4481cd85, 0x039b0ad12073615a },  // 71
    { 0x7e3f1f8fc7e3f1f9, 0x3f1f8fc7e3f1f8fc, 0x070381c0e070381c, 0x0381c0e070381c0e },  // 73
    { 0x9b8b577e613716af, 0xd5df984dc5abbf30, 0xa5440cf6474a8819, 0x033d91d2a2067b23 },  // 79
    { 0xa3784a062b2e43db, 0x2818acb90f6bf3a9, 0x6f0940c565c87b5f, 0x03159721ed7e7534 },  // 83
    { 0xf47e8fd1fa3f47e9, 0xd1fa3f47e8fd1fa3, 0xc0b81702e05c0b81, 0x02e05c0b81702e05 },  // 89
    { 0xa3a0fd5c5f02a3a1, 0x5f02a3a0fd5c5f02, 0xa0fd5c5f02a3a0fd, 0x02a3a0fd5c5f02a3 },  // 97
    { 0x3a4c0a237c32b16d, 0xc32b16cfd7720f35, 0xc83cd4e930288df0, 0x0288df0cac5b3f5d },  // 101
    { 0xdab7ec1dd3431b57, 0xd0c6d5bf60ee9a18, 0x88b2f392a409f116, 0x027c45979c95204f },  // 103
    { 0x77a04c8f8d28ac43, 0xa2b10bf66e0e5aea, 0xdc1cb5d4ef40991f, 0x02647c69456217ec },  // 107
    { 0xa6c0964fda6c0965, 0xc0964fda6c0964fd, 0x9b02593f69b02593, 0x02593f69b02593f6 },  // 109
    { 0x90fdbc090fdbc091, 0xc090fdbc090fdbc0, 0x43f6f0243f6f0243, 0x0243f6f0243f6f02 },  // 113
    { 0x7efdfbf7efdfbf7f, 0xbf7efdfbf7efdfbf, 0x0408102040810204, 0x0204081020408102 },  // 127
    { 0x03e88cb3c9484e2b, 0xf82ee6986d6f63aa, 0x7f05dcd30dadec75, 0x01f44659e4a42715 },  // 131
    { 0xe21a291c077975b9, 0x21a291c077975b8f, 0x701de5d6e3f8868a, 0x01de5d6e3f8868a4 },  // 137
};
