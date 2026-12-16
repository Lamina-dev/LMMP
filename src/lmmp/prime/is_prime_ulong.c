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

#include <stdalign.h>

#include "impl/inlines.h"
#include "impl/longlong.h"
#include "impl/prime_table.h"
#include "impl/redc.h"
#include "impl/trialdiv.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "prime/is_prime.h"
#include "prime/prime_ctx.h"

/*
    强伪素数第二阶段检查：v = b^d（蒙域）已算出。
    one/m_1 为蒙域的 1 与 m-1。
*/
static inline int sprp_check(mp_limb_t v, mp_limb_t t, mp_limb_t m, mp_limb_t m_inv, mp_limb_t one, mp_limb_t m_1) {
    if (v == one || v == m_1) return 1;
    for (t--; t > 0; t--) {
        v = mont1_mul(v, v, m, m_inv);
        if (v == m_1) return 1;
        if (v == one) return 0;
    }
    return 0;
}

/*
    loose 仅用于 n < 2^62。输入 < 2n 时 a*b < 4n^2 < n*2^64。
    REDC 使用正逆元，加 n 后落在 [0, 2n)，比较 ±1 前统一规约。
*/
static inline mp_limb_t mr_mul(mp_limb_t a, mp_limb_t b, mp_limb_t n, mp_limb_t inv, bool loose) {
    if (!loose) return mont1_mul(a, b, n, inv);
    u128 t = (u128)a * b;
    mp_limb_t q = (mp_limb_t)t * inv;
    return (mp_limb_t)(t >> 64) + n - _umul64to64hi_(q, n);
}

/* R = 2^64。以低 6 位初始化，R2 正好是 2^64 在蒙域中的表示。 */
static inline mp_limb_t powmod_base2(mp_limb_t d, mp_limb_t R2, mp_limb_t n, mp_limb_t inv, bool loose) {
    mp_limb_t v = mont1_mul((mp_limb_t)1 << (d & 63), R2, n, inv);
    mp_limb_t base = R2;
    d >>= 6;
    while (d) {
        if (d & 1) v = mr_mul(v, base, n, inv, loose);
        d >>= 1;
        if (!d) break;
        base = mr_mul(base, base, n, inv, loose);
    }
    return v >= n ? v - n : v;
}

/* 2MR 的第二轮总在宽松约减范围内。 */
static void powmod_win3(mp_limb_t* pv, mp_limb_t bm, mp_limb_t d, int ebits, mp_limb_t m, mp_limb_t m_inv) {
    mp_limb_t w[8], v = bm;
    int bit = ebits - 2;
    w[1] = bm;
    w[2] = mr_mul(bm, bm, m, m_inv, true);
    w[3] = mr_mul(w[2], bm, m, m_inv, true);
    w[4] = mr_mul(w[2], w[2], m, m_inv, true);
    w[5] = mr_mul(w[4], bm, m, m_inv, true);
    w[6] = mr_mul(w[3], w[3], m, m_inv, true);
    w[7] = mr_mul(w[6], bm, m, m_inv, true);
    if (ebits >= 3) {
        mp_hlimb_t top = (mp_hlimb_t)(d >> (ebits - 3));
        v = w[top];
        bit -= 2;
    }
    while (bit >= 2) {
        v = mr_mul(v, v, m, m_inv, true);
        v = mr_mul(v, v, m, m_inv, true);
        v = mr_mul(v, v, m, m_inv, true);
        {
            mp_hlimb_t idx = (mp_hlimb_t)(d >> (bit - 2)) & 7;
            if (idx) v = mr_mul(v, w[idx], m, m_inv, true);
        }
        bit -= 3;
    }
    for (; bit >= 0; bit--) {
        v = mr_mul(v, v, m, m_inv, true);
        if ((d >> bit) & 1) v = mr_mul(v, bm, m, m_inv, true);
    }
    *pv = v >= m ? v - m : v;
}

/* 3MR 的后两轮交错计算，调用处传入常量以消除内层分支。 */
static inline void powmod2_win3(
    mp_limb_t* pv1, mp_limb_t* pv2, mp_limb_t bm1, mp_limb_t bm2, mp_limb_t d, int ebits, mp_limb_t m, mp_limb_t m_inv, bool loose
) {
    mp_limb_t w1[8], w2[8], v1 = bm1, v2 = bm2;
    int bit = ebits - 2;
    w1[1] = bm1;
    w1[2] = mr_mul(bm1, bm1, m, m_inv, loose);
    w1[3] = mr_mul(w1[2], bm1, m, m_inv, loose);
    w1[4] = mr_mul(w1[2], w1[2], m, m_inv, loose);
    w1[5] = mr_mul(w1[4], bm1, m, m_inv, loose);
    w1[6] = mr_mul(w1[3], w1[3], m, m_inv, loose);
    w1[7] = mr_mul(w1[6], bm1, m, m_inv, loose);
    w2[1] = bm2;
    w2[2] = mr_mul(bm2, bm2, m, m_inv, loose);
    w2[3] = mr_mul(w2[2], bm2, m, m_inv, loose);
    w2[4] = mr_mul(w2[2], w2[2], m, m_inv, loose);
    w2[5] = mr_mul(w2[4], bm2, m, m_inv, loose);
    w2[6] = mr_mul(w2[3], w2[3], m, m_inv, loose);
    w2[7] = mr_mul(w2[6], bm2, m, m_inv, loose);
    if (ebits >= 3) {
        mp_hlimb_t top = (mp_hlimb_t)(d >> (ebits - 3));
        v1 = w1[top];
        v2 = w2[top];
        bit -= 2;
    }
    while (bit >= 2) {
        v1 = mr_mul(v1, v1, m, m_inv, loose);
        v2 = mr_mul(v2, v2, m, m_inv, loose);
        v1 = mr_mul(v1, v1, m, m_inv, loose);
        v2 = mr_mul(v2, v2, m, m_inv, loose);
        v1 = mr_mul(v1, v1, m, m_inv, loose);
        v2 = mr_mul(v2, v2, m, m_inv, loose);
        {
            mp_hlimb_t idx = (mp_hlimb_t)(d >> (bit - 2)) & 7;
            if (idx) {
                v1 = mr_mul(v1, w1[idx], m, m_inv, loose);
                v2 = mr_mul(v2, w2[idx], m, m_inv, loose);
            }
        }
        bit -= 3;
    }
    for (; bit >= 0; bit--) {
        v1 = mr_mul(v1, v1, m, m_inv, loose);
        v2 = mr_mul(v2, v2, m, m_inv, loose);
        if ((d >> bit) & 1) {
            v1 = mr_mul(v1, bm1, m, m_inv, loose);
            v2 = mr_mul(v2, bm2, m, m_inv, loose);
        }
    }
    *pv1 = v1 >= m ? v1 - m : v1;
    *pv2 = v2 >= m ? v2 - m : v2;
}

/*
    按素数 p = 5..43 的余数拼接 12 段。位 0..6 排除候选比例，
    位 8..14 标记该 p 提供的候选，位 15 为负二次特征。
    witness 的低半字编码两档共用的第二基底，高半字编码第三基底。
*/
alignas(64) static const mp_qlimb_t info[] = {
    127,   0,     32821, 33050, 4143,  127,   0,     18483, 33404, 12363, 32823, 33100, 127,   0,     32851, 4398,
    3170,  3185,  41038, 32817, 33309, 16415, 32876, 127,   0,     34162, 126,   111,   34931, 32780, 34833, 33134,
    25105, 25116, 36877, 99,    127,   0,     54,    41050, 366,   49189, 43014, 49201, 1129,  533,   32892, 36940,
    34835, 605,   36971, 306,   1099,  127,   0,     34854, 33332, 1129,  115,   16654, 1072,  32857, 60,    32796,
    8271,  39493, 32851, 33389, 36898, 8279,  24858, 32875, 127,   0,     16421, 118,   73,    34162, 76,    38949,
    115,   62,    34408, 43589, 16407, 16414, 45133, 35154, 41,    32787, 123,   33819, 41310, 33320, 36900, 127,
    0,     49207, 34136, 4142,  6147,  66,    2100,  49470, 47,    32868, 33795, 32871, 2131,  33865, 33874, 572,
    40985, 41288, 49205, 90,    57354, 529,   125,   601,   4207,  33142, 32813, 4196,  127,   0,     10321, 32878,
    12358, 54,    33102, 2081,  4199,  2103,  24,    49167, 32854, 33881, 104,   33360, 8222,  33913, 8281,  4111,
    6209,  33632, 50225, 33289, 49206, 111,   32791, 34104, 126,   49960, 32807, 127,   0,     36965, 18,    620,
    39270, 32774, 24597, 33912, 24602, 25112, 525,   625,   36875, 35841, 34160, 127,   33034, 34928, 33803, 34837,
    25100, 32789, 33148, 32875, 102,   19,    105,   118,   32894, 123,   33054, 37993, 103,   99,    34839, 24588,
    127,   0,     1633,  32820, 16940, 82,    41032, 40980, 1051,  16650, 1136,  36937, 34929, 32846, 39010, 34850,
    71,    38951, 593,   32827, 17433, 334,   32773, 340,   32799, 876,   32882, 32893, 41034, 43095, 32826, 17451,
    23,    121,   36973, 45057, 16438, 382,   32796, 557,   39,    127,   0,     35412, 36936, 8263,  51238, 326,
    49152, 49171, 57,    1144,  8265,  34934, 1099,  99,    1314,  8278,  8285,  32890, 32798, 32795, 108,   33301,
    1146,  1048,  8207,  39521, 34865, 53294, 33361, 33389, 35,    32883, 36909, 36966, 340,   9498,  53263, 308,
    33357, 53,    63,    32808,
};

alignas(64) static const mp_hlimb_t witness[] = {
    243925141, 168037759,  123798342, 36046262,  13435158,  174719324, 38537286,  2886525,   16061633,   12452927,
    17958106,  7087621,    101718371, 31723584,  24122336,  132711251, 1376964,   127079496, 41681445,   21102638,
    8847590,   109775476,  18612999,  1445446,   26937368,  545456687, 29426798,  12321037,  1323523,    12551241,
    16188773,  18548839,   56492101,  32179003,  176619905, 15859825,  41615533,  167641684, 125371730,  92935807,
    9765555,   12124461,   46205468,  157614434, 47776781,  40174014,  4393646,   22282846,  37028120,   13042247,
    160039069, 26477782,   97976393,  37028534,  3080365,   11207646,  30998966,  4063413,   32246341,   83429642,
    37823345,  36241608,   170328140, 49810411,  159450088, 17040374,  12389347,  48169475,  23857336,   101450298,
    68486226,  11935024,   103285694, 58655100,  330499711, 38010996,  31923073,  330633861, 27394503,   50266804,
    14614617,  8782560,    3343436,   46465033,  58983046,  126682272, 345243875, 51249403,  16785181,   3145763,
    13435006,  9175587,    115283359, 37879857,  56496788,  69664848,  52756808,  64948963,  2622322,    4850517,
    50399328,  17760275,   51643514,  5112277,   66978470,  15532981,  26744675,  116590796, 70519503,   472712110,
    131828,    283771605,  190317454, 1901470,   87753414,  36372861,  20906357,  45875610,  21430298,   77005323,
    35128588,  49156396,   3080571,   47841469,  41157391,  13304102,  13175161,  125895820, 13108689,   79626583,
    3737974,   22545566,   4915317,   20253796,  46597348,  84740091,  2954298,   29558503,  98702507,   1644107,
    20840891,  10884585,   26740977,  6292680,   522653439, 10945655,  76612292,  1442736,   34472830,   3087499,
    7341011,   22807116,   41026831,  38535246,  28509087,  15794427,  46205763,  380764186, 132711023,  17630448,
    140380114, 22679203,   9175111,   36045212,  66785975,  194445768, 80560443,  21365744,  73861134,   15466559,
    42926171,  1312189,    79299414,  13763824,  4391072,   35324859,  85787725,  23137323,  125830702,  10618957,
    40829251,  86902642,   62915179,  12190852,  2687056,   14549106,  74842678,  10420763,  71715,      71828897,
    124978407, 69271786,   57542402,  41287727,  20513556,  62193706,  18822411,  39656085,  301401264,  9832547,
    552666062, 6750437,    1310832,   149030073, 6423130,   30015796,  80085917,  33357866,  452460565,  6553750,
    119865352, 255459394,  37750549,  98179372,  13894988,  69958,     1704907,   172884667, 395907936,  6554270,
    8324121,   6488482,    2425401,   1049205,   75300953,  13567403,  9175788,   29951063,  28576422,   29229201,
    73400712,  144443031,  62259251,  70583735,  75759731,  74973585,  129631344, 2883605,   17498606,   34800413,
    4064549,   39059735,   110232018, 50398063,  14288300,  13894020,  5899447,   23464187,  58065309,   468124056,
    168952613, 7537114,    2687411,   39387896,  95551879,  41026984,  45613085,  23396384,  6292996,    327915,
    104268318, 3410080,    13698515,  32113765,  68882150,  32703895,  11207349,  119407339, 2294359,    50740590,
    21430750,  19399248,   232393080, 20054972,  18613006,  57476662,  25100309,  1048803,   68815667,   16843792,
    2031625,   131597563,  9437395,   68748596,  37552619,  17442927,  89851060,  168363056, 3474462,    6292798,
    50790401,  17632403,   50725419,  1376962,   35652118,  160761936, 18678074,  11405163,  337903813,  78774902,
    75760304,  38209588,   103088512, 391841803, 5767728,   8127506,   116917414, 6423272,   4590284,    49089278,
    12859760,  7800759,    67760,     101779248, 21568059,  161416371, 58787176,  36569260,  38601346,   236519703,
    53798915,  13500601,   56951533,  160040139, 55117888,  6816133,   19335321,  111084648, 483721903,  96668973,
    44828217,  2032279,    25493643,  27394383,  24051950,  55641478,  14748606,  95028996,  384107426,  9897052,
    8978591,   3016753,    21564175,  44957933,  9242129,   42402067,  8127616,   21168443,  64691544,   74096471,
    3015789,   21562025,   40634410,  47123479,  7211265,   66912611,  24642461,  171377592, 16646307,   6227871,
    35522738,  46926060,   18678380,  48629019,  78514141,  50005476,  18155656,  15074786,  78840611,   32375486,
    21627753,  233636623,  216466166, 14817891,  17367625,  1114931,   121438923, 36504634,  4128986,    6555594,
    33817072,  147390611,  55314151,  20644034,  401018952, 23461935,  6488865,   36569506,  3474942,    78381503,
    117376905, 258343597,  6488142,   151455974, 31654382,  9634775,   2491256,   3539029,   18417037,   75629449,
    20447275,  71631325,   28380509,  2229256,   82969503,  23728014,  11076168,  11404271,  116812870,  8848626,
    137626062, 2295940,    9834114,   20317391,  2753367,   63047398,  53149914,  4850949,   21299901,   49351366,
    20054183,  141166018,  27722864,  11273274,  8651284,   34211692,  225378973, 3670745,   5243556,    31785261,
    316408572, 67502396,   13042815,  50462875,  128452016, 73597020,  181928468, 11208786,  27396501,   34146436,
    13305727,  17301511,   101975345, 33686649,  19398703,  106299748, 61146728,  17433845,  11207285,   56623357,
    16712762,  90113754,   24710590,  13174938,  76939489,  12518420,  51055127,  49808755,  38142236,   69664903,
    16712803,  4653947,    75303407,  41093336,  24379579,  4325671,   56886321,  57935680,  43188430,   30017915,
    7536807,   55773463,   13107284,  5049534,   13173250,  21168366,  82052180,  8389821,   62456639,   68558751,
    13377436,  7144501,    16911946,  44504830,  26480804,  135731186, 23921673,  166396087, 70785147,   32441123,
    87104840,  110363406,  36641210,  20713950,  49218411,  19923112,  54922641,  7406466,   44894145,   7143902,
    34018585,  59376368,   105775558, 47382925,  66323434,  21233770,  22153735,  135791421, 14423241,   5112289,
    50593841,  31721601,   18940032,  6358930,   1377952,   44897105,  15537945,  5767539,   1640171,    126158770,
    12190446,  13699258,   22938445,  168363309, 5901032,   8454493,   24578967,  19137494,  46729503,   13436519,
    20906061,  13697488,   98577726,  50528695,  16647213,  9569723,   104271441, 9109897,   95486374,   2163499,
    51249856,  1151992230, 25494052,  27399241,  125306034, 15204776,  34734864,  19923195,  22217893,   31850681,
    14747307,  16976834,   21566325,  3407881,   22872133,  241238225, 2232478,   25035676,  316802408,  11668086,
    37964695,  44572627,   8520331,   131203637, 23921530,  17040787,  202179110, 4784653,   13439731,   1569260264,
    45941514,  128458040,  24578082,  158794657, 53150171,  54395398,  7930378,   40832637,  45417716,   100992249,
    76939638,  59572552,   40764034,  8652200,   65864019,  74122342,  14552544,  13041885,  1407328309, 287616774,
    148703694, 99549629,   183435358, 25691827,  393883,    24379588,  29295110,  29557019,  104204228,  48827147,
    33489929,  65863838,   8650858,   19138463,  1376719,   75169842,  118424112, 19400652,  9110319,    69077343,
    55510541,  42992860,   2883891,   23004067,  32769510,  11208927,  47186077,  34341019,  32180043,   115015848,
    8716961,   3473723,    12845426,  3801429,   39518977,  55836804,  4852538,   19596035,  22217199,   131861131,
    2622230,   20645493,   73597125,  26805797,  68354217,  111280421, 32244691,  16056746,  48365785,   311494243,
    10225849,  157811258,  26673264,  32119086,  30038849,  89260318,  84111314,  2688288,   73275572,   329187501,
    22741467,  127795398,  579862530, 16188046,  5768357,   14025625,  12192008,  95093842,  25952642,   45941149,
    19137492,  71697585,   19726476,  28051844,  6882600,   17564236,  306709659, 28050027,  4392461,    1376683,
    590890,    220923127,  193137103, 432014591, 13896673,  15141547,  121897063, 112395227, 16649725,   61473842,
    13240338,  46727653,   62587052,  81528088,  5309290,   37683825,  83760857,  14287788,  109970152,  9240947,
    123076705, 66520075,   27197467,  78906468,  59375934,  21302509,  41746845,  119867901, 15926468,   14483602,
    12321395,  31064721,   34603745,  2687332,   56822836,  293602891, 4197898,   11010112,  205001567,  6882010,
    17827142,  43909506,   31067257,  112001951, 45744192,  2635858,   96470671,  11011665,  33096045,   15599118,
    82772696,  9110167,    98043827,  208413167, 22087229,  4392390,   148112099, 131137809, 52562229,   81597808,
    4654110,   21171551,   72090038,  156762439, 38536031,  80742237,  18615177,  1581079,   37945503,   2295815,
    120657749, 70648159,   27001543,  32513835,  337576351, 16778277,  56296167,  39191001,  85461039,   80945920,
    10421454,  308348606,  101712156, 8849018,   126028476, 52494386,  61872742,  47644938,  183632102,  7079946,
    71631083,  20185690,   102893060, 18612409,  118227314, 708575518, 6553818,   190251843, 14745641,   12059182,
    16254158,  139265344,  22873728,  93126849,  14287168,  49938758,  6424158,   38535997,  17303769,   223741286,
    13042037,  371654973,  15405003,  27590670,  238355873, 23202306,  7211063,   29885745,  11666382,   2294831,
    28705319,  2883855,    41748995,  44044808,  15533365,  238627652, 5179609,   2165922,   4325995,    26870266,
    129107352, 4325508,    215417218, 281413333, 4259979,   7012367,   12321564,  82642086,  73533917,   83953681,
    9899915,   49152906,   16450412,  5899213,   5977944,   85983261,  1049604,   143133901, 42598823,   21431587,
    17568202,  164036716,  363334426, 854574,    480314059, 5506040,   9830842,   8389959,   26544076,   6423152,
    19923840,  55576233,   27531103,  62324787,  393485,    290718111, 265486942, 192873313, 34930912,   26280633,
    20316193,  129369678,  11797637,  15728793,  13894731,  2950219,   48627817,  51314946,  13042199,   55575077,
    99681027,  52756786,   125371311, 10289251,  26480624,  8651629,   7735110,   13893862,  186056829,  14417946,
    44310610,  14549009,   23593491,  36638514,  28181687,  1379358,   8457148,   196283628, 292815457,  2032726,
    2822446,   35520746,   21168764,  15663999,  3343156,   6034128,   18419267,  169018047, 15270010,   4326717,
    155518165, 6816394,    45355988,  133957277, 4915316,   12779621,  20186890,  23593598,  42928406,   5571040,
    58854681,  83297515,   86835622,  387514410, 4587761,   3278508,   106104465, 10552102,  118031820,  67646,
    65799606,  581435603,  19334094,  5046830,   38601420,  28247932,  1573221,   86180347,  108004242,  25428415,
    13369675,  90439941,   131467655, 159123710, 142344744, 28836245,  4326233,   15336606,  28967093,   3539239,
    44172456,  69010298,   5899042,   17826154,  12779812,  280035544, 130090460, 301662218, 20449553,   10223930,
    50987150,  238946689,  117047387, 15532636,  47057086,  14549110,  19268210,  6554539,   53347619,   13501021,
    78970909,  14892192,   39191864,  119999549, 55250469,  247332873, 6227628,   9438295,   10619865,   31589229,
    65915,     43647141,   157680380, 60103468,  67175493,  32179578,  2229875,   131007369, 24382685,   56625294,
    83690225,  34931193,   8258329,   22416606,  18944210,  40763669,  161939604, 62920643,  31588525,   138936476,
    82837791,  101843025,  255066748, 26083611,  53019467,  326633856, 13175888,  81723546,  4391422,    80478385,
    19464283,  52234145,   31523116,  124453696, 24056439,  16385697,  55509342,  44246012,  94964484,   11275933,
    4785087,   11272342,   155975843, 13566561,  149488183, 63901690,  196936202, 12125863,  265158944,  5573994,
    21630556,  1901010,    243859560, 60686459,  63832224,  14025267,  58917964,  100008425, 12789293,   119079284,
    11599988,  100534295,  19005448,  34021818,  96010706,  15993212,  91753025,  18284609,  32899374,   5965050,
    17171034,  74908017,   65539055,  499712074,
};

static const unsigned char plist[] = {
    5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43,
};

LMMP_STATIC_ASSERT(sizeof(info) == 552, "wrong residue table size");
LMMP_STATIC_ASSERT(sizeof(witness) == 4096, "witness must match >> 22");
LMMP_STATIC_ASSERT(sizeof(plist) == 12, "wrong prime count");

static LMMP_NOINLINE mp_hlimb_t choose_second(mp_limb_t n, mp_hlimb_t c) {
    mp_hlimb_t x0  = info[      n %  5];
    mp_hlimb_t x1  = info[5   + n %  7];
    mp_hlimb_t x2  = info[12  + n % 11];
    mp_hlimb_t x3  = info[23  + n % 13];
    mp_hlimb_t x4  = info[36  + n % 17];
    mp_hlimb_t x5  = info[53  + n % 19];
    mp_hlimb_t x6  = info[72  + n % 23];
    mp_hlimb_t x7  = info[95  + n % 29];
    mp_hlimb_t x8  = info[124 + n % 31];
    mp_hlimb_t x9  = info[155 + n % 37];
    mp_hlimb_t x10 = info[192 + n % 41];
    mp_hlimb_t x11 = info[233 + n % 43];
    mp_hlimb_t y = x0 | x1 | x2 | x3 | x4 | x5 | x6 | x7 | x8 | x9 | x10 | x11;
    mp_hlimb_t possible = ~y & (y >> 8) & 127u;
    if (n & 2) possible &= ~89u;
    if (n % 3 == 2) possible &= ~71u;
    mp_hlimb_t bit = (possible & -possible) << 8;
    mp_hlimb_t offer =
        ((mp_hlimb_t)((x0  & bit) != 0) <<  0) | ((mp_hlimb_t)((x1  & bit) != 0) <<  1) |
        ((mp_hlimb_t)((x2  & bit) != 0) <<  2) | ((mp_hlimb_t)((x3  & bit) != 0) <<  3) |
        ((mp_hlimb_t)((x4  & bit) != 0) <<  4) | ((mp_hlimb_t)((x5  & bit) != 0) <<  5) |
        ((mp_hlimb_t)((x6  & bit) != 0) <<  6) | ((mp_hlimb_t)((x7  & bit) != 0) <<  7) |
        ((mp_hlimb_t)((x8  & bit) != 0) <<  8) | ((mp_hlimb_t)((x9  & bit) != 0) <<  9) |
        ((mp_hlimb_t)((x10 & bit) != 0) << 10) | ((mp_hlimb_t)((x11 & bit) != 0) << 11);
    mp_hlimb_t neg =
        ((x0  >> 15) <<  0) | ((x1  >> 15) <<  1) |
        ((x2  >> 15) <<  2) | ((x3  >> 15) <<  3) |
        ((x4  >> 15) <<  4) | ((x5  >> 15) <<  5) |
        ((x6  >> 15) <<  6) | ((x7  >> 15) <<  7) |
        ((x8  >> 15) <<  8) | ((x9  >> 15) <<  9) |
        ((x10 >> 15) << 10) | ((x11 >> 15) << 11);
    if ((n & 7) == 1) {
        if (!offer) offer = neg;
        else if (offer & neg) offer &= neg;
    }
    if (!offer) return 3 + 2 * c;
    /* 低四位给出循环选择起点，越过第 12 项时从头选。 */
    mp_hlimb_t mask = offer & (65535u << (c & 15));
    mp_hlimb_t a = plist[lmmp_tailing_zeros_(mask ? mask : offer)];
    if (!bit && n % 3 == 2 && !(c & 3)) a = 3;
    mp_hlimb_t f = 1 + 2 * (c >> 4);
    /* 43 * 8191^2 < 2^32，两个大数档均有 1 < base < n。 */
    return a * f * f;
}

/* 分界点自身通过前两轮，必须进入第三轮。 */
#define MR2_LIMIT 18014668034958131ULL

/**
 * @brief 判断输入 n 的素性
 * @param n 输入
 * @param loose 编译期量，n<2^62 时，为 true，否则为 false
 * @param two 编译期量，只进行两轮时为 true，否则为 false
 */
static inline bool mr64(mp_limb_t n, bool loose, bool two) {
    mp_hlimb_t bucket = ((mp_hlimb_t)n * 0x3AC69A35u) >> 22;
#if defined(__GNUC__) || defined(__clang__)
    /* 在基底 2 运算期间取表，实际解码留到首轮通过后。 */
    __builtin_prefetch(&witness[bucket], 0, 3);
    for (mp_hlimb_t j = 0; j < 276; j += 32) __builtin_prefetch(&info[j], 0, 3);
    __builtin_prefetch(plist, 0, 3);
#endif
    mp_limb_t m_inv = lmmp_binvert_ulong_(n);
    mp_limb_t one, R2;
#if defined(LMMP_ASM_X64) && (defined(__GNUC__) || defined(__clang__))
    /* 两次除法的高半部分均小于 n，商可放入单 limb。 */
    _udiv128by64to64_(1, 0, n, &one);
    _udiv128by64to64_(one, 0, n, &R2);
#else
    R2 = mont1_R2(n);
    one = mont1_redc(R2, n, m_inv);
#endif
    mp_limb_t m_1 = n - one;
    mp_limb_t d, t;
    ctz_shr_u64(d, n - 1, t);
    mp_limb_t v = powmod_base2(d, R2, n, m_inv, loose);
    if (!sprp_check(v, t, n, m_inv, one, m_1)) return false;

    int ebits = lmmp_limb_bits_(d);
    mp_hlimb_t entry = witness[bucket];
    mp_limb_t bm1 = mont1_mul(choose_second(n, entry & 65535u), R2, n, m_inv);
    if (two) {
        powmod_win3(&v, bm1, d, ebits, n, m_inv);
        return sprp_check(v, t, n, m_inv, one, m_1);
    }
    mp_limb_t bm2 = mont1_mul(3 + 2 * (entry >> 16), R2, n, m_inv);
    mp_limb_t v1, v2;
    powmod2_win3(&v1, &v2, bm1, bm2, d, ebits, n, m_inv, loose);
    if (!sprp_check(v1, t, n, m_inv, one, m_1)) return false;
    return sprp_check(v2, t, n, m_inv, one, m_1);
}

LMMP_NOINLINE bool lmmp_is_prime_ulong_notrial_(mp_limb_t n) {
    lmmp_param_assert(n > 2);
    lmmp_param_assert(n % 2 == 1);
    if (n <= MP_HLIMB_MAX) return lmmp_is_prime_uint_notrial_((mp_hlimb_t)n);
    if (n < MR2_LIMIT) return mr64(n, true, true);
    if (n < ((mp_limb_t)1 << 62)) return mr64(n, true, false);
    return mr64(n, false, false);
}

bool lmmp_is_prime_ulong_(mp_limb_t n) {
    if (n == 2)
        return true;
    if (n % 2 == 0 || n <= 1)
        return false;
    if (n <= MP_HLIMB_MAX) {
        int judge = lmmp_is_prime_table_(n);
        if (judge == 0) {
            return false;
        } else if (judge == 1) {
            return true;
        }
    }
    if (trial_div35711(n))
        return false;
    return lmmp_is_prime_ulong_notrial_(n);
}

bool lmmp_is_prime_ulong_ctx_(mp_limb_t n, lmmp_prime_ctx_t* ctx) {
    prime_ctx_enter_1_(ctx, n);
    if (ctx != NULL) {
        if (ctx->current.result == LMMP_PRIME_COMPOSITE) return false;
        if (ctx->current.result == LMMP_PRIME_PROVEN) return true;
    }

    if (n == 2) {
        prime_ctx_record_proven_(ctx, false);
        return true;
    }
    if (n % 2 == 0 || n <= 1) {
        prime_ctx_record_composite_(ctx);
        return false;
    }
    if (n <= MP_HLIMB_MAX) {
        int judge = lmmp_is_prime_table_((mp_hlimb_t)n);
        if (judge == 0) {
            prime_ctx_record_composite_(ctx);
            return false;
        } else if (judge == 1) {
            prime_ctx_record_proven_(ctx, false);
            return true;
        }
    }
    if (prime_ctx_effective_sieved_(ctx) < 11) {
        if (trial_div35711(n)) {
            prime_ctx_record_composite_(ctx);
            return false;
        }
        prime_ctx_record_sieved_verified_(ctx, 11);
    }

    bool ok = lmmp_is_prime_ulong_notrial_(n);
    if (ok)
        prime_ctx_record_proven_(ctx, false);
    else
        prime_ctx_record_composite_(ctx);
    return ok;
}

/* 1 limb 蒙域模加：a+b mod n（a,b < n） */
static inline mp_limb_t u64_mont_add(mp_limb_t a, mp_limb_t b, mp_limb_t n) {
    mp_limb_t s = a + b;
    if (s < a || s >= n) s -= n;
    return s;
}

/* 1 limb 蒙域模减：a-b mod n（a,b < n） */
static inline mp_limb_t u64_mont_sub(mp_limb_t a, mp_limb_t b, mp_limb_t n) {
    mp_limb_t r = a - b;
    if (a < b) r += n;
    return r;
}

/* 1 limb 蒙域取负：-a mod n（a < n） */
static inline mp_limb_t u64_mont_neg(mp_limb_t a, mp_limb_t n) {
    return a == 0 ? 0 : n - a;
}

/* 1 limb 蒙域模幂：bm^d（蒙域表示，ebits 为 d 的有效位数） */
static inline mp_limb_t u64_powmod_mont(
    mp_limb_t bm, mp_limb_t d, int ebits, mp_limb_t n, mp_limb_t ninv, mp_limb_t one
) {
    mp_limb_t v = one;
    for (int bit = ebits - 1; bit >= 0; bit--) {
        v = mont1_mul(v, v, n, ninv);
        if ((d >> bit) & 1) v = mont1_mul(v, bm, n, ninv);
    }
    return v;
}

bool lmmp_sprp_test_ulong_(mp_limb_t n, mp_limb_t base, lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(n > 2);
    lmmp_param_assert((n & 1) == 1);
    lmmp_param_assert(base >= 2);
    lmmp_param_assert(base <= n - 2);

    prime_ctx_enter_1_(ctx, n);
    if (ctx != NULL) {
        int cached = lmmp_prime_ctx_query_sprp_1_(ctx, base);
        if (cached != LMMP_PRIME_TRUTH_UNKNOWN) return cached == LMMP_PRIME_TRUTH_YES;
    }

    mp_limb_t ninv, R2, one, m1, d, t;
    int ebits;
    if (ctx != NULL) {
        prime_ctx_prepare_1_(ctx, n);
        ninv = ctx->cache.c1.ninv;
        R2 = ctx->cache.c1.R2;
        one = ctx->cache.c1.one;
        m1 = ctx->cache.c1.m1;
        d = ctx->cache.c1.d;
        t = ctx->cache.c1.t;
        ebits = ctx->cache.c1.ebits;
    } else {
        ninv = lmmp_binvert_ulong_(n);
#if defined(LMMP_ASM_X64) && (defined(__GNUC__) || defined(__clang__))
        _udiv128by64to64_(1, 0, n, &one);
        _udiv128by64to64_(one, 0, n, &R2);
#else
        R2 = mont1_R2(n);
        one = mont1_redc(R2, n, ninv);
#endif
        m1 = n - one;
        ctz_shr_u64(d, n - 1, t);
        ebits = lmmp_limb_bits_(d);
    }

    mp_limb_t bm = mont1_mul(base, R2, n, ninv);
    mp_limb_t v = u64_powmod_mont(bm, d, ebits, n, ninv, one);
    bool pass = sprp_check(v, t, n, ninv, one, m1) != 0;
    prime_ctx_record_sprp_1_(ctx, base, pass);
    return pass;
}

/* (b|A) 二进制算法：A 为奇数，0 <= b < A */
static inline int jacobi_small_u64(mp_limb_t b, mp_limb_t A) {
    int sign = 1;
    if (b == 0) return 0;
    for (;;) {
        int tz = lmmp_tailing_zeros_(b);
        b >>= tz;
        if ((tz & 1) && ((A & 7) == 3 || (A & 7) == 5)) sign = -sign;
        if (b == 1) return sign;
        if (b < A) {
            mp_limb_t s = b;
            b = A;
            A = s;
            if ((b & 3) == 3 && (A & 3) == 3) sign = -sign;
        }
        b -= A;
        if (b == 0) return 0;
    }
}

/* (±Dabs|n)：Dabs 为奇数，n 为 1 limb 奇数 */
static inline int jacobi_D_u64(mp_hlimb_t Dabs, int Dneg, mp_limb_t n) {
    mp_limb_t A = Dabs;
    mp_limb_t b = n % A;
    int sign = 1;
    if ((A & 3) == 3 && (n & 3) == 3) sign = -sign;
    sign *= jacobi_small_u64(b, A);
    if (sign == 0) return 0;
    if (Dneg && (n & 3) == 3) sign = -sign;
    return sign;
}

bool lmmp_strong_lucas_test_ulong_(mp_limb_t n, lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(n > 2);
    lmmp_param_assert((n & 1) == 1);

    prime_ctx_enter_1_(ctx, n);
    bool want_bfw = prime_ctx_want_bfw_(ctx);
    if (ctx != NULL) {
        int cached = want_bfw ? ctx->current.lucas_bfw : ctx->current.lucas_std;
        if (cached != LMMP_PRIME_TRUTH_UNKNOWN) return cached == LMMP_PRIME_TRUTH_YES;
    }

    mp_hlimb_t Dabs = 5;
    int Dneg = 0;
    for (;;) {
        int j = jacobi_D_u64(Dabs, Dneg, n);
        if (j == 0) {
            mp_limb_t g = lmmp_gcd_1_(&n, 1, (mp_limb_t)Dabs);
            if (g < n) {
                prime_ctx_record_lucas_(ctx, 0, 0);
                return false;
            }
            /* g == n（如 n = 5, 7, 11 等）：跳过该 D 继续搜索 */
        } else if (j == -1) {
            break;
        }
        Dabs += 2;
        Dneg ^= 1;
        if (Dabs == 17) {
            mp_limb_t rem;
            (void)lmmp_sqrt_1_(&rem, n);
            bool is_sq = (rem == 0);
            prime_ctx_record_square_(ctx, is_sq);
            if (is_sq) {
                prime_ctx_record_lucas_(ctx, 0, 0);
                return false;
            }
        }
    }
    prime_ctx_record_square_(ctx, false);

    mp_limb_t ninv, R2, one;
    if (ctx != NULL) {
        prime_ctx_prepare_1_(ctx, n);
        ninv = ctx->cache.c1.ninv;
        R2 = ctx->cache.c1.R2;
        one = ctx->cache.c1.one;
    } else {
        ninv = lmmp_binvert_ulong_(n);
#if defined(LMMP_ASM_X64) && (defined(__GNUC__) || defined(__clang__))
        _udiv128by64to64_(1, 0, n, &one);
        _udiv128by64to64_(one, 0, n, &R2);
#else
        R2 = mont1_R2(n);
        one = mont1_redc(R2, n, ninv);
#endif
    }

    mp_limb_t Qabs = Dneg ? (mp_limb_t)((Dabs + 1) / 4) : (mp_limb_t)((Dabs - 1) / 4);
    mp_limb_t Qm = mont1_mul(Qabs % n, R2, n, ninv);
    if (!Dneg) Qm = u64_mont_neg(Qm, n);

    mp_limb_t d, s;
    if (n == LIMB_MAX) {
        s = 64;
        d = 1;
    } else {
        ctz_shr_u64(d, n + 1, s);
    }

    mp_limb_t Vk = one;
    mp_limb_t Vk1 = u64_mont_sub(one, u64_mont_add(Qm, Qm, n), n);
    mp_limb_t Qk = Qm;
    mp_limb_t Qk1 = mont1_mul(Qm, Qm, n, ninv);

    for (int i = lmmp_limb_bits_(d) - 2; i >= 0; i--) {
        if ((d >> i) & 1) {
            mp_limb_t u = mont1_mul(Vk, Vk1, n, ninv);
            mp_limb_t w = mont1_mul(Vk1, Vk1, n, ninv);
            mp_limb_t r = u64_mont_add(Qk1, Qk1, n);
            Vk = u64_mont_sub(u, Qk, n);
            Vk1 = u64_mont_sub(w, r, n);
            Qk = mont1_mul(Qk, Qk1, n, ninv);
            Qk1 = mont1_mul(Qk1, Qk1, n, ninv);
        } else {
            mp_limb_t u = mont1_mul(Vk, Vk, n, ninv);
            mp_limb_t w = mont1_mul(Vk, Vk1, n, ninv);
            mp_limb_t r = u64_mont_add(Qk, Qk, n);
            Vk = u64_mont_sub(u, r, n);
            Vk1 = u64_mont_sub(w, Qk, n);
            w = mont1_mul(Qk, Qk, n, ninv);
            Qk1 = mont1_mul(w, Qm, n, ninv);
            Qk = w;
        }
    }

    int std_ok = (Vk == 0) || (u64_mont_add(Vk1, Vk1, n) == Vk);
    mp_limb_t u = mont1_mul(Vk, Vk, n, ninv);
    for (s--; s > 0; s--) {
        mp_limb_t r = u64_mont_add(Qk, Qk, n);
        Vk = u64_mont_sub(u, r, n);
        Qk = mont1_mul(Qk, Qk, n, ninv);
        u = mont1_mul(Vk, Vk, n, ninv);
        if (Vk == 0) std_ok = 1;
    }

    int bfw_ok = 0;
    if (std_ok) {
        bfw_ok = 1;
        if (u64_mont_sub(u, u64_mont_add(Qk, Qk, n), n) != u64_mont_add(Qm, Qm, n)) {
            bfw_ok = 0;
        } else if (Qk != Qm && Qk != u64_mont_neg(Qm, n)) {
            bfw_ok = 0;
        }
    }

    prime_ctx_record_lucas_(ctx, std_ok, bfw_ok);
    return want_bfw ? (bfw_ok != 0) : (std_ok != 0);
}

// 64位内最大的质数
#define ULONG_PRIME_MAX 0xFFFFFFFFFFFFFFC5ull
#define ULONG_PRIME_MIN 2

static inline int trial_div16(mp_limb_t n) {
    return trial_div35711(n)
        || n % 13 == 0 || n % 17 == 0 || n % 19 == 0 || n % 23 == 0
        || n % 29 == 0 || n % 31 == 0 || n % 37 == 0 || n % 41 == 0
        || n % 43 == 0 || n % 47 == 0 || n % 53 == 0 || n % 59 == 0
        || n % 61 == 0 || n % 67 == 0 || n % 71 == 0;
}

mp_limb_t lmmp_next_prime_ulong_(mp_limb_t n) {
    if (n < prime_short_table[PRIME_SHORT_TABLE_SIZE - 1]) {
        mp_qlimb_t idx = lmmp_prime_cnt16_(n);
        return prime_short_table[idx];
    } else if (n >= ULONG_PRIME_MAX) {
        return LIMB_MAX;
    } else {
        n += (n % 2 == 0) ? 1 : 2;
        while (1) {
            if (trial_div16(n)) {
                n += 2;
            } else {
                if (lmmp_is_prime_ulong_notrial_(n)) {
                    return n;
                } else {
                    n += 2;
                }
            }
        }
    }
}

mp_limb_t lmmp_prev_prime_ulong_(mp_limb_t n) {
    if (n < ULONG_PRIME_MIN) {
        return 0;
    } else if (n < PRIME_SHORT_TABLE_N) {
        mp_qlimb_t idx = lmmp_prime_cnt16_(n);
        return prime_short_table[idx - 1];
    } else {
        n -= (n % 2 == 0) ? 1 : 0;
        while (1) {
            if (trial_div16(n)) {
                n -= 2;
            } else {
                if (lmmp_is_prime_ulong_notrial_(n)) {
                    return n;
                } else {
                    n -= 2;
                }
            }
        }
    }
}
