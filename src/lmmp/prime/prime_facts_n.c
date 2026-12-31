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

#include <string.h>

#include "impl/lmmp_macro.h"
#include "prime/prime_ctx_n.h"


typedef prime_ctx_sprp1_entry_t fact_t;
typedef prime_ctx_info_t info_t;

LMMP_STATIC_ASSERT(sizeof(fact_t) == 16, "single-limb base record");

/* 基底 2 独立于普通表。其余槽号按正整数大小排列，移动索引不移动事实。 */
static unsigned lower_bound_(const info_t* cur, mp_limb_t a) {
    unsigned l = 0, r = cur->sprp1_cnt;
    while (l < r) {
        unsigned m = (l + r) / 2;
        if (cur->sprp1[cur->order[m]].base < a) l = m + 1;
        else r = m;
    }
    return l;
}

static const fact_t* find_(const info_t* cur, mp_limb_t a) {
    if (a == 2) return &cur->two;
    unsigned pos = lower_bound_(cur, a);
    if (pos == cur->sprp1_cnt) return NULL;
    const fact_t* e = &cur->sprp1[cur->order[pos]];
    return e->base == a ? e : NULL;
}

static unsigned jacobi2_(const info_t* cur) {
    unsigned r = (unsigned)(cur->n_lo & 7);
    return r == 3 || r == 5 ? PRIME_J_NEG : PRIME_J_POS;
}

/* 方法 A 依次检查 5,-7,9,...。末项以前的带符号候选均为正号。
   返回正基底 a 的符号编码，0 表示未知。 */
unsigned prime_ctx_jacobi_(const info_t* cur, mp_limb_t a) {
    if (a == 2) return jacobi2_(cur);
    if ((a & 1) && a >= 5 && a <= cur->last_dabs) {
        int j = a < cur->last_dabs ? 1 : cur->last_j;
        if (j == 0) return PRIME_J_ZERO;
        if (a & cur->n_lo & 2) j = -j;
        return j > 0 ? PRIME_J_POS : PRIME_J_NEG;
    }
    const fact_t* e = find_(cur, a);
    if (!e) return 0;
    if (e->mr == LMMP_PRIME_TRUTH_YES && e->level != PRIME_LEVEL_UNKNOWN)
        return e->level == cur->v2_nm1 ? PRIME_J_NEG : PRIME_J_POS;
    return e->aux & PRIME_J_MASK;
}

static unsigned fermat_(const info_t* cur, const fact_t* e) {
    if (e->mr == LMMP_PRIME_TRUTH_YES ||
        (e->level != PRIME_LEVEL_UNKNOWN && e->level < cur->v2_nm1)) return PRIME_F_YES;
    return e->aux & PRIME_F_MASK;
}

/* 满表时只有独立事实可让出最大的纯推导基底。查找失败不改变索引。 */
static fact_t* insert_(info_t* cur, unsigned pos, bool replaceable) {
    unsigned slot = cur->sprp1_cnt;
    if (slot == PRIME_CTX_SPRP1_CAP) {
        if (replaceable) return NULL;
        unsigned i = slot;
        do {
            if (!i) return NULL;
            slot = cur->order[--i];
        } while (!(cur->sprp1[slot].aux & PRIME_REPLACEABLE));
        --cur->sprp1_cnt;
        memmove(cur->order + i, cur->order + i + 1, cur->sprp1_cnt - i);
        if (i < pos) --pos;
    }
    memmove(cur->order + pos + 1, cur->order + pos, cur->sprp1_cnt - pos);
    cur->order[pos] = (mp_byte_t)slot;
    ++cur->sprp1_cnt;
    return &cur->sprp1[slot];
}

/* 外部前提登记失败不改变上下文。内部实算即使无槽也要保留总体合数结论。 */
static bool merge_(lmmp_prime_n_ctx_t* ctx, fact_t e, bool external) {
    info_t* cur = &ctx->current;
    unsigned pos = e.base == 2 ? 0 : lower_bound_(cur, e.base);
    fact_t* dst = e.base == 2 ? &cur->two :
        pos < cur->sprp1_cnt ? &cur->sprp1[cur->order[pos]] : NULL;
    if (dst && dst->base == e.base) {
        lmmp_debug_assert(dst->mr < 0 || e.mr < 0 || dst->mr == e.mr);
        lmmp_debug_assert(dst->level == PRIME_LEVEL_UNKNOWN || e.level == PRIME_LEVEL_UNKNOWN ||
                          dst->level == e.level);
#if LMMP_DEBUG_ASSERT_CHECK == 1
        /* 每个分类都只有一个真值。按位合并前排除不同非零编码。 */
        for (unsigned mask = PRIME_J_MASK; mask <= PRIME_H_MASK; mask <<= 2)
            lmmp_debug_assert(!(dst->aux & mask) || !(e.aux & mask) ||
                              (dst->aux & mask) == (e.aux & mask));
        if (dst->group == e.group && dst->tag != PRIME_TAG_UNKNOWN && e.tag != PRIME_TAG_UNKNOWN)
            lmmp_debug_assert(dst->tag == e.tag);
#endif
        if (dst->mr >= 0) e.mr = dst->mr;
        if (dst->level != PRIME_LEVEL_UNKNOWN) e.level = dst->level;
        if (dst->tag != PRIME_TAG_UNKNOWN) {
            e.tag = dst->tag;
            e.group = dst->group;
        }
        /* 独立证据只能增强。首次为基底 2 登记时也不允许替换。 */
        e.aux |= dst->aux & ~PRIME_REPLACEABLE;
        if (!(dst->aux & PRIME_REPLACEABLE)) e.aux &= (mp_byte_t)~PRIME_REPLACEABLE;
    } else {
        dst = insert_(cur, pos, (e.aux & PRIME_REPLACEABLE) != 0);
        if (!dst && external) return false;
    }
    unsigned j = e.base == 2 ? jacobi2_(cur) : e.aux & PRIME_J_MASK;
    unsigned half = e.aux & PRIME_H_MASK;
    if (j == PRIME_J_ZERO) e.aux |= PRIME_F_NO;
    if (half == PRIME_H_POS || half == PRIME_H_NEG) e.aux |= PRIME_F_YES;
    if (half == PRIME_H_NEG) {
        e.mr = LMMP_PRIME_TRUTH_YES;
        j = PRIME_J_NEG;
    } else if (half == PRIME_H_OTHER || (e.aux & PRIME_F_MASK) == PRIME_F_NO ||
               (half == PRIME_H_POS && j == PRIME_J_NEG)) {
        e.mr = LMMP_PRIME_TRUTH_NO;
    }
    if (e.mr == LMMP_PRIME_TRUTH_YES && j == PRIME_J_NEG &&
        cur->v2_nm1 > 0 && cur->v2_nm1 < PRIME_LEVEL_UNKNOWN) {
        lmmp_debug_assert(e.level == PRIME_LEVEL_UNKNOWN || e.level == cur->v2_nm1);
        e.level = (mp_hlimb_t)cur->v2_nm1;
        if (e.level == 1) e.tag = 4;
    }
    if (e.mr == LMMP_PRIME_TRUTH_NO) prime_ctx_record_composite_(ctx);
    if (j == PRIME_J_NEG || (e.mr == LMMP_PRIME_TRUTH_YES &&
        e.level != PRIME_LEVEL_UNKNOWN && e.level == cur->v2_nm1))
        prime_ctx_record_square_(ctx, false);
    if (e.base == 2 && e.mr >= 0)
        cur->sprp2_m1 = e.mr && j == PRIME_J_NEG;

    if (!dst) return false;
    *dst = e;
    return true;
}

bool prime_ctx_merge_(lmmp_prime_n_ctx_t* ctx, fact_t e) {
    return merge_(ctx, e, false);
}

static bool assume_(lmmp_prime_n_ctx_t* ctx, mp_limb_t a, unsigned aux) {
    lmmp_param_assert(ctx != NULL && ctx->nn >= 3 && (ctx->np[0] & 1));
    lmmp_param_assert(a >= 2);
#if LMMP_DEBUG_PARAM_ASSERT_CHECK == 1
    unsigned j = prime_ctx_jacobi_(&ctx->current, a);
    const fact_t* old = find_(&ctx->current, a);
    lmmp_param_assert(!j || (aux == PRIME_UNIT ? j != PRIME_J_ZERO : j == aux));
    if (aux == PRIME_J_NEG) lmmp_param_assert(ctx->current.is_square != LMMP_PRIME_TRUTH_YES);
    if (aux == PRIME_J_ZERO && old)
        lmmp_param_assert(!(old->aux & PRIME_UNIT) && fermat_(&ctx->current, old) != PRIME_F_YES);
#endif
    fact_t e = prime_fact_(a, LMMP_PRIME_TRUTH_UNKNOWN, PRIME_LEVEL_UNKNOWN);
    e.aux = (mp_byte_t)aux;
    if (!merge_(ctx, e, true)) return false;
    ctx->current.has_external_facts = true;
    return true;
}

bool lmmp_prime_n_ctx_assume_coprime_1_(lmmp_prime_n_ctx_t* ctx, mp_limb_t base) {
    return assume_(ctx, base, PRIME_UNIT);
}

bool lmmp_prime_n_ctx_assume_jacobi_1_(lmmp_prime_n_ctx_t* ctx, mp_limb_t base, int j) {
    lmmp_param_assert(j >= -1 && j <= 1);
    return assume_(ctx, base, j == 0 ? PRIME_J_ZERO : j > 0 ? PRIME_J_POS : PRIME_J_NEG);
}

bool lmmp_prime_n_ctx_has_external_facts_(const lmmp_prime_n_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.has_external_facts;
}

/* 单基底幂。拒绝截断在 s 时不能假设 Fermat 通过，只能沿平方链前移。 */
static bool power_(const info_t* cur, const fact_t* a, unsigned k, fact_t* out) {
    unsigned v = (unsigned)lmmp_tailing_zeros_(k);
    if (a->mr < 0) return false;
    if (k == 1) {
        *out = *a;
        return true;
    }
    mp_hlimb_t h = a->level;
    if (!a->mr) {
        if (fermat_(cur, a) != PRIME_F_YES) {
            if (h == PRIME_LEVEL_UNKNOWN || (k & (k - 1)) || v >= h) return false;
            *out = prime_fact_(0, 0, PRIME_LEVEL_UNKNOWN);
        } else if (h == PRIME_LEVEL_UNKNOWN) {
            if (v && (cur->v2_nm1 < 0 || v < cur->v2_nm1)) return false;
            *out = prime_fact_(0, v != 0, v ? 0 : PRIME_LEVEL_UNKNOWN);
        } else {
            *out = prime_fact_(0, v >= h, v >= h ? 0 : h - v);
        }
        return true;
    }
    mp_hlimb_t r = h == PRIME_LEVEL_UNKNOWN ? h : h > v ? h - v : 0;
    *out = prime_fact_(0, 1, r);
    if (r >= 2 && r != PRIME_LEVEL_UNKNOWN && a->tag != PRIME_TAG_UNKNOWN) {
        unsigned shift = (h > 3 ? h - 3 : 0) - (r > 3 ? r - 3 : 0);
        out->tag = (mp_byte_t)((a->tag * (k >> shift)) & 7);
        out->group = a->group;
    }
    return true;
}

static bool unit_(const info_t* cur, const fact_t* a) {
    unsigned j = a->aux & PRIME_J_MASK;
    return (a->aux & PRIME_UNIT) || j == PRIME_J_POS || j == PRIME_J_NEG ||
           fermat_(cur, a) == PRIME_F_YES;
}

/* x/y 仅用于已核实的整数整除，分子可逆时分母也可逆。
   h>3 时投影为 x_(h-3)，在较高一侧的层上对齐。若乘积投影为 1，
   低层信息已丢失，不能从这一步断定 MR 通过。 */
static bool pair_(const info_t* cur, const fact_t* x, const fact_t* y, bool divide, fact_t* out) {
    if (!divide && x == y) return power_(cur, x, 2, out);
    if (x->mr < 0 || y->mr < 0) return false;
    if (divide && !unit_(cur, y) && !unit_(cur, x)) return false;
    if (x->level == PRIME_LEVEL_UNKNOWN || y->level == PRIME_LEVEL_UNKNOWN) return false;
    const fact_t* hi = x->level >= y->level ? x : y;
    mp_hlimb_t h = hi->level;
    if (!x->mr || !y->mr) {
        if (!x->mr && !y->mr && x->level == y->level) return false;
        *out = prime_fact_(0, x->level != y->level && hi->mr, h);
        return true;
    }
    if (x->tag == PRIME_TAG_UNKNOWN || y->tag == PRIME_TAG_UNKNOWN ||
        (x->level >= 2 && y->level >= 2 && x->group != y->group)) {
        if (x->level == y->level) return false;
        *out = prime_fact_(0, 1, h);
        return true;
    }
    unsigned shift = h > 3 ? h - 3 : 0;
    unsigned dx = shift - (x->level > 3 ? x->level - 3 : 0);
    unsigned dy = shift - (y->level > 3 ? y->level - 3 : 0);
    unsigned a = dx >= 3 ? 0 : (unsigned)x->tag << dx;
    unsigned b = dy >= 3 ? 0 : (unsigned)y->tag << dy;
    unsigned p = (divide ? a - b : a + b) & 7;
    if (!p && shift) return false;
    unsigned height = (p & 1) ? 3 : (p & 2) ? 2 : p ? 1 : 0;
    *out = prime_fact_(0, 1, shift + height);
    if (out->level >= 2 && (!shift || height == 3)) {
        out->tag = (mp_byte_t)p;
        out->group = hi->group;
    }
    return true;
}

/* 下标 -1 表示已登记的基底 2。 */
static const fact_t* at_(const info_t* cur, int i) {
    return i < 0 ? &cur->two : &cur->sprp1[cur->order[i]];
}

/* 只尝试已经找到的一条等式 q=weak*other。须在登记 q 可能让出旧槽之前调用。 */
void prime_ctx_refine_(lmmp_prime_n_ctx_t* ctx, const prime_ctx_refine_t* pending, const fact_t* product) {
    const fact_t* weak = pending->weak;
    fact_t extra;
    if (!weak || !pair_(&ctx->current, product, pending->other, true, &extra)) return;
    if (extra.mr != weak->mr || extra.level != weak->level || extra.tag == PRIME_TAG_UNKNOWN) return;
    extra.base = weak->base;
    extra.aux = weak->aux;
    prime_ctx_merge_(ctx, extra);
}

static bool products_(const info_t* cur, int l, u128 target, const fact_t* den, fact_t* out,
                      prime_ctx_refine_t* pending) {
    int r = cur->sprp1_cnt - 1;
    while (l <= r) {
        const fact_t* x = at_(cur, l);
        const fact_t* y = at_(cur, r);
        u128 p = (u128)x->base * y->base;
        if (p == target) {
            fact_t tmp;
            if (pair_(cur, x, y, false, &tmp)) {
                if (!den) {
                    *out = tmp;
                    return true;
                }
                if (pair_(cur, &tmp, den, true, out)) return true;
            } else if (pending && !pending->weak && x->mr == 1 && y->mr == 1 &&
                       x->level == y->level && x->level != PRIME_LEVEL_UNKNOWN &&
                       (x->tag == PRIME_TAG_UNKNOWN) != (y->tag == PRIME_TAG_UNKNOWN)) {
                pending->weak = x->tag == PRIME_TAG_UNKNOWN ? x : y;
                pending->other = pending->weak == x ? y : x;
            }
        }
        if (p <= target) ++l;
        if (p >= target) --r;
    }
    return false;
}

/* q^k 拒绝可排除 q 通过。通过指数的 gcd 为 2 的幂时，结合最低
   2 进赋值对应的非零层反推 q。奇数在模 8 下自逆。 */
static bool reverse_(const info_t* cur, mp_limb_t q, mp_limb_t hi, fact_t* out, unsigned* aux) {
    mp_limb_t gcd = 0;
    const fact_t* best = NULL;
    unsigned min_v = LIMB_BITS, odd = 0;
    u128 p = (u128)q * q;
    for (unsigned k = 2; p <= hi; ++k, p *= q) {
        const fact_t* a = find_(cur, (mp_limb_t)p);
        if (!a || a->mr < 0) continue;
        unsigned v = (unsigned)lmmp_tailing_zeros_(k);
        /* M(q^(2^s)) 等价于 F(q)，M(q^(2^(s-1))) 等价于半指数为正负一。
           仅用已经访问到的幂，不再补做平方。 */
        if (!(k & (k - 1))) {
            if (v == cur->v2_nm1) *aux |= a->mr ? PRIME_F_YES : PRIME_F_NO;
            if (v + 1 == cur->v2_nm1) {
                if (!a->mr) *aux |= PRIME_H_OTHER;
                else if (!a->level) {
                    *aux |= PRIME_H_POS | PRIME_F_YES;
                    if (prime_ctx_jacobi_(cur, q) == PRIME_J_NEG) {
                        *out = prime_fact_(q, 0, PRIME_LEVEL_UNKNOWN);
                        return true;
                    }
                } else if (a->level == 1) *aux |= PRIME_H_NEG | PRIME_F_YES;
            }
        }
        if (!a->mr) {
            *out = prime_fact_(q, 0, PRIME_LEVEL_UNKNOWN);
            return true;
        }
        if (v < min_v) {
            min_v = v;
            best = a;
            odd = k >> v;
        }
        gcd = gcd ? lmmp_gcd_11_(gcd, k) : k;
        if (gcd & (gcd - 1)) continue;
        if (gcd != 1 && (!best->level || best->level == PRIME_LEVEL_UNKNOWN)) continue;
        *out = prime_fact_(q, 1, (mp_bitcnt_t)best->level + min_v);
        if (out->level != PRIME_LEVEL_UNKNOWN && best->tag != PRIME_TAG_UNKNOWN &&
            best->level >= 2 && (!min_v || best->level >= 3)) {
            out->tag = (mp_byte_t)((odd * best->tag) & 7);
            out->group = best->group;
        }
        return true;
    }
    return false;
}

/* 对已登记因子连续约除，不分解剩余整数。失败后仍试被小因子遮住的整次幂。 */
static bool strip_(const info_t* cur, int first, mp_limb_t q, fact_t* out) {
    mp_limb_t rem = q;
    fact_t acc;
    bool used = false;
    for (int i = first; i < cur->sprp1_cnt && rem > 1; ++i) {
        const fact_t* a = at_(cur, i);
        if ((u128)a->base * a->base > rem) {
            const fact_t* last = find_(cur, rem);
            if (used && last && pair_(cur, &acc, last, false, out)) return true;
            break;
        }
        if (a->mr < 0 || rem % a->base) continue;
        if (!used) first = i;
        unsigned k = 0;
        do {
            rem /= a->base;
            ++k;
        } while (!(rem % a->base));
        fact_t term, next;
        if (!power_(cur, a, k, &term) || (used && !pair_(cur, &acc, &term, false, &next))) {
            rem = q;
            used = true;
            break;
        }
        acc = used ? next : term;
        used = true;
    }
    if (rem == 1) {
        *out = acc;
        return true;
    }
    if (!used) return false;
    for (int i = first + 1; i < cur->sprp1_cnt; ++i) {
        const fact_t* a = at_(cur, i);
        u128 p = (u128)a->base * a->base;
        if (p > q) break;
        unsigned k = 2;
        while (p < q) {
            p *= a->base;
            ++k;
        }
        if (p == q && power_(cur, a, k, out)) return true;
    }
    return false;
}

static bool relations_(const info_t* cur, mp_limb_t q, fact_t* out, prime_ctx_refine_t* pending,
                       unsigned* aux) {
    int first = cur->two.mr >= 0 ? -1 : 0;
    int end = cur->sprp1_cnt - 1;
    if (end < first) return false;
    if (cur->two.mr == LMMP_PRIME_TRUTH_YES && LMMP_POW2_Q(q))
        return power_(cur, &cur->two, (unsigned)lmmp_tailing_zeros_(q), out);

    mp_limb_t lo = at_(cur, first)->base, hi = at_(cur, end)->base;
    u128 lo2 = (u128)lo * lo, hi2 = (u128)hi * hi;
    if (lo2 <= q && q <= hi2 && products_(cur, first, q, NULL, out, pending)) return true;
    if ((u128)q * lo <= hi) {
        int l = first, r = first + 1;
        while (r <= end) {
            const fact_t* y = at_(cur, l);
            const fact_t* x = at_(cur, r);
            u128 p = (u128)q * y->base;
            if (p == x->base && pair_(cur, x, y, true, out)) return true;
            if (p <= x->base) ++l;
            if (p >= x->base || r <= l) ++r;
        }
    }
    if ((u128)q * q <= hi && reverse_(cur, q, hi, out, aux)) return true;
    if (lo2 <= q && strip_(cur, first, q, out)) return true;

    /* q*w=x*y，最多四个小分母。搜索不足只影响命中率。 */
    if (q < 64 && lo2 <= q * 63) {
        while (end >= first && at_(cur, end)->base >= 64) --end;
        for (unsigned tries = 0; first <= end && tries < 4;) {
            bool high = q < lo || (q <= hi && (tries & 1));
            const fact_t* w = at_(cur, high ? end-- : first++);
            u128 target = (u128)q * w->base;
            if (target < lo2 || target > hi2 || w->mr < 0) continue;
            ++tries;
            if (products_(cur, cur->two.mr >= 0 ? -1 : 0, target, w, out, NULL)) return true;
        }
    }
    return false;
}

fact_t prime_ctx_infer_(const info_t* cur, mp_limb_t base, prime_ctx_refine_t* pending) {
    const fact_t* old = find_(cur, base);
    fact_t e;
    if (old && old->mr >= 0) {
        e = *old;
        /* 精确命中无需再次写回，原记录的可替换性不变。 */
        e.aux &= (mp_byte_t)~PRIME_REPLACEABLE;
        return e;
    }
    unsigned aux = 0;
    if (base == cur->last_dabs && !cur->last_j) {
        e = prime_fact_(base, 0, PRIME_LEVEL_UNKNOWN);
        aux = PRIME_J_ZERO | PRIME_F_NO;
    } else if (!relations_(cur, base, &e, pending, &aux)) {
        e = old ? *old : prime_fact_(base, LMMP_PRIME_TRUTH_UNKNOWN, PRIME_LEVEL_UNKNOWN);
        e.aux |= (mp_byte_t)aux;
        return e;
    }
    e.base = base;
    e.aux = (mp_byte_t)(aux | PRIME_REPLACEABLE);
    return e;
}
