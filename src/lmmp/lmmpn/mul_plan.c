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

#include "impl/mul_ssa.h"
#include "impl/inlines.h"
#include "impl/lmmp_macro.h"
#include "impl/mul_plan.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"

LMMP_VECT_CONSERVATIVE

/**
 * @brief 变换缓存计划内部结构
 */
struct lmmp_mul_plan_s {
    mp_hlimb_t      backend; /* 底层引擎类型（lmmp_mul_backend_t） */
    mp_hlimb_t         kind; /* 计划种类（lmmp_plan_kind_t） */
    mp_size_t            nb; /* 被缓存操作数的原始 limb 长度 */
    mp_size_t           aux; /* MULLO 存截断长度 n；MERSENNE 存预旋转量 rot；FULL 置 0 */
    lmmp_ssa_plan_t payload; /* SSA 后端载荷 */
};

/* 头、后端载荷、谱及补偿低段共用一个独立块。 */
lmmp_mul_plan_t lmmp_ssa_plan_alloc_(
    lmmp_plan_kind_t     kind,
    mp_size_t              nb,
    mp_size_t             aux,
    mp_size_t           limbs,
    lmmp_ssa_plan_t** payload,
    mp_ptr*              base
) {
    const size_t mask = LMMP_MAX_ALIGN - 1;
    size_t offset = (sizeof(struct lmmp_mul_plan_s) + mask) & ~mask;
    lmmp_mul_plan_t plan = lmmp_temp_alloc_independent(offset + lmmp_alloc_bytes(limbs, sizeof(mp_limb_t)));
    plan->backend = LMMP_MUL_BACKEND_SSA;
    plan->kind = kind;
    plan->nb = nb;
    plan->aux = aux;
    *payload = &plan->payload;
    *base = (mp_ptr)((mp_byte_t*)plan + offset);
    return plan;
}

void lmmp_mul_plan_free_(lmmp_mul_plan_t plan) {
    if (plan != NULL)
        lmmp_temp_free_independent(plan);
}

lmmp_mul_plan_t lmmp_mul_mersenne_plan_create_(
    mp_size_t rn, mp_srcptr numb, mp_size_t nb, mp_size_t rot, mp_size_t repeats
) {
    return lmmp_ssa_mersenne_plan_create_(rn, numb, nb, rot, repeats);
}

/**
 * @brief 创建等长双域全积或低半积计划的公共助手。
 * @param numb 被缓存操作数指针
 * @param n 操作数 limb 长度
 * @param repeats 预期复用次数
 * @param kind 计划种类（LMMP_PLAN_FULL 或 LMMP_PLAN_MULLO）
 * @return 新建的不透明计划句柄
 */
static lmmp_mul_plan_t dual_plan_create(
    mp_srcptr           numb,
    mp_size_t              n,
    mp_size_t        repeats,
    lmmp_plan_kind_t    kind
) {
    lmmp_param_assert(numb != NULL && n > 0 && repeats > 0);
    lmmp_ssa_spec_t sm, sf;
    lmmp_ssa_plan_t* payload;
    lmmp_ssa_choose_dual_(&sm, &sf, n, n, repeats, 1, 0);
    return lmmp_ssa_dual_plan_create_(&sm, &sf, numb, n, kind, &payload);
}

lmmp_mul_plan_t lmmp_mul_n_plan_create_(mp_srcptr numb, mp_size_t n, mp_size_t repeats) {
    return dual_plan_create(numb, n, repeats, LMMP_PLAN_FULL);
}

lmmp_mul_plan_t lmmp_mullo_plan_create_(mp_srcptr numb, mp_size_t n, mp_size_t repeats) {
    return dual_plan_create(numb, n, repeats, LMMP_PLAN_MULLO);
}

void lmmp_mul_mersenne_plan_exec_(mp_ptr dst, mp_srcptr numa, mp_size_t na, lmmp_mul_plan_t plan) {
    lmmp_param_assert(plan != NULL && plan->kind == LMMP_PLAN_MERSENNE);
    lmmp_ssa_mersenne_plan_exec_(dst, numa, na, &plan->payload);
}

void lmmp_mul_n_plan_exec_(mp_ptr dst, mp_srcptr numa, lmmp_mul_plan_t plan) {
    lmmp_param_assert(plan != NULL && plan->kind == LMMP_PLAN_FULL);
    lmmp_ssa_full_plan_exec_(dst, numa, plan->nb, &plan->payload);
}

void lmmp_mullo_plan_exec_(mp_ptr dst, mp_srcptr numa, lmmp_mul_plan_t plan) {
    lmmp_param_assert(plan != NULL && plan->kind == LMMP_PLAN_MULLO);
    lmmp_ssa_mullo_plan_exec_(dst, numa, plan->aux, &plan->payload);
}

mp_size_t lmmp_mersenne_plan_size_(lmmp_mul_plan_t plan) {
    lmmp_param_assert(plan != NULL && plan->kind == LMMP_PLAN_MERSENNE);
    return plan->payload.primary.rn;
}

mp_size_t lmmp_mersenne_size_(mp_size_t n, mp_size_t repeats) {
    lmmp_param_assert(n > 0 && repeats > 0);
    if (lmmp_should_cache_mersenne_(n, repeats))
        return lmmp_ssa_next_mersenne_size_(n, repeats);
    if (n >= MUL_MERSENNE_SSA_THRESHOLD)
        return lmmp_ssa_next_mersenne_size_(n, 1);
    if (n < MUL_MERSENNE_DC_THRESHOLD)
        return n;
    if (n < 4 * (MUL_MERSENNE_DC_THRESHOLD - 1) + 1)
        return (n + 1) & ~(mp_size_t)1;
    if (n < 8 * (MUL_MERSENNE_DC_THRESHOLD - 1) + 1)
        return (n + 3) & ~(mp_size_t)3;
    mp_size_t nh = (n + 1) >> 1;
    if (nh < SSA_MODF_THRESHOLD)
        return (n + 7) & ~(mp_size_t)7;
    return 2 * lmmp_ssa_next_fermat_size_(nh);
}

int lmmp_try_mersenne_(
    mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb, int sqr
) {
    if (rn < (sqr ? SQR_MERSENNE_SSA_THRESHOLD : MUL_MERSENNE_SSA_THRESHOLD))
        return 0;
    return sqr ? lmmp_sqr_mersenne_ssa_(dst, rn, numa, na)
               : lmmp_mul_mersenne_ssa_(dst, rn, numa, na, numb, nb);
}
