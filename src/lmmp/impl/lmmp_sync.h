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

#ifndef __LMMP_SYNC_H__
#define __LMMP_SYNC_H__

#include <stdatomic.h>

/**
 * @brief 进程级互斥锁与原子发布助手，供进程共享的常量表使用。
 * @note 锁实例必须用 LMMP_MUTEX_DEFINE(name) 定义在各表的 .c 文件内（文件作用域），
 *       不要放在本头文件里，否则每个包含它的编译单元各得一把锁，互斥失效。
 *       加锁统一用 lmmp_mutex_lock(&name)、解锁 lmmp_mutex_unlock(&name)。
 *       已初始化位置用 _Atomic 字段配合下面的 acquire/release 助手：
 *       写者持锁构建数据后 release 推进位置，读者 acquire 读到位置后无锁读其下数据。
 */

#if defined(LMMP_WINDOWS)
#include <windows.h>

typedef SRWLOCK lmmp_mutex_t;
#define LMMP_MUTEX_DEFINE(name) static lmmp_mutex_t name = SRWLOCK_INIT

static inline void lmmp_mutex_lock(lmmp_mutex_t* m) { AcquireSRWLockExclusive(m); }
static inline void lmmp_mutex_unlock(lmmp_mutex_t* m) { ReleaseSRWLockExclusive(m); }

#elif defined(LMMP_MACOS) || defined(LMMP_LINUX)
#include <pthread.h>

typedef pthread_mutex_t lmmp_mutex_t;
#define LMMP_MUTEX_DEFINE(name) static lmmp_mutex_t name = PTHREAD_MUTEX_INITIALIZER

static inline void lmmp_mutex_lock(lmmp_mutex_t* m) { pthread_mutex_lock(m); }
static inline void lmmp_mutex_unlock(lmmp_mutex_t* m) { pthread_mutex_unlock(m); }

#else
#ifdef __STDC_NO_THREADS__
#error "Threads support is required for shared tables"
#else
#include <threads.h>
#endif

/* C11 mtx_t 无静态初始化宏，须 call_once 惰性初始化。锁内嵌无参初始化回调，
 * 由 LMMP_MUTEX_DEFINE 生成，使三平台的加锁接口一致。 */
typedef struct {
    mtx_t mtx;
    once_flag once;
    void (*init)(void);
} lmmp_mutex_t;

#define LMMP_MUTEX_DEFINE(name)                                        \
    static lmmp_mutex_t name;                                          \
    static void name##_init_(void) { mtx_init(&name.mtx, mtx_plain); } \
    static lmmp_mutex_t name = {.once = ONCE_FLAG_INIT, .init = name##_init_}

static inline void lmmp_mutex_lock(lmmp_mutex_t* m) {
    call_once(&m->once, m->init);
    mtx_lock(&m->mtx);
}
static inline void lmmp_mutex_unlock(lmmp_mutex_t* m) { mtx_unlock(&m->mtx); }

#endif

/* acquire 读 / release 写：见位置即见其下已发布的全部数据。 */
#define lmmp_load_acquire(p) atomic_load_explicit((p), memory_order_acquire)
#define lmmp_store_release(p, v) atomic_store_explicit((p), (v), memory_order_release)

#endif /* __LMMP_SYNC_H__ */
