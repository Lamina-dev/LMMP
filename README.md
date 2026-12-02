# LMMP

Lamina 的高精度计算库。

提供接近或超越 GMP 的任意精度计算能力。在可以支持汇编的情况下，LMMP 通常相较于 GMP 具有相近的性能表现，或者更快。

LMMP 同时支持或计划支持包括但不限于如开方、阶乘、组合数、素性检验、质因数分解等复杂的高精度计算。很多功能正在开发中。

## 快速开始

在仓库根目录运行。需要 CMake 3.20 或更新版本、Ninja 和 GNU 风格的 GCC 或 Clang 工具链。Windows 可用 MinGW GCC，macOS 可用 Apple Clang。Windows 用 `.\lmmp_config.cmd` 启动，macOS 和 Linux 用 `sh ./lmmp_config`。以下命令用 `lmmp_config` 简写这两种调用。

```sh
lmmp_config init release
lmmp_config build
lmmp_config targets tune
lmmp_config build mul_toom22
lmmp_config test
```

第一次运行 `init` 会保存构建配置。以后可以直接编译、查询目标或运行测试。直接运行入口，打开终端菜单。用 `lmmp_config status` 查看当前 build、构建目录和产物位置。

要从当前配置派生另一套配置，可以用 `lmmp_config fork debug --build-type Debug`。命令会询问是否接受共用输出目录。用 `lmmp_config switch debug` 选中新 build。切回 `release` 后可以继续使用它的构建结果。

更多配置选项、目标查询和命令示例见[构建说明](cmake/lmmp/README.md)。

## 接口与调用说明

目前，LMMP 的接口主要在 `include/lmmp/` 目录下，分为两个系列：

**通用算子系列：**

这部分模块为核心算子，为尽可能高效，通常均有极为严格的调用限制。

- `lmmp.h`：LMMP 全局资源管理模块，包含初始化、释放线程局部资源、abort 回调函数、内存管理等功能。
- `lmmpn.h`：多精度整数运算子模块，包含加减乘除、取模、移位、比较、开方等高精度计算。
- `numth.h`：数论运算子模块，包含幂次方、逆元、GCD、阶乘、组合数、素性检验等高精度计算。
- `mprand.h`：随机数生成子模块，包含生成高精度随机数的算法。
- `secret.h`：加密和椭圆曲线计算模块，包含 hash 等功能；椭圆曲线计算尚未实现。

**标准接口系列：**

这部分模块均未实现，将会提供更高级的接口。

### C++ 调用示例

```c++
#include <stdio.h>
#include "include/lmmp/numth.h"

int main() {
    lmmp_global_init(); // 初始化 LMMP（单线程）全局资源

    uint n = 10000;
    printf("calculating factorial of %d\n", n);
    mp_bitcnt_t bits;
    mp_size_t len = lmmp_factorial_size_(n, &bits); // 获取阶乘缓冲区大小
    mp_ptr dst = (mp_ptr)lmmp_alloc(len * sizeof(mp_limb_t)); // 分配阶乘缓冲区
    len = lmmp_factorial_(dst, bits, len, n); // 计算阶乘
    printf("completed.\n");

    printf("result: %llx ... %llx\n", dst[len - 1], dst[0]);

    lmmp_free(dst);
    lmmp_global_deinit(); // 释放 LMMP（单线程）全局资源
}
```
