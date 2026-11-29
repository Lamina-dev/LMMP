# LMMP

Lamina 的高精度计算库。

提供接近或超越 GMP 的任意精度计算能力。在可以支持汇编的情况下，LMMP 通常相较于 GMP 具有相近的性能表现，或者更快。

LMMP 同时支持或计划支持包括但不限于如开方、阶乘、组合数、素性检验、质因数分解等复杂的高精度计算。很多功能正在开发中。

## 目录

- [快速开始](#快速开始)
- [配置](#配置)
- [查看构建目标](#查看构建目标)
- [构建](#构建)
- [测试、基准与调优](#测试基准与调优)
- [产物目录](#产物目录)
- [工具链和后端选择](#工具链和后端选择)
- [常见问题](#常见问题)
- [接口与调用说明](#接口与调用说明)

## 快速开始

### 前提

- CMake 3.20 或更新版本。
- GNU/Clang 风格工具链：
  - Windows：MinGW GCC 或 GNU 驱动的 clang（不支持 MSVC / clang-cl）
  - Linux：GCC / Clang
  - macOS：Clang / GCC
- 推荐的生成器是 Ninja。没有 Ninja 时可以使用 `Unix Makefiles` 或 `MinGW Makefiles`。

### 最小流程

```bash
# 1. 配置构建树
cmake -P cmake/lmmp/config.cmake -- configure -B build

# 2. 构建默认目标（公开动态库）
cmake --build build -j

# 3. 查看当前配置和目标
cmake -P cmake/lmmp/config.cmake -- list -B build
cmake -P cmake/lmmp/config.cmake -- list targets -B build
```

默认构建公开动态库。测试、示例、基准和 tune 目标需要单独启用或点名构建，见下文。

### 启用测试

```bash
cmake -P cmake/lmmp/config.cmake -- configure -B build --tests ON
cmake --build build -j
ctest --test-dir build --output-on-failure
```

### 构建一个 tune 程序

```bash
# 先找到 numth 模块的全部 tune 目标
cmake -P cmake/lmmp/config.cmake -- list targets -B build --type tune --module numth

# 构建其中一个
cmake --build build --target tune_numth_trialdiv

# 运行
./dist/lmmp/bin/tune_numth_trialdiv
```

在 Windows 上，可执行文件通常位于同一目录并带 `.exe` 后缀。

## 配置

所有配置都通过统一入口 `cmake/lmmp/config.cmake` 完成：

```bash
cmake -P cmake/lmmp/config.cmake -- help
cmake -P cmake/lmmp/config.cmake -- help configure
cmake -P cmake/lmmp/config.cmake -- list
cmake -P cmake/lmmp/config.cmake -- list targets -B build
cmake -P cmake/lmmp/config.cmake -- configure -B build
```

### 查看选项

```bash
# 只显示选项目录中的默认值
cmake -P cmake/lmmp/config.cmake -- list

# 加上 -B 后，同时显示当前构建树中的实际值
cmake -P cmake/lmmp/config.cmake -- list -B build

# 只看某一类选项
cmake -P cmake/lmmp/config.cmake -- list --category build
cmake -P cmake/lmmp/config.cmake -- list --category targets
cmake -P cmake/lmmp/config.cmake -- list --category library.debug
```

`list` 的输出是英文。所有选项类型、默认值、`inherit` 的继承结果以及当前值都会显示出来。

### 编译配置与目标组

`LMMP_BUILD_TYPE` 是默认编译配置，取值：

- `Debug`
- `Release`
- `RelWithDebInfo`
- `MinSizeRel`

不同类型的目标组可以单独指定编译配置：

| 目标组 | 选项 | 默认 |
|---|---|---|
| 动态库 | `LMMP_LIBRARY_BUILD_TYPE` | `inherit` |
| 测试 | `LMMP_TEST_BUILD_TYPE` | `inherit` |
| 示例 | `LMMP_EXAMPLE_BUILD_TYPE` | `inherit` |
| 基准 | `LMMP_PERF_BUILD_TYPE` | `inherit` |
| tune | `LMMP_TUNE_BUILD_TYPE` | `inherit` |

`inherit` 表示使用 `LMMP_BUILD_TYPE`。例如，库使用 Release，而 tune 程序使用 Debug：

```bash
cmake -P cmake/lmmp/config.cmake -- configure -B build \
  --build-type Release \
  --group-build-type tune=Debug
```

配置完成后，摘要会列出每个目标组最终生效的 profile，例如：

```text
Build profiles:
  default: Release
  library: Release (inherited)
  test: Release (inherited)
  example: Release (inherited)
  perf: Release (inherited)
  tune: Debug (explicit)
```

### 常用简写

`--set NAME=VALUE` 可以设置 `cmake/lmmp/config.options` 中声明的任意选项。常用的配置动作另有简写，完整列表见 `help` 和 `help configure`。

| 简写 | 等价写法 |
|---|---|
| `--build-type <type>` | `--set LMMP_BUILD_TYPE=<type>` |
| `--group-build-type tune=Debug` | `--set LMMP_TUNE_BUILD_TYPE=Debug` |
| `--generator <name>` / `-G <name>` | `--set LMMP_GENERATOR=<name>` |
| `--tests ON` | `--set LMMP_BUILD_TESTS=ON` |
| `--examples ON` | `--set LMMP_BUILD_EXAMPLES=ON` |
| `--compiler-dir <dir>` | `--set LMMP_COMPILER_DIR=<dir>` |
| `--linker-dir <dir>` | `--set LMMP_LINKER_DIR=<dir>` |
| `--output-dir <dir>` | `--set LMMP_OUTPUT_DIR=<dir>` |
| `--asm <mode>` | `--set LMMP_ASM=<mode>` |
| `--target-system <system>` | `--set LMMP_TARGET_SYSTEM=<system>` |

目标组简写中 `--group-build-type` 的 group 可取：

```text
library, test, example, perf, tune
```

### 配置示例

```bash
# Debug 构建，启用测试
cmake -P cmake/lmmp/config.cmake -- configure -B build \
  --build-type Debug \
  --tests ON

# 库用 Release，tune 用 RelWithDebInfo
cmake -P cmake/lmmp/config.cmake -- configure -B build \
  --build-type Release \
  --group-build-type tune=RelWithDebInfo

# 不在 PATH 上的 MinGW 工具链
cmake -P cmake/lmmp/config.cmake -- configure -B build \
  --generator Ninja \
  --compiler-dir "D:/path/to/mingw64/bin" \
  --linker-dir "F:/LLVM/bin"
```

## 查看构建目标

配置阶段会生成目标目录。使用：
```bash
cmake -P cmake/lmmp/config.cmake -- list targets -B build
```
它会按类型和模块分组，并显示每个目标的：

- 目标名
- 目标类型
- 所属模块
- 实际编译 profile
- 源文件或源目录
- 是否参与默认构建

示例：
```text
LMMP build targets
  Build tree: /path/to/build
  Total: 78

Tune (44)
  numth (21)
    tune_numth_trialdiv
      profile: Release
      source: src/lmmp/numth/tune/trialdiv.c
      default build: no (build explicitly)
...
```

筛选和脚本化用法：
```bash
# 只看 tune
cmake -P cmake/lmmp/config.cmake -- list targets -B build --type tune

# 只看 numth 模块的基准
cmake -P cmake/lmmp/config.cmake -- list targets -B build --type perf --module numth

# 只输出目标名，每行一个
cmake -P cmake/lmmp/config.cmake -- list targets -B build --type tune --names-only
```

目标列表必须以一个已经配置的构建树为准，因为测试和示例目标是否存在取决于当前选项。

## 构建

1. 默认构建：
   ```bash
   cmake --build build -j
   ```
   默认构建公开动态库；启用 `LMMP_BUILD_TESTS=ON` 或 `LMMP_BUILD_EXAMPLES=ON` 后，对应的测试或示例也会加入默认构建。

2. 构建单个目标：
   ```bash
   cmake --build build --target <target>
   ```
   例如：
   ```bash
   cmake --build build --target tune_numth_trialdiv
   cmake --build build --target perf_numth_sqrt
   cmake --build build --target test_numth
   ```

3. 批量构建
   `cmake/lmmp/build.cmake` 支持按类型、模块或精确目标名构建：
    ```bash
    # 构建全部 tune 目标
    cmake -P cmake/lmmp/build.cmake -- build -B build -t tune

    # 构建 numth 模块的全部 tune 目标
    cmake -P cmake/lmmp/build.cmake -- build -B build -t tune_numth

    # 构建一个精确目标
    cmake -P cmake/lmmp/build.cmake -- build -B build -t tune_numth_trialdiv

    # 跳过确认
    cmake -P cmake/lmmp/build.cmake -- build -B build -t tune_numth --yes
    ```
    可用的 selector：

    ```text
    library, perf, tune, test, example
    library_<module>, perf_<module>, tune_<module>, test_<module>, example_<module>
    <exact-target-name>
    ```

    `build.cmake` 在构建前会显示选中的目标清单和数量，并等待一次确认；`--yes` 可跳过确认。

### 运行测试

```bash
ctest --test-dir build --output-on-failure

# 只运行一个模块的测试
ctest --test-dir build -R '^test_numth$' --output-on-failure
```

## 测试、基准与调优

源码布局：

- 测试：`src/lmmp/<module>/test/`，每个模块由一个 `main.c` 统一执行。
- 基准：`src/lmmp/<module>/perf/`，每个 `.c` 对应一个独立程序。
- tune：`src/lmmp/<module>/tune/`，每个 `.c` 对应一个独立程序。

测试、基准和 tune 程序都会链接内部动态库：

- 测试和基准链接 `liblmmp_internal`
- tune 程序链接 `liblmmp_tune_internal`

基准和 tune 目标默认不参与全量构建，需要点名构建或通过 `build.cmake` 批量构建。tune 程序的编译配置由 `LMMP_TUNE_BUILD_TYPE` 控制；不设置时继承 `LMMP_BUILD_TYPE`。

阈值定义在各模块的 `arch/<后端>/mparam.h`。CMake 按构建所选后端汇总成供全库使用的内部头文件。tune 程序只把推荐值打印到 stdout，不写文件，也不会自动修改 `mparam.h`。

## 产物目录

未设置 `LMMP_OUTPUT_DIR` 时，产物输出到源码树内：

```text
dist/lmmp/bin/
```

设置 `LMMP_OUTPUT_DIR` 后，所有产物以平铺形式汇聚到指定目录，供其他项目直接引入：

```bash
cmake -P cmake/lmmp/config.cmake -- configure -B build-out \
  --output-dir /path/to/lmmp-dist
cmake --build build-out
```

产物布局：

```text
lmmp-dist/
├── lmmp.dll / liblmmp.so / liblmmp.dylib   # 动态库
├── liblmmp.dll.a / lmmp.lib 等             # 导入库
└── include/lmmp/                           # 对外头文件
```

测试、示例、基准和 tune 的可执行文件也会输出到同一目录。不同构建树共用一个输出目录时，后构建的产物会覆盖先构建的产物；需要同时保留时，请为不同构建配置使用不同输出目录。

## 工具链和后端选择

1. 支持的生成器：`Ninja, MinGW Makefiles, Unix Makefiles`。Visual Studio 生成器和多配置生成器会被拒绝。Windows 下不使用 Visual Studio 生成器。

   生成器名包含空格时建议加引号：

   ```bash
   cmake -P cmake/lmmp/config.cmake -- configure -B build -G "Unix Makefiles"
   ```

   也可以使用别名 `unix-makefiles`、`mingw-makefiles`，或者不加引号直接写 `-G Unix Makefiles`；配置脚本会把被 shell 拆开的 `Unix` 和 `Makefiles` 合回去。

2. 编译器目录：`LMMP_COMPILER_DIR` 适合工具链不在 `PATH` 上的场景。配置脚本会在该目录内探测 `gcc`/`g++` 或 `clang`/`clang++`；同一个目录里两种都有时优先 GCC。编译器在首次配置时固化进构建树。更换编译器必须使用全新的构建目录；同树重配会显式报错。

3. 链接器目录：`LMMP_LINKER_DIR` 通过 `-B` 前缀和 `-fuse-ld` 生效，可识别 lld、mold 和 GNU ld。链接器可以在同一个构建目录中重新配置切换。

4. 汇编后端：`LMMP_ASM` 可选：`AUTO,GENERIC,X64,ARM64`，通常使用 `AUTO`。开启汇编时基线指令集要求：

   - X86-64：x86-64-v3 指令集和 adx 指令集；Intel Broadwell 及之后，AMD Excavator 及之后（锐龙、霄龙）
   - ARM64：ARMv8.2-a 指令集；Cortex-A55/A75/A77/A78、Neoverse-N1/E1、AWS Graviton2、Ampere Altra、华为鲲鹏920、富士通 A64FX 等

## 常见问题

### 配置时报错找不到 Ninja

当前机器没有安装 Ninja，或者 Ninja 不在 `PATH`。改用系统自带的 Makefiles：

```bash
cmake -P cmake/lmmp/config.cmake -- configure -B build -G "Unix Makefiles"

# 等价的别名写法
cmake -P cmake/lmmp/config.cmake -- configure -B build -G Unix-Makefiles
```

Windows 上可以使用：

```bash
cmake -P cmake/lmmp/config.cmake -- configure -B build -G "MinGW Makefiles"

# 等价的别名写法
cmake -P cmake/lmmp/config.cmake -- configure -B build -G MinGW-Makefiles
```

### 看不到 tune 的编译配置

请带上构建目录查看当前值：

```bash
cmake -P cmake/lmmp/config.cmake -- list -B build
```

输出末尾会列出所有目标组的最终生效 profile。`list` 不带 `-B` 时只显示选项目录中的默认值。

### 找不到某个构建目标

先配置，再列出目标：

```bash
cmake -P cmake/lmmp/config.cmake -- configure -B build
cmake -P cmake/lmmp/config.cmake -- list targets -B build --type tune
```

测试和示例目标只有在配置时启用了 `LMMP_BUILD_TESTS` 或 `LMMP_BUILD_EXAMPLES` 后才会存在。

### 切换生成器或编译器后配置失败

CMake 会把生成器、编译器等信息缓存在构建树中。对已有构建树重配且没有显式指定 `-G`/`--generator` 时，配置脚本会沿用缓存中的生成器。要切换生成器或编译器，请删除旧构建目录，或改用新的构建目录：

```bash
cmake -P cmake/lmmp/config.cmake -- configure -B build-new --generator Ninja
```

### 如何查看所有简写和示例

```bash
cmake -P cmake/lmmp/config.cmake -- help
cmake -P cmake/lmmp/config.cmake -- help configure
cmake -P cmake/lmmp/config.cmake -- help list
```

## 接口与调用说明

目前，LMMP 的接口主要在 `include/lmmp/` 目录下，分为两个系列：

### 通用算子系列

这部分模块为核心算子，为尽可能高效，通常均有极为严格的调用限制。

- `lmmp.h`：LMMP 全局资源管理模块，包含初始化、释放线程局部资源、abort 回调函数、内存管理等功能。
- `lmmpn.h`：多精度整数运算子模块，包含加减乘除、取模、移位、比较、开方等高精度计算。
- `numth.h`：数论运算子模块，包含幂次方、逆元、GCD、阶乘、组合数、素性检验等高精度计算。
- `mprand.h`：随机数生成子模块，包含生成高精度随机数的算法。
- `secret.h`：加密模块，包含 hash 等功能；加密解密尚未实现。

### 标准接口系列

这部分模块均未实现，计划采用不透明结构体的方式，提供更高级的接口。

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
