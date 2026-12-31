# LMMP 构建说明

Windows 在 PowerShell 或 CMD 中运行 `.\lmmp_config.cmd`，macOS 和 Linux 运行 `sh ./lmmp_config`。下文用 `lmmp_config` 简写。工具使用 CMake、所选生成器和系统命令行。Windows 的终端提示通过系统自带的 Windows PowerShell 读取输入。

## 命令帮助

用 `lmmp_config help` 查看全部命令。用 `lmmp_config fork --help` 或 `lmmp_config help set` 查看单个命令的语法、选项和示例。完整的配置选项及默认值见 `lmmp_config set --help`。

## 管理 build

```sh
lmmp_config init release
lmmp_config build
lmmp_config status
lmmp_config builds
lmmp_config fork debug --build-type Debug
lmmp_config switch debug
lmmp_config build trialdiv
lmmp_config switch release
```

每个 build 的配置保存在 `build-lmmp/<名称>/profile.cmake`，供 CMake 使用的生成文件在同一个 build 目录内。默认产物目录是 `dist/lmmp/<名称>/`。`init` 创建并选中一个 build。`fork` 继承当前 build 的配置和输出目录，可在同一命令里覆盖具体选项。用 `switch` 选中已有的 build，下一条构建命令会使用它的配置。

多个 build 使用同一输出目录时，`fork` 会显示共用的路径和 build 名称，询问是否接受同名文件被覆盖。输入 `y` 接受共用，输入 `n` 改填路径。新路径仍然共用时会再次询问，按回车可以取消。如果两个 build 需要分别保留各自的同名动态库和程序，可在询问时为派生的 build 指定独立输出目录。

`lmmp_config rename <新名>` 改名并保留当前配置和输出路径，下一次使用时重新生成 CMake 的构建文件。如果目标名已登记，确认 `y` 会删除该名称的构建目录并覆盖该名称，输入 `n` 或回车取消。输出目录应放在 `build-lmmp/` 之外。

## 修改配置

```sh
lmmp_config options
lmmp_config set build-type Debug --tune-type RelWithDebInfo
lmmp_config set asm GENERIC
lmmp_config set output-dir "dist/custom output"
lmmp_config set --set LMMP_DEBUG_ASSERT_CHECK=ON --set LMMP_DEBUG_PARAM_ASSERT_CHECK=ON
lmmp_config debug trialdiv
lmmp_config release trialdiv
```

`set` 对当前 build 应用配置并编译公开动态库。`debug` 和 `release` 可以在改配置后编译指定目标。更换生成器或编译器时，工具会重新生成该 build 中的 CMake 构建文件。构建目录名称由 `init`、`fork` 和 `rename` 决定。

`init`、`fork` 和 `set` 接受同一组设置，完整选项、类型和默认值见 [config.options](config.options)。选项包括：

| 常用选项 | 对应设置 |
| --- | --- |
| `--build-type Debug` | `LMMP_BUILD_TYPE`，可选 Debug、Release、RelWithDebInfo、MinSizeRel |
| `--library-type Debug`、`--tune-type Release` | 目标组的编译类型，另有 `--test-type`、`--perf-type`、`--example-type`，填 `inherit` 沿用全局类型 |
| `--generator Ninja` | 也可选 Windows 的 MinGW Makefiles 或 macOS、Linux 的 Unix Makefiles |
| `--compiler-dir <目录>` | 指定成对的 gcc/g++ 或 clang/clang++ 所在目录 |
| `--linker-dir <目录>` | 在指定目录查找 lld、mold 或 GNU ld |
| `--asm GENERIC` | 汇编后端可选 AUTO、GENERIC、X64、ARM64 |
| `--target-system AUTO` | 平台分支可选 AUTO、WIN、LIN、MAC，交叉编译工具链由 CMake 配置 |
| `--tests ON`、`--examples ON` | 启用相应目标 |
| `--output-dir <目录>` | 动态库、导入库和程序的输出目录 |
| `--set NAME=VALUE` | 指定任一完整选项名，可以重复使用 |

`X64` 用于 Windows 和 Linux 的 x86-64，需要 x86-64-v3 和 ADX。`ARM64` 用于 macOS 和 Linux 的 ARM64，需要 ARMv8.2-A。可用 `GENERIC` 构建通用 C 实现。调试检查由各自的 `LMMP_DEBUG_*` 开关控制。

## 临时内存检查

`LMMP_DEBUG_MEMORY_CHECK=ON` 启用 TEMP 工作区的块尾检查。公共 `lmmp_alloc`、`lmmp_realloc` 和 `lmmp_free` 直接使用 C 标准库分配和释放。申请或扩容失败时调用 `lmmp_abort`。

## 查找、编译和运行目标

```sh
lmmp_config targets
lmmp_config targets tune --module numth
lmmp_config targets perf
lmmp_config targets --list
lmmp_config targets --list -a numth perf
lmmp_config build tune_lmmpn_mod_1_pre
lmmp_config build tune:trialdiv
lmmp_config build tune_numth
lmmp_config run trialdiv -- --info
lmmp_config test numth
```

`targets` 通过 CMake 更新并读取实际目标清单。`targets --list` 按源文件目录显示目标树，每个目录最多显示五个目标，其余用 `...` 标出。用 `-a` 展开全部。目录树可按模块、类型或两者筛选，例如 `targets --list numth`、`targets --list perf` 或 `targets --list numth perf`。也可以用 `--module numth --type perf`。

需要把目标名交给其他命令时，可加 `--names-only`。`targets library` 查看库目标。`build` 默认编译公开动态库，也可以用完整名、唯一短名、`类型:短名`、类型或 `类型_模块` 选择程序。基准和 tune 程序按需构建，同一个 build 内连续编译多个程序会复用已经编好的依赖。`run` 编译指定目标后运行程序，`--` 后的参数交给程序。`test` 会临时启用测试目标、编译并运行 CTest，保存的测试开关由 `set` 控制。

tune 程序的推荐值输出到标准输出，各后端的阈值定义在模块的 `arch/<后端>/mparam.h` 中。

## 直接调用 CMake

GitHub Actions 直接使用 CMake。Linux 和 macOS 用 Unix Makefiles，Windows 用 Ninja。外部调用方也可以用同一入口，选项使用 `LMMP_*`，生成器选择单配置生成器。

```sh
cmake -S . -B build-native -G Ninja -DLMMP_BUILD_TESTS=ON
cmake --build build-native
ctest --test-dir build-native --output-on-failure
```

原生构建默认输出到 `dist/lmmp/bin/`。设置 `LMMP_OUTPUT_DIR` 后，构建公开库时也会把公开头文件复制到该目录下的 `include/lmmp/`。

## 动态库的符号导出

三个库默认隐藏 C 符号。公共头使用 `LMMP_API`。库内头文件包含 `impl/lmmp_macro.h`，供测试、基准或调优程序调用的函数和数据声明使用 `LMMP_IMPL`。定义所在的源文件应包含相应声明头。仅在库内跨文件使用的符号可保留普通声明，文件局部实现继续使用 `static`。

测试和基准链接 `liblmmp_internal`，调优程序链接 `liblmmp_tune_internal`。两个目标均在自身编译时定义 `LMMP_INTERNAL_BUILD`，向调用方传递 `LMMP_INTERNAL_USE`。仅调优库自身启用 `LMMP_TUNE`。内部接口不承诺跨版本兼容。

汇编函数入口由 `lmmp_asm.h` 管理。公共入口用 `ASM_API_FUNC`，内部入口用 `ASM_IMPL_FUNC`，仅供库内调用的入口用 `ASM_PRIVATE_FUNC`。三个平台的发布库均只导出 `LMMP_API` 对应的接口。Windows 的导出指令随函数写入 COFF 对象的 `.drectve` 节。
