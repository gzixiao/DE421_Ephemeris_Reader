# 准备 DE421 星历数据

从课程发放的 DE421_ucas 教学包取得文件。本目录保留准备说明，数据、第三方源程序和编译产物由使用者在本地补齐。脚本不会联网下载。

| 任务 | 相对仓库根目录所需文件 |
| --- | --- |
| 查询日月位置 | JPLEPH 或 DE421_ucas/build/JPLEPH，也可通过 path 指定 |
| 基础检验与 ERFA 对照 | 默认位置的 JPLEPH，另加 DE421_ucas/testpo.421 |
| Fortran 对照 | 基础检验文件，另加 DE421_ucas/testeph.f 和可用的 gfortran |
| 从 ASCII 生成并校验 | 下列命令涉及的 6 个教学包文件 |

检验程序的 --source 参数只指定 testpo.421 和 testeph.f 所在目录，不改变 JPLEPH 的查找位置。如果仓库旁另有教学包，可将 JPLEPH 复制到仓库根目录后，在根目录执行 `python check_de421.py --source ../DE421_ucas`。如有多个历表副本，先核对日志首行的实际路径。

## 从 ASCII 生成

将 header.421、ascp1900.421、ascp2050.421、asc2eph.f、testeph.f 和 testpo.421 放到本目录。使用教学版源码，从仓库根目录在 WSL、Linux 或 MSYS2 UCRT64 的 Bash 终端执行。已有 build/JPLEPH 时直接复查即可，重新转换应使用新的空构建目录。

```bash
cd DE421_ucas
mkdir -p build
cd build
gfortran -O2 -std=legacy ../asc2eph.f -o asc2eph
gfortran -O2 -std=legacy ../testeph.f -o testeph
cat ../header.421 ../ascp1900.421 ../ascp2050.421 | ./asc2eph > convert.log 2>&1
tail -n 3 convert.log
wc -c < JPLEPH
```

[转换日志](../logs/convert.log)记录了 3426 条数据，LAST JED 为 2524624.50。文件长度应为 27917632 B。项目实测文件 SHA-256 为 `9D77DBF484C840C3540EB79AB135C25B0B118413619E6E768300C2E991059131`，可用于确认是否为同一份二进制副本。

## 在 build 目录校验

```bash
./testeph < ../testpo.421 > check.log 2>&1
tail -n 1 check.log
awk '/WARNING/{n++} END {print "Warnings:", n+0}' check.log
```

对照[原始校验记录](../logs/check.log)，应同时满足处理 3602 条和警告 0 次。返回[项目首页](../README.md)运行 Python 检验。
