# DE421 Ephemeris Reader

为月食预测提供太阳和月球的地心几何位置。输入 TT 历元，返回按 X、Y、Z 排列的两个位置向量（km）。支持单次查询和批量查询。项目对应《天体测量学及其应用》课程小组作业中的星历模块，月食判别和年度搜索由其他模块完成。

## 快速开始

**需要自行准备课程版 DE421 二进制历表 JPLEPH。** 仓库只包含读取程序、检验程序、文档和运行记录。若已有 JPLEPH，把它放在 de421.py 旁边或 DE421_ucas/build/ 下。若只有 ASCII 系数，请先看[数据准备与编译说明](DE421_ucas/README.md)。

在项目根目录执行以下命令。Linux 或 WSL 可将 python 换成 python3。

```bash
python -m pip install -r requirements.txt
python de421.py "2025-03-14 07:00:00"
```

如果完整课程包与本仓库目录并列，可直接使用已有历表，无须复制。

```bash
python de421.py "2025-03-14 07:00:00" --path ../DE421_ucas/build/JPLEPH
```

示例输出来自 [WSL 日志](logs/de421_wsl.log)。该时刻仅供检查接口。

```text
2025-03-14 07:00:00 TT   geocentric XYZ (km)
Sun 147802163.066262 -15214083.505741 -6595985.730892
Moon -399017.739555 40020.830559 19760.371301
```

## 在 Python 中使用

```python
import numpy as np
from de421 import tt_jd, sun_moon, format_tt

t = tt_jd("2025-03-14 07:00:00")
sun, moon = sun_moon(t)
print(np.linalg.norm(sun), np.linalg.norm(moon))

times = t + np.array([-60.0, 0.0, 60.0]) / 86400.0
suns, moons = sun_moon(times)
for jd, s, m in zip(times, suns, moons):
    print(format_tt(jd), "TT", s, m)
```

| 函数 | 输入 | 返回值 |
| --- | --- | --- |
| `tt_jd(text)` | 完整 TT 日期时间，可含小数秒 | JD(TT)，单位为日 |
| `sun_moon(jd_tt, *, path=None)` | 数值历元或数组，path 可指定 JPLEPH 路径 | 依次为太阳和月球位置，输入形状末尾追加长度为 3 的坐标轴 |
| `format_tt(jd_tt)` | 单个 JD(TT) | 取整到秒的 TT 日历字符串 |

保持查询时间为 float64，写表时再取整。请勿把 UTC、北京时间或 MJD 直接传入。位置采用 DE421 惯性参考方向，不含光行时、光行差等观测修正。更换同一路径下的历表后需重启进程。详见[接口说明](docs/DE421接口说明.md)。

## 计算流程

```mermaid
flowchart TD
    A["JD(TT)"] --> B["检查输入，加载或复用 JPLEPH"]
    B --> C["计算 TDB−TT，定位记录和子段"]
    C --> D["切比雪夫多项式求值"]
    D --> E["地月质心位置"]
    D --> F["地心月球位置"]
    D --> G["太阳的太阳系质心位置"]
    E --> H["根据地月质量比求地球位置"]
    F --> H
    H --> I["太阳位置减去地球位置"]
    G --> I
    I --> J["按太阳、月球顺序返回地心向量"]
    F --> J
```

## 复核

[检验脚本](check_de421.py)默认使用上述两个标准位置之一的 JPLEPH，并要求 DE421_ucas/testpo.421。扩展检验同样先执行基础检验。请勿使用 python -O。

```bash
python check_de421.py
python -m pip install -r requirements-dev.txt
python check_de421.py --erfa
```

另有 GNU Fortran 和教学版 DE421_ucas/testeph.f 时，可运行以下命令。

```bash
python check_de421.py --fortran
python check_de421.py --fortran --erfa
```

| 检验 | 样本 | 实测结果 | 记录 |
| --- | ---: | --- | --- |
| 教学版 testeph | 3602 条 | 0 次警告 | [校验日志](logs/check.log) |
| 日月参考位置分量 | 36 个 | 最大绝对差 2.22 × 10⁻¹⁶ AU | [Windows](logs/de421_windows.log)、[WSL](logs/de421_wsl.log) |
| DPLEPH 位置对照 | 12146 个历元 | 最大分量差为太阳 5.96 × 10⁻⁸ km、月球 3.783 × 10⁻¹⁰ km | [WSL](logs/de421_wsl.log) |
| ERFA 地心时差对照 | 27760 个历元 | 最大绝对差 8.4270 μs | [Windows](logs/de421_windows.log) |

位置对照与时差对照覆盖 2024—2042 年。两套位置计算共用同一份历表和时标修正量，差值反映实现一致性，不能作为月食预报的绝对误差。日志中的本机绝对路径已改为相对路径。

## 运行环境与来源

- WSL Ubuntu 使用 Python 3.12.3、NumPy 1.26.4、GNU Fortran 13.3.0。
- Windows 使用 Python 3.13.5、NumPy 2.1.3、pyerfa 2.0.1.5。
- 历表与对照程序来自 JPL DE421/LE421 及课程 DE421_ucas 教学包。地心时差采用 [USNO Circular 179](https://aa.usno.navy.mil/downloads/Circular_179.pdf) 式（2.6）。
- 本仓库中的 [de421.py](de421.py) 负责位置计算，[check_de421.py](check_de421.py) 负责验证。仅支持本课程完整 DE421 二进制布局，不能直接打开 BSP 文件。
