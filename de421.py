"""DE421 教学包的地心日月几何位置。公共接口只接收 TT，位置单位 km。"""

from datetime import datetime, timedelta
from functools import lru_cache
from pathlib import Path
import re
import struct

import numpy as np

__all__ = ["sun_moon", "tt_jd", "format_tt"]

_ROOT = Path(__file__).resolve().parent
_LOCAL = _ROOT / "JPLEPH"
_DEFAULT = _LOCAL if _LOCAL.is_file() else _ROOT / "DE421_ucas" / "build" / "JPLEPH"
_J2000 = datetime(2000, 1, 1, 12)
_DAY = 86400.0
_WORDS = 1018  # DE421 header.421: 2036 个四字节字，1018 个双精度数


def tt_jd(text: str) -> float:
    """把完整 TT 日历时间 YYYY-MM-DD HH:MM:SS[.ffffff] 转成 JD(TT)。"""
    if not isinstance(text, str) or not re.fullmatch(
        r"\d{4}-\d{2}-\d{2}[ T]\d{2}:\d{2}:\d{2}(?:\.\d{1,6})?", text
    ):
        raise ValueError("请输入完整 TT 日期时间，例如 2025-03-14 07:00:00，不能带 Z 或时区")
    delta = datetime.fromisoformat(text) - _J2000
    return 2451545.0 + delta.total_seconds() / _DAY


def format_tt(jd_tt: float) -> str:
    """JD(TT) 转完整 TT 日期时间，四舍五入到秒，正确处理跨日。"""
    jd = float(jd_tt)
    whole = int(np.floor((jd - 2451545.0) * _DAY))
    # 在同一种 JD 精度下与半秒界线比较，避免 0.500 秒被舍成 0.49998 秒。
    rounded = whole + int(jd >= 2451545.0 + (whole + 0.5) / _DAY)
    return (_J2000 + timedelta(seconds=rounded)).isoformat(sep=" ")


def _tdb_minus_tt(jd_tt):
    """地心 TDB - TT，秒。USNO Circular 179, §2.6, Eq. (2.6)."""
    t = (jd_tt - 2451545.0) / 36525.0
    return (
        0.001657 * np.sin(628.3076 * t + 6.2401)
        + 0.000022 * np.sin(575.3385 * t + 4.2970)
        + 0.000014 * np.sin(1256.6152 * t + 6.1969)
        + 0.000005 * np.sin(606.9777 * t + 4.0212)
        + 0.000005 * np.sin(52.9691 * t + 0.4444)
        + 0.000002 * np.sin(21.3299 * t + 5.5431)
        + 0.000010 * t * np.sin(628.3076 * t + 4.2490)
    )


class _Ephemeris:
    def __init__(self, path):
        # 教学包 testeph.f 的 STATE 头部布局。前 3*84 + 400*6 字节是字符。
        with path.open("rb") as f:
            header = f.read(_WORDS * 8)
        if len(header) != _WORDS * 8:
            raise ValueError(f"JPLEPH 文件头不完整：{path}")
        offset = 3 * 84 + 400 * 6
        for endian in ("<", ">"):
            fields = struct.unpack_from(endian + "3di2d36i1i", header, offset)
            if fields[-1] == 421:
                break
        else:
            raise ValueError(f"不是教学包格式的 DE421 JPLEPH：{path}")
        start, end, step, _, self.au, self.emrat = fields[:6]
        if (start, end, step) != (2414992.5, 2524624.5, 32.0):
            raise ValueError("历表时间范围或记录跨度与完整 DE421 不符")
        if not (1.49e8 < self.au < 1.50e8 and 81 < self.emrat < 82):
            raise ValueError("历表头 AU 或 EMRAT 异常")
        self.start, self.end, self.step = start, end, step
        n = int((end - start) / step)
        if path.stat().st_size != (n + 2) * _WORDS * 8:
            raise ValueError(f"JPLEPH 长度不符，检查文件是否完整：{path}")
        records = np.memmap(path, mode="r", dtype=endian + "f8", shape=(n+2, _WORDS))[2:]
        epochs = start + step * np.arange(n)
        if not (np.array_equal(records[:, 0], epochs) and
                np.array_equal(records[:, 1], epochs + step)):
            raise ValueError("历表记录日期不连续")
        self.coeff = {}
        ipt = np.array(fields[6:-1]).reshape(12, 3)
        # 文件中的第 3 项是地月质心，与 PLEPH 的目标编号 3 不同。
        for body in (3, 10, 11):
            first, count, parts = map(int, ipt[body - 1])
            lo = first - 1  # Fortran 索引从 1 开始
            hi = lo + parts * 3 * count
            if lo < 2 or count < 1 or parts < 1 or hi > _WORDS:
                raise ValueError(f"历表系数指针异常，项目 {body}")
            self.coeff[body] = records[:, lo:hi].reshape(n, parts, 3, count)

    def positions(self, jd, correction_seconds):
        # 在记录内加小量，避免给约 240 万的大 JD 直接加毫秒时再次舍入。
        rec, local = np.divmod(jd - self.start, self.step)
        shift, local = np.divmod(local + correction_seconds / _DAY, self.step)
        rec = (rec + shift).astype(np.int64)
        n = len(self.coeff[3])
        if np.any((rec < 0) | (rec > n) | ((rec == n) & (local != 0))):
            raise ValueError("TT 转换后超出 DE421 覆盖范围（JD TDB 2414992.5 至 2524624.5）")
        at_end = rec == n
        rec[at_end] = n - 1
        local[at_end] = self.step

        def interpolate(body):
            blocks = self.coeff[body]
            parts = blocks.shape[1]
            u = local * (parts / self.step)
            sub = np.minimum(u.astype(np.int64), parts - 1)
            x = 2 * (u - sub) - 1
            coeff = blocks[rec, sub].transpose(2, 0, 1)
            return np.polynomial.chebyshev.chebval(x[:, None], coeff, tensor=False)

        moon = interpolate(10)  # 历表直接给出地心月球
        earth = interpolate(3) - moon / (1.0 + self.emrat)
        return interpolate(11) - earth, moon


@lru_cache(maxsize=4)
def _load(path):
    return _Ephemeris(path)


def sun_moon(jd_tt, *, path=None):
    """返回 (sun_km, moon_km)，均为地心指向天体中心的 J2000 方向几何向量。

    输入为 JD(TT) 数字或数字数组。输入形状为 S 时，两项输出均为 S + (3,)。
    不施加光行时、光行差、岁差、章动或大气修正。path 可指定 JPLEPH 文件。
    """
    raw = np.asarray(jd_tt)
    if raw.dtype.kind not in "iuf":
        raise TypeError("请传入数值 JD(TT)，日期字符串请先调用 tt_jd()")
    if raw.dtype.kind == "f" and raw.dtype.itemsize < 8:
        raise TypeError("儒略日精度不足，请在生成时间序列时使用 float64")
    jd = raw.astype(np.float64, copy=False).reshape(-1)
    eph = _load(_DEFAULT if path is None else Path(path).expanduser().resolve())
    if not np.all(np.isfinite(jd) & (jd >= eph.start - 1) & (jd <= eph.end + 1)):
        raise ValueError("输入须为 DE421 覆盖范围内的有限 JD(TT)")
    sun = np.empty((jd.size, 3))
    moon = np.empty_like(sun)
    for i in range(0, jd.size, 8192):
        s = slice(i, i + 8192)
        sun[s], moon[s] = eph.positions(jd[s], _tdb_minus_tt(jd[s]))
    shape = raw.shape + (3,)
    return sun.reshape(shape), moon.reshape(shape)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tt", help='完整 TT 日期，如 "2025-03-14 07:00:00"')
    parser.add_argument("--path", help="JPLEPH 文件路径")
    args = parser.parse_args()
    sun, moon = sun_moon(tt_jd(args.tt), path=args.path)
    print(f"{args.tt} TT   geocentric XYZ (km)")
    for name, position in [("Sun", sun), ("Moon", moon)]:
        print(name, *(f"{v:.6f}" for v in position))
