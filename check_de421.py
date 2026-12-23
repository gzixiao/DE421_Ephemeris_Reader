"""运行 python check_de421.py。可追加 --fortran 和 --erfa 独立核对。"""

import argparse
import io
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from de421 import _DEFAULT, _load, _tdb_minus_tt, format_tt, sun_moon, tt_jd


def basic():
    assert tt_jd("2000-01-01 12:00:00") == 2451545.0
    assert format_tt(tt_jd("2024-02-29 23:59:59.9")) == "2024-03-01 00:00:00"
    assert format_tt(tt_jd("2024-12-31 23:59:59.5")) == "2025-01-01 00:00:00"
    assert format_tt(tt_jd("2024-12-31 23:59:59.499")) == "2024-12-31 23:59:59"
    t = tt_jd("2025-03-14 07:00:00")
    times = t + np.array([[0, -1], [0.5, 0]])
    sun, moon = sun_moon(times)
    assert sun.shape == moon.shape == (2, 2, 3)
    for i in np.ndindex(times.shape):
        np.testing.assert_allclose(sun_moon(times[i]), [sun[i], moon[i]], rtol=0, atol=1e-7)
    assert sun_moon([])[0].shape == (0, 3)
    assert 1.46e8 < np.linalg.norm(sun[0, 0]) < 1.53e8
    assert 3.4e5 < np.linalg.norm(moon[0, 0]) < 4.1e5
    for func, arg in [(tt_jd, "2025-03-14 07:00:00Z"), (sun_moon, np.nan),
                      (sun_moon, 60000), (sun_moon, np.float32(t)), (sun_moon, 2524625)]:
        try:
            func(arg)
        except (ValueError, TypeError):
            continue
        raise AssertionError(f"unexpectedly accepted {arg!r}")
    print("PASS calendar, units, array shape, scalar/batch, invalid inputs")


def testpo(source):
    # 文件时间直接是星历自变量，不应二次加上 TDB-TT。
    eph = _load(_DEFAULT)
    errors = []
    for line in (source / "testpo.421").read_text(encoding="ascii").splitlines():
        if not line.startswith("421 "):
            continue
        target, center, coord = int(line[25:28]), int(line[28:31]), int(line[31:34])
        if {target, center} not in ({3, 10}, {3, 11}) or coord > 3:
            continue
        jd = np.array([float(line[15:25])])
        sun, moon = eph.positions(jd, 0)
        vector = sun if 11 in (target, center) else moon
        value = vector[0, coord-1] / eph.au * (1 if center == 3 else -1)
        errors.append(abs(value - float(line[34:])))
    assert errors and max(errors) < 1e-13, errors
    print(f"PASS testpo.421: {len(errors)} matching position components, max {max(errors):.3g} AU")


def fortran(source):
    # 只在临时目录编译教学包的子程序。DPLEPH 允许分两部分传入历元。
    routines = (source / "testeph.f").read_bytes()
    routines = routines[routines.index(b"      SUBROUTINE FSIZER3"):]
    driver = """program compare
      implicit none
      double precision t(2), sun(6), moon(6), pvsun(6)
      logical km, bary
      integer ios
      common /stcomx/ km, bary, pvsun
      km = .true.
      bary = .false.
      do
         read(*,*,iostat=ios) t
         if (ios /= 0) exit
         call dpleph(t,11,3,sun)
         call dpleph(t,10,3,moon)
         write(*,'(6ES26.17)') sun(1:3),moon(1:3)
      enddo
    end program
    """
    a = tt_jd("2024-01-01 00:00:00")
    b = tt_jd("2043-01-01 00:00:00")
    boundaries = np.arange(a + (2414992.5 - a) % 4, b, 4)
    times = np.r_[np.arange(a, b, 1.0) + 0.37123, boundaries,
                  boundaries - 1/86400, boundaries + 1/86400,
                  tt_jd("2025-03-14 07:00:00")]
    dt = _tdb_minus_tt(times) / 86400
    data = "".join(f"{jd:.17g} {offset:.17g}\n" for jd, offset in zip(times, dt))
    with tempfile.TemporaryDirectory() as directory:
        tmp = Path(directory)
        (tmp / "reader.f").write_bytes(routines)
        (tmp / "compare.f90").write_text(driver, encoding="ascii")
        subprocess.run(["gfortran", "-O2", "-std=legacy", "reader.f", "compare.f90",
                        "-o", "compare"], cwd=tmp, check=True)
        binary = tmp / ("compare.exe" if sys.platform == "win32" else "compare")
        run = subprocess.run([str(binary)], cwd=_DEFAULT.parent, input=data,
                             text=True, stdout=subprocess.PIPE, check=True)
    reference = np.loadtxt(io.StringIO(run.stdout))
    actual = np.column_stack(sun_moon(times))
    np.testing.assert_allclose(actual, reference, rtol=0, atol=1e-6)
    diff = np.abs(reference - actual)
    print(f"PASS DPLEPH: {len(times)} epochs, max component difference (km) "
          f"Sun {diff[:, :3].max():.4g}, Moon {diff[:, 3:].max():.4g}")


def check_time():
    import erfa
    t = np.arange(tt_jd("2024-01-01 00:00:00"), tt_jd("2043-01-01 00:00:00"), 0.25)
    err = np.abs(_tdb_minus_tt(t) - erfa.dtdb(t, 0, 0, 0, 0, 0)).max()
    assert err < 1e-5, err
    print(f"PASS pyerfa {erfa.__version__}: {len(t)} epochs, max time difference {err*1e6:.4f} us")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fortran", action="store_true", help="使用 gfortran 对照原始 DPLEPH")
    parser.add_argument("--erfa", action="store_true", help="使用已安装的 pyerfa 核对 TDB-TT")
    parser.add_argument("--source", type=Path, default=Path(__file__).resolve().parent / "DE421_ucas")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("检查时请勿启用 python -O")
    print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}, file {_DEFAULT}")
    basic()
    testpo(args.source)
    if args.fortran:
        fortran(args.source)
    if args.erfa:
        check_time()
