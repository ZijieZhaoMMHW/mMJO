"""Rebuild case_data.mat with Python 3, numpy, scipy and curl. Run from any directory."""
from datetime import date, timedelta
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import struct
import numpy as np
from scipy.io import savemat

HERE = Path(__file__).resolve().parent
PSL = "https://psl.noaa.gov/thredds/dodsC/Datasets/"
NINO = "https://psl.noaa.gov/data/correlation/nina34.anom.data"
BOM = ("https://raw.githubusercontent.com/khalilv/mjo-predict/"
       "f70e426394ddfb88f76d0b09c3e6400e17453627/data/observed/bom_rmm.74toRealtime.txt")


def fetch(url):
    return subprocess.check_output(["curl", "-g", "-fLsS", "--retry", "3",
                                    "--max-time", "180", url])


def grid(url, shape, day0, wind):
    # Decode one DAP2 Grid and verify its coordinate maps against the request.
    header, body = fetch(url).split(b"Data:\n", 1)
    if b"Grid {" not in header:
        raise ValueError("Expected a DAP2 grid")
    pos = 0

    def read(n, dtype):
        nonlocal pos
        if struct.unpack_from(">II", body, pos) != (n, n):
            raise ValueError("Unexpected DAP2 vector length")
        pos += 8
        x = np.frombuffer(body, dtype, n, pos)
        pos += x.nbytes
        return x

    x = read(int(np.prod(shape)), ">f4").reshape(shape)
    t = read(shape[0], ">f8")
    np.testing.assert_array_equal(t, 24*((day0-date(1800, 1, 1)).days+np.arange(len(t))))
    if wind:
        np.testing.assert_array_equal(read(2, ">f4"), [850, 200])
    np.testing.assert_array_equal(read(7, ">f4"), np.arange(15, -16, -5))
    np.testing.assert_array_equal(read(36, ">f4"), np.arange(0, 360, 10))
    if pos != len(body) or not np.all(np.isfinite(x)) or np.max(np.abs(x)) > 1000:
        raise ValueError("Incomplete field or missing data")
    return x


def main():
    olr, u850, u200, dates = [], [], [], []
    for year in range(2001, 2012):
        print("Downloading", year, flush=True)
        start = date(year, 1, 1)
        n = (date(year+1, 1, 1)-start).days
        i = (start-date(1974, 6, 1)).days
        space = "[30:2:42][0:4:143]"
        o = grid(PSL + "interp_OLR/olr.day.mean.nc.dods?olr"
                 + f"[{i}:{i+n-1}]" + space, (n, 7, 36), start, False)
        w = grid(PSL + f"ncep.reanalysis.dailyavgs/pressure/uwnd.{year}.nc.dods?"
                 + f"uwnd[0:{n-1}][2:7:9]" + space, (n, 2, 7, 36), start, True)
        olr.append(o)
        u850.append(w[:, 0])
        u200.append(w[:, 1])
        dates.extend(start+timedelta(days=k) for k in range(n))

    monthly = {}
    for row in fetch(NINO).decode().splitlines():
        p = row.split()
        if len(p) == 13 and p[0].isdigit():
            for m, value in enumerate(p[1:], 1):
                monthly[int(p[0]), m] = float(value)
    # Monthly anomaly assigned to the corresponding calendar month.
    enso = np.array([monthly[d.year, d.month] for d in dates])
    if not np.all(np.abs(enso) < 10):
        raise ValueError("Missing ENSO anomaly")
    reference = {}
    for row in fetch(BOM).decode().splitlines():
        p = row.split()
        if len(p) >= 7 and p[0].isdigit():
            reference[date(*map(int, p[:3]))] = list(map(float, p[3:7]))
    ref = np.array([reference[d] for d in dates])
    if not np.all(np.abs(ref) < 100) or not np.allclose(np.hypot(*ref[:, :2].T), ref[:, 3], atol=2e-5, rtol=0):
        raise ValueError("Missing or inconsistent reference")
    data = dict(lon=np.arange(0., 360., 10), lat=np.arange(15., -16., -5),
                time=[d.toordinal()+366 for d in dates], enso=enso,
                bom=ref[:, :2].T, bom_phase=ref[:, 2], bom_amplitude=ref[:, 3])
    for key, fields in zip(["olr", "u850", "u200"], [olr, u850, u200]):
        data[key] = np.concatenate(fields).astype("float32").T
    with TemporaryDirectory(dir=HERE) as tmp:
        out = Path(tmp)/"case_data.mat"
        savemat(out, data, do_compression=True, oned_as="column")
        out.replace(HERE/out.name)


if __name__ == "__main__":
    main()
