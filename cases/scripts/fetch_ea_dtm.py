"""cases/scripts/fetch_ea_dtm.py -- fetch Environment Agency LiDAR tiles for a box.

    python cases/scripts/fetch_ea_dtm.py OUTDIR XMIN YMIN XMAX YMAX
           [--product lidar_composite_dtm] [--year 2022] [--res 1]

Downloads the OS 5 km tiles (British National Grid, EPSG:27700) that meet the
box XMIN-XMAX x YMIN-YMAX from the Defra Data Services Platform's survey
download (https://environment.data.gov.uk/survey; no account needed) into
OUTDIR/zips/ and extracts them into OUTDIR/tiles/. Tiles already downloaded
are kept. Then mosaic and crop them with cases/scripts/mosaic_dem.jl.

Default product: the LIDAR Composite DTM 2022 at 1 m, Open Government
Licence v3.0; attribution "(c) Environment Agency copyright and/or database
right 2022. All rights reserved." For Carlisle (docs/TEST_CASES.md section 3a):

    python cases/scripts/fetch_ea_dtm.py test/carlisle/ea_dtm_1m 338000 554000 344000 558500
    julia --project=. cases/scripts/mosaic_dem.jl \\
        test/carlisle/ea_dtm_1m/Carlisle_EA_DTM_1m_2022.tif 338000 554000 344000 558500 \\
        --crs-from test/carlisle/Carlisle_LiDAR_5m_mean.tif test/carlisle/ea_dtm_1m/tiles

Standard library only (any Python 3). Requests carry a generic User-Agent and
nothing else; failed requests are retried a few times with a pause.
"""

import argparse
import os
import sys
import time
import urllib.error
import urllib.request
import zipfile

BASE = "https://environment.data.gov.uk/tiles/collections/survey"
UA = "FloodA5-data-fetch/1.0"


def os_letters(x, y):
    """The two letters of the OS 100 km square holding (x, y) (metres, BNG)."""
    e, n = int(x // 100000), int(y // 100000)
    if not (0 <= e < 7 and 0 <= n < 13):
        raise ValueError(f"({x}, {y}) is outside the British National Grid")
    l1 = (19 - n) - (19 - n) % 5 + (e + 10) // 5
    l2 = (19 - n) * 5 % 25 + e % 5
    l1 += l1 > 7          # the grid has no I
    l2 += l2 > 7
    return chr(65 + l1) + chr(65 + l2)


def tile_id(x, y):
    """The OS 5 km tile holding (x, y), as the survey service names it (e.g. NY3550)."""
    xs, ys = int(x) % 100000, int(y) % 100000
    return "%s%d%d%d%d" % (os_letters(x, y), xs // 10000, (xs % 10000) // 5000 * 5,
                           ys // 10000, (ys % 10000) // 5000 * 5)


def tiles_for_box(x0, y0, x1, y1):
    out = []
    for xs in range(int(x0 // 5000) * 5000, int(-(-x1 // 5000)) * 5000, 5000):
        for ys in range(int(y0 // 5000) * 5000, int(-(-y1 // 5000)) * 5000, 5000):
            out.append(tile_id(xs + 1, ys + 1))
    return sorted(set(out))


def fetch(url, dest, tries=5):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=600) as r, open(dest + ".part", "wb") as f:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    f.write(b)
            os.replace(dest + ".part", dest)
            return
        except (urllib.error.URLError, OSError) as e:      # the service answers 404/429 at times
            if os.path.exists(dest + ".part"):
                os.remove(dest + ".part")
            if k == tries - 1:
                raise
            print(f"  {url}: {e}; again in {20 * (k + 1)} s", flush=True)
            time.sleep(20 * (k + 1))


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outdir")
    ap.add_argument("box", nargs=4, type=float, metavar=("XMIN", "YMIN", "XMAX", "YMAX"))
    ap.add_argument("--product", default="lidar_composite_dtm")
    ap.add_argument("--year", default="2022")
    ap.add_argument("--res", default="1")
    a = ap.parse_args(argv)
    zdir, tdir = os.path.join(a.outdir, "zips"), os.path.join(a.outdir, "tiles")
    os.makedirs(zdir, exist_ok=True)
    os.makedirs(tdir, exist_ok=True)
    for t in tiles_for_box(*a.box):
        url = f"{BASE}/{a.product}/{a.year}/{a.res}/{t}"
        z = os.path.join(zdir, f"{a.product}-{a.year}-{a.res}m-{t}.zip")
        if not os.path.exists(z):
            print(f"{t}: {url}", flush=True)
            fetch(url, z)
            time.sleep(3)
        with zipfile.ZipFile(z) as zf:
            for m in zf.infolist():
                name = os.path.basename(m.filename)
                if not name or m.is_dir():
                    continue
                with zf.open(m) as src, open(os.path.join(tdir, name), "wb") as dst:
                    dst.write(src.read())
                print(f"  {name}")
    print(f"tiles in {tdir}")


if __name__ == "__main__":
    main(sys.argv[1:])
