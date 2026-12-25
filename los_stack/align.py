"""Nearest-neighbor harmonization of overlapping LOS grids, one stack only."""

from pathlib import Path
import csv, math
import rasterio as rio
from rasterio.warp import reproject, Resampling
import numpy as np
from . import stacking as s


def run(p):
    pairs = s.discover(p)
    if not pairs:
        raise ValueError("No selected inputs")
    boxes = []
    for i, (name, days, path) in enumerate(pairs):
        with rio.open(path) as ds:
            if i == 0:
                crs = ds.crs
            if (
                not crs
                or ds.crs != crs
                or not ds.transform.is_rectilinear
                or ds.transform.a <= 0
                or ds.transform.e >= 0
            ):
                raise ValueError(
                    "Use north-up unrotated rasters with one common CRS: " + name
                )
            if ds.count != 1 or ds.tags().get("units", "").lower() not in (
                "m",
                "metre",
                "meter",
                "metres",
                "meters",
            ):
                raise ValueError("Need single-band LOS with units=m: " + name)
            boxes.append([*ds.bounds, *ds.res])
    l, b, r, t, x, y = np.array(boxes).T
    dx, dy = np.median(x), np.median(y)
    w, h = math.ceil((r.max() - l.min()) / dx), math.ceil((t.max() - b.min()) / dy)
    if not (l.max() < r.min() and b.max() < t.min() and 0 < w * h <= p.max_pixels):
        raise ValueError("No common overlap or grid exceeds configured pixel limit")
    tr = rio.transform.from_origin(l.min(), t.max(), dx, dy)
    p.output.mkdir(parents=True, exist_ok=False)
    for name, days, path in pairs:
        out = p.output / name / p.los_file
        out.parent.mkdir(parents=True)
        with rio.open(path) as ds:
            dest = np.full((h, w), np.nan, np.float32)
            reproject(
                s.read(ds, None),
                dest,
                src_transform=ds.transform,
                src_crs=crs,
                src_nodata=np.nan,
                dst_transform=tr,
                dst_crs=crs,
                dst_nodata=np.nan,
                resampling=Resampling.nearest,
            )
            if not np.isfinite(dest).any():
                raise ValueError("Empty LOS " + name)
            with rio.open(
                out,
                "w",
                driver="GTiff",
                count=1,
                dtype="float32",
                crs=crs,
                transform=tr,
                height=h,
                width=w,
                nodata=np.nan,
                compress="deflate",
                tiled=True,
            ) as f:
                f.write(dest, 1)
                f.update_tags(units="m", alignment="nearest")
        print(name, w, h)
    with (p.output / "pair_selection.csv").open("w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["name", "status"])
        wr.writerows((n, "selected") for n, _, _ in pairs)
