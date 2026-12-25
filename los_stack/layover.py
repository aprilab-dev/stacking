"""Teresa LOS Stacking 后处理：局部主动叠掩（顶底倒置），不判阴影或被动重叠区。
输入 WGS84 经纬度、北向上单波段 GeoTIFF。角度单位度，方位从正北顺时针。
"""

import json
import re
from pathlib import Path
import numpy as np
import rasterio as rio
from rasterio.windows import Window
from rasterio.vrt import WarpedVRT
from rasterio.enums import Resampling

A, E2 = 6378137.0, 0.0066943799901413165


def orbit(path):
    text = Path(path).read_text(errors="replace")
    m = re.search(r"NUMBER_OF_DATAPOINTS:\s*(\d+)", text)
    if not m:
        raise ValueError("Missing DORIS orbit state vectors")
    n = int(m[1])
    a = np.array(
        [line.split()[:4] for line in text[m.end() :].strip().splitlines()[:n]], float
    )
    if a.shape != (n, 4) or n < 5 or not np.isfinite(a).all():
        raise ValueError("Invalid state vectors")
    dt = np.diff(a[:, 0]) % 86400
    if not np.all((dt > 0) & (dt <= 60)):
        raise ValueError("Invalid orbit interval")
    return np.r_[0.0, np.cumsum(dt)], a[:, 1:]


def geometry(lat, lon, h, orbit_data):
    times, xyz = orbit_data
    # 地面点至卫星距离最小对应零多普勒时刻；邻近三个状态向量作二次插值。
    sy, cy, sx, cx = np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    N = A / np.sqrt(1 - E2 * sy**2)
    target = np.stack(
        ((N + h) * cy * cx, (N + h) * cy * sx, ((1 - E2) * N + h) * sy), axis=-1
    )
    center = target.reshape(-1, 3)[target.size // 6]
    idx = np.argmin(np.sum((xyz - center) ** 2, axis=1))
    s = np.full(h.shape, times[idx])
    for _ in range(5):
        i = np.clip(np.searchsorted((times[1:] + times[:-1]) * 0.5, s), 1, len(xyz) - 2)
        u = (s - times[i])[..., None]
        left = (times[i] - times[i - 1])[..., None]
        right = (times[i + 1] - times[i])[..., None]
        back = (xyz[i] - xyz[i - 1]) / left
        ahead = (xyz[i + 1] - xyz[i]) / right
        a = 2 * (ahead - back) / (left + right)
        v = back + 0.5 * a * left
        diff = xyz[i] + u * (v + 0.5 * u * a) - target
        vel = v + u * a
        step = np.sum(diff * vel, axis=-1) / np.sum(vel * vel + diff * a, axis=-1)
        s -= step
    if not np.all((s >= 0) & (s <= times[-1]) & (abs(step) < 1e-4)):
        raise ValueError("Orbit does not bracket scene")
    x, y, z = np.moveaxis(diff, -1, 0)
    e = -sx * x + cx * y
    n = -sy * (cx * x + sx * y) + cy * z
    up = cy * (cx * x + sx * y) + sy * z
    # 水平近距到远距方向与地面指向卫星的水平分量相反。
    return (
        np.degrees(np.arctan2(np.hypot(e, n), up)),
        np.degrees(np.arctan2(-e, -n)) % 360,
    )


def classify(east, north, inc, az):
    angle = np.deg2rad(az)
    slope = np.degrees(np.arctan(east * np.sin(angle) + north * np.cos(angle)))
    good = np.isfinite(slope) & (inc > 0) & (inc < 90)
    # dR/dx = sin(theta) - cos(theta) * dh/dx，负号表示顶底倒置。
    return np.where(good, (slope > inc).astype("uint8"), 255).astype("uint8"), np.where(
        good, slope - inc, np.nan
    )


def run(a, cfg):
    if a.res:
        xyz = orbit(a.res)
    else:
        az = (a.heading + (90 if a.side == "right" else -90)) % 360
    out = Path(a.out)
    with rio.open(a.velocity) as src, rio.open(a.dem) as dem:
        for ds in [src, dem]:
            tr = ds.transform
            if (
                ds.count != 1
                or ds.crs != rio.crs.CRS.from_epsg(4326)
                or tr.b
                or tr.d
                or tr.a <= 0
                or tr.e >= 0
            ):
                raise ValueError("Need single band north-up EPSG:4326: " + ds.name)
        if src.tags().get("units", "mm/year").lower() not in [
            "mm/yr",
            "mm/year",
            "mm/a",
        ]:
            raise ValueError("Expected mm/year")
        # 在 DEM 原生网格上计算坡度，带一格缓冲；不把插值加密误作 DEM 分辨率提高。
        t = src.transform
        cols = np.floor(
            (t.c + (np.arange(src.width) + 0.5) * t.a - tr.c) / tr.a
        ).astype(int)
        rows = np.floor(
            (t.f + (np.arange(src.height) + 0.5) * t.e - tr.f) / tr.e
        ).astype(int)
        x0, x1 = max(0, cols.min() - 1), min(dem.width, cols.max() + 2)
        y0, y1 = max(0, rows.min() - 1), min(dem.height, rows.max() + 2)
        if x1 - x0 < 3 or y1 - y0 < 3:
            raise ValueError("Insufficient DEM overlap")
        win = Window(x0, y0, x1 - x0, y1 - y0)
        h = dem.read(1, window=win, out_dtype="float64", masked=True).filled(np.nan)
        h[(h < -12000) | (h > 10000)] = np.nan
        lat = np.deg2rad(tr.f + (np.arange(y0, y1)[:, None] + 0.5) * tr.e)
        lon = np.deg2rad(tr.c + (np.arange(x0, x1)[None, :] + 0.5) * tr.a)
        d = 1 - E2 * np.sin(lat) ** 2
        dx = np.deg2rad(tr.a) * A * np.cos(lat) / np.sqrt(d)
        dy = np.deg2rad(-tr.e) * A * (1 - E2) / d**1.5
        north, east = np.gradient(h)
        north /= -dy
        east /= dx
        east[~np.isfinite(h)] = np.nan
        east[[0, -1], :] = np.nan
        east[:, [0, -1]] = np.nan
        if a.res:
            inc = np.empty_like(h)
            az = np.empty_like(h)
            for i in range(0, len(h), 64):
                sl = slice(i, i + 64)
                inc[sl], az[sl] = geometry(lat[sl], lon, np.nan_to_num(h[sl]), xyz)
        else:
            try:
                inc = np.full_like(h, float(a.incidence))
            except ValueError:
                with rio.open(a.incidence) as ds:
                    if not ds.crs or ds.count != 1:
                        raise ValueError("Invalid incidence raster")
                    with WarpedVRT(
                        ds,
                        crs=dem.crs,
                        transform=dem.window_transform(win),
                        width=h.shape[1],
                        height=h.shape[0],
                        dtype="float32",
                        nodata=np.nan,
                        resampling=Resampling.bilinear,
                    ) as vrt:
                        inc = vrt.read(1)
        mask, margin = classify(east, north, inc, az)
        valid = mask != 255
        if not valid.any():
            raise ValueError("No valid DEM / incidence samples")
        cols -= x0
        rows -= y0

        def match(data, fill):
            z = data[np.ix_(rows.clip(0, len(h) - 1), cols.clip(0, h.shape[1] - 1))]
            z[(rows < 0) | (rows >= h.shape[0]), :] = fill
            z[:, (cols < 0) | (cols >= h.shape[1])] = fill
            return z

        m = match(mask, 255)
        v = src.read(1, masked=True, out_dtype="float32").filled(np.nan)
        ok = np.isfinite(v)
        keep = ok & (m == 0)
        if not np.any(ok & (m != 255)):
            raise ValueError("No geometry on valid LOS pixels")
        report = dict(
            parameters=vars(a),
            valid=int(ok.sum()),
            active=int((ok & (m == 1)).sum()),
            unknown=int((ok & (m == 255)).sum()),
            kept=int(keep.sum()),
            incidence_deg=np.percentile(inc[valid], [0, 50, 100]).tolist(),
            look_azimuth_deg=float(np.median(az[valid]) if a.res else az),
        )
        out.mkdir(parents=True, exist_ok=False)

        def save(name, data, units, nodata=np.nan):
            with rio.open(
                out / (name + ".tif"),
                "w",
                driver="GTiff",
                crs=src.crs,
                transform=t,
                count=1,
                height=src.height,
                width=src.width,
                compress="deflate",
                tiled=True,
                dtype="uint8" if nodata == 255 else "float32",
                nodata=nodata,
            ) as dst:
                dst.write(data, 1)
                dst.update_tags(units=units, model="active layover only")

        save("layover_mask", m, "0 clear, 1 active layover, 255 unknown", 255)
        save("layover_margin", match(margin, np.nan), "degree")
        save("incidence", match(np.where(valid, inc, np.nan), np.nan), "degree")
        filtered = np.where(keep, v, np.nan)
        save("velocity_masked", filtered, "mm/year")
        (out / "summary.json").write_text(json.dumps(report, indent=2))
        print(json.dumps(report))
        if not cfg.plot:
            return
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.colors import ListedColormap

        fig, axes = plt.subplots(1, 3, figsize=(13, 7), layout="constrained")
        for ax, data, title in zip(
            axes,
            [v, m, filtered],
            ["Original LOS", "Active layover (red)", "Masked LOS"],
        ):
            mid = ax is axes[1]
            cm = (
                ListedColormap(["#dae2e7", "#cc3322"])
                if mid
                else plt.get_cmap(cfg.velocity_cmap)
            )
            img = ax.imshow(
                np.ma.masked_where((m == 255) | ~ok, data) if mid else data,
                extent=(
                    src.bounds.left,
                    src.bounds.right,
                    src.bounds.bottom,
                    src.bounds.top,
                ),
                aspect=1 / np.cos(lat.mean()),
                cmap=cm,
                vmin=0 if mid else -cfg.velocity_limit,
                vmax=1 if mid else cfg.velocity_limit,
                interpolation="nearest",
            )
            ax.set_title(title)
            ax.ticklabel_format(useOffset=False)
            ax.locator_params(nbins=4)
        fig.colorbar(
            img,
            ax=axes,
            orientation="horizontal",
            fraction=0.045,
            label="LOS velocity (mm/yr)",
            extend="both",
        )
        fig.savefig(out / "comparison.png", dpi=cfg.dpi)
        plt.close(fig)
