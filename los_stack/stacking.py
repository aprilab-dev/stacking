"""TERESA LOS stacking. Input metres, output mm/year."""

import csv
import re
import math
from contextlib import ExitStack
from datetime import datetime
from pathlib import Path
import numpy as np
import rasterio as rio
from rasterio.windows import Window

METHODS = ("stack", "ls", "robust_stack", "robust_ls")


def discover(a):
    cfg = a
    p = a.root.resolve()
    for sub in ("workspace/pairs", "pairs", "."):
        if (p / sub).is_dir() and (
            (p / sub / "pair_selection.csv").exists()
            or any((p / sub).glob("????????_????????"))
        ):
            p = p / sub
            break
    if a.list:
        names = [
            x.strip()
            for x in a.list.read_text().splitlines()
            if x.strip() and not x.strip().startswith("#")
        ]
    elif (p / "pair_selection.csv").exists():
        with (p / "pair_selection.csv").open(encoding="utf-8-sig") as f:
            names = [r["name"] for r in csv.DictReader(f) if r["status"] == "selected"]
    else:
        names = [d.name for d in p.glob("????????_????????") if d.is_dir()]
    pairs = []
    seen = set()
    for name in sorted(names):
        if not re.fullmatch(r"[0-9]{8}_[0-9]{8}", name):
            raise ValueError("Invalid pair: " + name)
        start, end = [datetime.strptime(x, "%Y%m%d") for x in name.split("_")]
        days = (end - start).days
        if days <= 0 or name != start.strftime("%Y%m%d") + "_" + end.strftime("%Y%m%d"):
            raise ValueError("Expected chronological YYYYMMDD_YYYYMMDD: " + name)
        if a.max_days and days > a.max_days:
            continue
        path = p / name / cfg.los_file
        if name in seen or path.resolve() in seen:
            raise ValueError("Duplicate pair: " + name)
        seen.update([name, path.resolve()])
        if not path.is_file():
            raise FileNotFoundError(path)
        pairs.append((name, days, path))
    return pairs


def read(ds, win):
    x = ds.read(1, window=win, masked=True, out_dtype="float64").filled(np.nan)
    x[~np.isfinite(x)] = np.nan
    return x


def offsets(src, a, days, out):
    cfg = a
    d = src[0]
    first = max(1, math.ceil(math.sqrt(d.width * d.height / cfg.reference_samples)))
    if a.ref:
        first = min(
            first,
            max(
                1,
                int(
                    min(
                        (a.ref[2] - a.ref[0]) / d.res[0],
                        (a.ref[3] - a.ref[1]) / d.res[1],
                    )
                    / (5 * cfg.block)
                ),
            ),
        )
    errors = []
    for step in sorted(
        {first, *[k for k in cfg.ref_strides if k < first]}, reverse=True
    ):
        try:
            return reference_at(src, a, days, out, step)
        except ReferenceErrorV3 as err:
            print("Reference retry", step, err, flush=True)
            errors.append((step, str(err)))
    raise ValueError(f"Insufficient stable reference: {errors}")


class ReferenceErrorV3(ValueError):
    pass


def reference_at(src, a, days, out, step):
    cfg = a
    import warnings

    d = src[0]
    if a.no_ref:
        return np.zeros(len(src)), 0, "none"
    if (a.ref or cfg.exclude_boxes) and d.crs.to_epsg() != 4326:
        raise ValueError("Reference boxes require EPSG:4326")
    y, x = np.mgrid[0 : d.height : step, 0 : d.width : step]
    lon, lat = d.transform * (x + 0.5, y + 0.5)
    eligible = np.ones(x.shape, bool)

    def inside(box):
        w, s, e, n = box
        if not (w < e and s < n):
            raise ValueError("Invalid reference/exclusion bounds")
        return (lon >= w) & (lon <= e) & (lat >= s) & (lat <= n)

    if a.ref:
        eligible &= inside(a.ref)
    for box in cfg.exclude_boxes:
        eligible &= ~inside(box)

    def sample(ds):
        return np.concatenate(
            [
                read(ds, Window(0, j, d.width, min(step * 32, d.height - j)))[
                    ::step, ::step
                ].copy()
                for j in range(0, d.height, step * 32)
            ]
        )

    z = np.stack([sample(s) for s in src]) * 1000
    t = np.asarray(days)[:, None, None] / 365.25
    valid = np.isfinite(z)
    base = eligible & (valid.mean(0) >= cfg.ref_valid)
    if base.sum() < cfg.min_reference:
        raise ReferenceErrorV3("No high-coverage reference area")
    preliminary = np.nanmedian(z[:, base], axis=1)
    if not np.isfinite(preliminary).all():
        raise ReferenceErrorV3("Insufficient reference coverage by pair")
    # Only allocate robust fits for spatially supported samples.
    support = eligible & (valid.mean(0) >= cfg.support_valid)
    obs = z[:, support] - preliminary[:, None]
    fit0, rejected = robust(cfg, obs, t.ravel(), 2, False)
    v = np.full(x.shape, np.nan)
    rms = v.copy()
    v[support] = fit0[0]
    rms[support] = fit0[5]
    obs[rejected] = np.nan
    mid = len(src) // 2

    def slope(ix):
        return np.nansum(obs[ix], 0) / np.sum(np.isfinite(obs[ix]) * t[ix, :, 0], 0)

    with np.errstate(invalid="ignore"):
        halves = (abs(slope(slice(None, mid))) <= cfg.ref_half_speed) & (
            abs(slope(slice(mid, None))) <= cfg.ref_half_speed
        )
    good = base & (abs(v) <= cfg.ref_speed) & (rms <= cfg.ref_rms)
    good[support] &= halves & (fit0[3] <= cfg.max_ref_reject * valid[:, support].sum(0))
    before = int(good.sum())
    from numpy.lib.stride_tricks import sliding_window_view

    # Reject coherent movement even if an individual point is near zero.
    nearby = np.where(eligible & (valid.mean(0) >= cfg.support_valid), v, np.nan)
    for pixels in cfg.ref_radii_px:
        radius = max(1, round(pixels / step))
        side = 2 * radius + 1
        grid = sliding_window_view(
            np.pad(nearby, radius, constant_values=np.nan), (side, side)
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            ii, jj = np.where(good)
            for start in range(0, len(ii), 4096):
                u, w = ii[start : start + 4096], jj[start : start + 4096]
                block = grid[u, w]
                good[u, w] = (
                    np.isfinite(block).mean((1, 2)) >= cfg.support_fraction
                ) & (abs(np.nanmedian(block, (1, 2))) <= cfg.local_trend)
    # Select stable neighborhoods, not isolated zero crossings.
    blocks = []
    for i in range(0, x.shape[0] - cfg.block + 1, cfg.block):
        for j in range(0, x.shape[1] - cfg.block + 1, cfg.block):
            sl = np.s_[i : i + cfg.block, j : j + cfg.block]
            support = eligible[sl] & (
                valid[:, sl[0], sl[1]].mean(0) >= cfg.support_valid
            )
            if (
                not eligible[sl].all()
                or support.mean() < cfg.support_fraction
                or good[sl].sum() < cfg.min_points
            ):
                continue
            a50, a85 = np.percentile(abs(v[sl][support]), [50, 85])
            if (
                a50 > cfg.neighbor_med
                or a85 > cfg.neighbor_p85
                or np.median(rms[sl][support]) > cfg.ref_rms
            ):
                continue
            ii, jj = np.where(good[sl])
            blocks.append((ii + i, jj + j, a50, a85))
    print(
        "Reference stride, high coverage, temporal, spatial, blocks:",
        step,
        base.sum(),
        before,
        good.sum(),
        len(blocks),
        flush=True,
    )
    if len(blocks) < cfg.min_blocks:
        raise ReferenceErrorV3(
            f"Only {len(blocks)} stable blocks. Check reference area."
        )
    # Equal weight per block. Reserve every fifth block for spatial checks.
    hold = np.arange(len(blocks)) % cfg.holdout_interval == 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        med = np.stack(
            [np.nanmedian(z[:, i, j], axis=1) for i, j, _, _ in blocks], axis=1
        )
        # All selected block medians estimate each pair datum, including common offsets.
        bias = np.nanmedian(med[:, ~hold], axis=1)
    support_count = np.isfinite(med[:, ~hold]).sum(1)
    if support_count.min() < cfg.min_pair_blocks or not np.isfinite(bias).all():
        raise ReferenceErrorV3("Too few reference blocks for a pair")
    if (~hold).sum() < cfg.min_blocks:
        raise ReferenceErrorV3("Insufficient blocks after holdout")
    mask = np.zeros(d.shape, np.uint8)
    with (out / "reference_blocks.csv").open("w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(
            [
                "role",
                "x",
                "y",
                "samples",
                "median_abs_pre_mm_y",
                "p85_abs_pre_mm_y",
                "relative_mm_y",
                "rms_mm",
            ]
        )
        for k, (i, j, m, q) in enumerate(blocks):
            mask[y[i, j], x[i, j]] = 2 if hold[k] else 1
            obs = med[:, k] - bias
            speed = robust(cfg, obs[:, None], t.ravel(), 2, False)[0][0, 0]
            wr.writerow(
                [
                    "check" if hold[k] else "reference",
                    lon[i, j].mean(),
                    lat[i, j].mean(),
                    len(i),
                    m,
                    q,
                    speed,
                    np.sqrt(np.nanmean((obs - speed * t.ravel()) ** 2)),
                ]
            )
    with rio.open(
        out / "reference_samples.tif",
        "w",
        driver="GTiff",
        width=d.width,
        height=d.height,
        crs=d.crs,
        transform=d.transform,
        count=1,
        dtype="uint8",
        nodata=0,
        compress="deflate",
    ) as dest:
        dest.write(mask, 1)
        dest.update_tags(classes="1 reference, 2 spatial check")
    return (
        bias / 1000,
        int((mask == 1).sum()),
        f"relative stable candidates, stride {step}, {(~hold).sum()} blocks + {hold.sum()} checks",
    )


from numba import njit, prange


@njit(parallel=True)
def fit(data, t, min_n, ls, k, floor, iterations, tol):
    result = np.full((3, data.shape[0]), np.nan)
    for p in prange(data.shape[0]):
        valid = np.isfinite(data[p])
        if valid.sum() < min_n:
            continue
        y = data[p][valid]
        time = t[valid]
        rates = y / time
        order = np.argsort(rates)
        acc = 0.0
        half = 0.5 * time.sum()
        speed = rates[order[-1]]
        for j in order:
            acc += time[j]
            if acc >= half:
                speed = rates[j]
                break
        for it in range(iterations):
            res = y - time * speed
            scale = max(floor, 1.4826 * np.median(np.abs(res - np.median(res))))
            num = den = 0.0
            for j in range(len(time)):
                w = k * scale / max(k * scale, abs(res[j]))
                if ls:
                    w *= time[j]
                num += w * y[j]
                den += w * time[j]
            delta = num / den - speed
            speed = num / den
            if abs(delta) < tol:
                break
        res = y - time * speed
        scale = max(floor, 1.4826 * np.median(np.abs(res - np.median(res))))
        result[0, p] = speed
        result[1, p] = np.sum(np.abs(res) > k * scale) / len(y)
        result[2, p] = np.sqrt(np.mean(np.minimum(res * res, (k * scale) ** 2)))
    return result


def robust(cfg, obs, time, minimum, ls):
    """Input [pair, pixel] mm. Single MAD rejection pass, then refit retained values."""

    def estimate(y):
        return fit(
            np.ascontiguousarray(y.T),
            time,
            minimum,
            ls,
            cfg.huber_k,
            cfg.min_scale,
            cfg.iterations,
            cfg.tol,
        )

    import warnings

    a = estimate(obs)
    residual = obs - time[:, None] * a[0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        scale = np.maximum(
            cfg.min_scale,
            1.4826
            * np.nanmedian(abs(residual - np.nanmedian(residual, axis=0)), axis=0),
        )
    n = np.isfinite(obs).sum(0)
    reject = (
        cfg.reject_outliers
        & (n >= cfg.min_clip_n)
        & (abs(residual) > cfg.outlier_sigma * scale)
    )
    cnt = reject.sum(0)
    changed = cnt > 0
    if changed.any():
        a[:, changed] = estimate(np.where(reject[:, changed], np.nan, obs[:, changed]))
    final = n - cnt
    err = obs - time[:, None] * a[0]
    rms = np.sqrt(np.nansum(np.where(reject, 0.0, err**2), 0) / np.maximum(final, 1))
    rms[~np.isfinite(a[0])] = np.nan
    return np.vstack((a, cnt, final, rms)), reject


def solve(cfg, values, days, minimum, method, stats=None):
    valid = np.isfinite(values)
    n = valid.sum(axis=0)
    t = np.asarray(days, dtype=float)[:, None, None] / 365.25
    y = np.where(valid, values * 1000.0, 0.0)
    exposure = (valid * t).sum(axis=0)
    if method.startswith("robust_"):
        shape = n.shape
        use = n >= minimum
        a = np.full((6,) + shape, np.nan)
        if use.any():
            result, rejected = robust(
                cfg, values[:, use] * 1000.0, t.ravel(), minimum, method == "robust_ls"
            )
            a[:, use] = result
            if stats is not None:
                stats[:, 0] += valid[:, use].sum(1)
                stats[:, 1] += rejected.sum(1)
        v = a[0]
        rms = np.sqrt(
            np.where(valid, (y - v * t) ** 2, 0.0).sum(axis=0) / np.maximum(n, 1)
        )
        rms[~np.isfinite(v)] = np.nan
        return (
            v,
            n,
            rms,
            exposure * 365.25,
            a[1],
            a[2],
            a[3],
            a[3] / np.maximum(n, 1),
            a[4],
            a[5],
        )
    if method == "stack":
        num, den = y.sum(axis=0), exposure
    else:
        num, den = (y * t).sum(axis=0), (valid * t * t).sum(axis=0)
    v = np.divide(num, den, out=np.full_like(num, np.nan), where=n >= minimum)
    rms = np.sqrt(np.where(valid, (y - v * t) ** 2, 0.0).sum(axis=0) / np.maximum(n, 1))
    rms[n < minimum] = np.nan
    return v, n, rms, exposure * 365.25


def run(a):
    cfg = a
    if not (
        cfg.outlier_sigma > cfg.huber_k
        and 0 <= cfg.max_ref_reject < 1
        and min(cfg.ref_strides) > 0
    ):
        raise ValueError("Check quality settings")
    pairs = discover(a)
    minimum = (
        a.min_pairs
        if a.min_pairs is not None
        else max(2, math.ceil(len(pairs) * cfg.min_fraction))
    )
    if not 1 <= minimum <= len(pairs):
        raise ValueError(f"Found {len(pairs)} pairs, requested minimum {minimum}")
    out = a.out.resolve()
    with ExitStack() as ctx:
        src = [ctx.enter_context(rio.open(p)) for _, _, p in pairs]
        d = src[0]
        for s in src:
            if not s.crs or (s.crs, s.shape, s.transform) != (
                d.crs,
                d.shape,
                d.transform,
            ):
                raise ValueError("Grid mismatch: " + s.name)
            if s.count != 1 or s.tags().get("units", "").lower() not in (
                "m",
                "metre",
                "meter",
                "metres",
                "meters",
            ):
                raise ValueError("Expected single-band metres: " + s.name)
        print("Pairs:", len(src), "grid:", d.shape, "minimum:", minimum, flush=True)
        import numba

        numba.set_num_threads(min(cfg.threads, numba.config.NUMBA_NUM_THREADS))
        if (
            min(
                cfg.min_scale,
                cfg.huber_k,
                cfg.iterations,
                cfg.tol,
                cfg.block,
                cfg.min_blocks,
                cfg.min_points,
            )
            <= 0
        ):
            raise ValueError("Invalid robust parameters")
        out.mkdir(parents=True, exist_ok=False)
        off, k, ref = offsets(src, a, [p[1] for p in pairs], out)
        print("Reference:", ref, k, flush=True)
        with (out / "pairs.csv").open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["pair", "days", "reference_m", "source"])
            for (name, days, path), bias in zip(pairs, off):
                writer.writerow([name, days, bias, path])
        stats = np.zeros((len(pairs), 2), dtype=np.int64)
        dest = []
        for name, unit in [
            ("velocity", "mm/year"),
            ("count", "pairs"),
            ("residual_rms", "mm"),
            ("sum_days", "days"),
        ] + (
            [
                ("downweight_fraction", "fraction"),
                ("clipped_rms", "mm"),
                ("outlier_count", "pairs"),
                ("outlier_fraction", "fraction"),
                ("final_count", "pairs"),
                ("inlier_rms", "mm"),
            ]
            if a.method.startswith("robust_")
            else []
        ):
            profile = dict(
                driver="GTiff",
                width=d.width,
                height=d.height,
                transform=d.transform,
                crs=d.crs,
                count=1,
                compress="deflate",
                tiled=True,
                blockxsize=256,
                blockysize=256,
                dtype="uint32" if name in ("count", "sum_days") else "float32",
                nodata=0 if name in ("count", "sum_days") else np.nan,
            )
            dst = ctx.enter_context(rio.open(out / (name + ".tif"), "w", **profile))
            dst.update_tags(
                units=unit, method=a.method, reference=ref, min_pairs=minimum
            )
            dest.append(dst)
        days = [p[1] for p in pairs]
        for j in range(0, d.height, 256):
            for i in range(0, d.width, 512):
                w = Window(i, j, min(512, d.width - i), min(256, d.height - j))
                z = np.stack([read(s, w) - b for s, b in zip(src, off)])
                for dst, x in zip(dest, solve(cfg, z, days, minimum, a.method, stats)):
                    dst.write(
                        np.rint(x) if dst.dtypes[0] == "uint32" else x, 1, window=w
                    )
            print(j + int(w.height), "/", d.height, flush=True)
    if a.method.startswith("robust_"):
        with (out / "pair_quality.csv").open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["pair", "tested", "rejected", "fraction"])
            for (name, _, _), (total, bad) in zip(pairs, stats):
                writer.writerow([name, total, bad, bad / total if total else ""])
    preview(cfg, out, pairs, minimum, ref, k, a.method)


def render_maps(cfg, out, destination=None):
    """Redraw fixed-scale maps from existing GeoTIFFs, without fitting again."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator, ScalarFormatter

    out = Path(out)
    destination = Path(destination) if destination is not None else out
    destination.mkdir(parents=True, exist_ok=True)
    for name, filename, title, units in (
        ("velocity", "preview.png", "LOS velocity", "mm/yr"),
        ("residual_rms", "rmse.png", "LOS displacement RMSE", "mm"),
    ):
        if name == "residual_rms" and not (out / "residual_rms.tif").is_file():
            continue
        with rio.open(out / (name + ".tif")) as src:
            data = src.read(1, masked=True)
            west, south, east, north = src.bounds
            geographic = src.crs.is_geographic
        hi = cfg.velocity_limit if name == "velocity" else cfg.rmse_limit
        signed = name == "velocity"
        lo = -hi if signed else 0.0
        aspect = (
            1.0 / max(0.01, math.cos(math.radians((north + south) / 2)))
            if geographic
            else 1.0
        )
        ratio = aspect * (north - south) / (east - west)
        width = max(5.8, min(11.0, 8.0 / ratio + 1.7))
        height = max(4.5, min(10.0, (width - 1.7) * ratio + 1.3))
        fig, ax = plt.subplots(figsize=(width, height), layout="constrained")
        try:
            cmap = plt.get_cmap(cfg.velocity_cmap if signed else cfg.rmse_cmap).copy()
            cmap.set_bad("#edf0f3")
            im = ax.imshow(
                np.ma.masked_invalid(data),
                extent=(west, east, south, north),
                aspect=aspect,
                origin="upper",
                interpolation="nearest",
                cmap=cmap,
                vmin=lo,
                vmax=hi,
            )
            ax.set_title(title, fontsize=14, pad=11, color="#183449")
            ax.set_xlabel("Longitude (°)" if geographic else "Easting")
            ax.set_ylabel("Latitude (°)" if geographic else "Northing")
            for axis, nb in [(ax.xaxis, 4), (ax.yaxis, 6)]:
                axis.set_major_locator(MaxNLocator(nbins=nb))
                axis.set_major_formatter(ScalarFormatter(useOffset=False))
            ax.tick_params(labelsize=9)
            bar = fig.colorbar(
                im,
                ax=ax,
                pad=0.035,
                fraction=0.065,
                aspect=28,
                ticks=np.linspace(lo, hi, 9),
                extend="both" if signed else "max",
            )
            bar.set_label(units)
            bar.ax.tick_params(labelsize=9)
            fig.savefig(
                destination / filename,
                dpi=cfg.dpi,
                bbox_inches="tight",
                pad_inches=0.14,
            )
        finally:
            plt.close(fig)
        del data, im


def preview(cfg, out, pairs, minimum, ref, k, method):
    stats = []
    for name, label in [
        ("velocity", "LOS velocity (mm/year)"),
        ("count", "Valid pairs"),
        ("residual_rms", "Residual RMS (mm)"),
    ]:
        with rio.open(out / (name + ".tif")) as s:
            x = read(s, None)
        vals = x[np.isfinite(x)]
        if not vals.size:
            raise ValueError("No valid output: " + name)
        q = np.percentile(vals, [2, 50, 98])
        stats.append(f"{label} | {vals.size} | {q[0]:.3f} | {q[1]:.3f} | {q[2]:.3f}")
    del vals, x
    if cfg.plot:
        render_maps(cfg, out)
    summary = (
        f"""# TERESA LOS stacking

Method {method}, {len(pairs)} pairs, minimum {minimum} pairs per pixel.
Reference {ref}, {k} reference samples. Relative LOS, positive sign follows TERESA.
Sum of all pair durations {sum(p[1] for p in pairs)} days including overlaps.

Product | Valid pixels | P02 | Median | P98
---|---:|---:|---:|---:
"""
        + "\n".join(stats)
        + "\n\n![LOS velocity](preview.png)\n\n[LOS displacement RMSE (mm)](rmse.png)\n"
    )
    if not cfg.plot:
        summary = summary.split("![LOS velocity]")[0]
    (out / "summary.md").write_text(summary)
    print(summary)
