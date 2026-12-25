"""Run a LOS Stacking workflow from a single JSON .parms file."""

import argparse, json, os
from pathlib import Path
from los_stack.config import parse


def main(filename):
    conf, cfg, lay, root = parse(filename)
    os.environ["NUMBA_NUM_THREADS"] = str(cfg.threads)
    os.environ["OMP_NUM_THREADS"] = str(cfg.threads)
    import rasterio as rio
    from los_stack import stacking, align, layover

    build = conf["stacking"]["enabled"]
    if build:
        pairs = stacking.discover(cfg)
        if len(pairs) < (cfg.min_pairs or 2):
            raise ValueError("所选干涉对不足")
        print(f"已选 {len(pairs)} 对，输入 {cfg.root}", flush=True)
    if lay:
        with rio.open(lay.dem) as dem, rio.open(
            pairs[0][2] if build else lay.velocity
        ) as los:
            for ds in (dem, los):
                if (
                    ds.count != 1
                    or not ds.crs
                    or ds.crs.to_epsg() != 4326
                    or ds.transform.b
                    or ds.transform.d
                    or ds.transform.a <= 0
                    or ds.transform.e >= 0
                ):
                    raise ValueError("叠掩要求正北向 EPSG:4326 单波段影像 " + ds.name)
    root.mkdir(parents=True, exist_ok=False)
    # Store resolved paths so the snapshot can be copied and reused elsewhere.
    snapshot = conf["paths"]
    snapshot["input" if build else "existing_result"] = str(cfg.root)
    snapshot["output"] = str(root)
    if cfg.list:
        snapshot["pair_list"] = str(cfg.list)
    if lay:
        conf["layover"].update(
            {k: getattr(lay, k) for k in ("dem", "res", "incidence", "heading", "side")}
        )
    (root / "run.parms").write_text(
        json.dumps(conf, ensure_ascii=False, indent=4), encoding="utf8"
    )
    with rio.Env(GDAL_CACHEMAX=cfg.cache_mb * 1024**2):
        if build:
            if conf["alignment"]["enabled"]:
                print("[1] 网格对齐", flush=True)
                align.run(cfg)
                cfg.root = cfg.output
                cfg.list = None
            print("[2] Stacking", flush=True)
            stacking.run(cfg)
        elif cfg.plot:
            print("重绘已有成果", flush=True)
            stacking.render_maps(cfg, cfg.root, root / "maps")
        if lay:
            print("[3] 顶底倒置主动叠掩掩膜", flush=True)
            layover.run(lay, cfg)
    result = (
        Path(lay.out) / "velocity_masked.tif"
        if lay
        else (cfg.out if build else cfg.root) / "velocity.tif"
    )
    (root / "SUCCESS.txt").write_text(str(result) + "\n", encoding="utf8")
    print("完成，速率文件", result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "parms",
        nargs="?",
        type=Path,
        default=Path(__file__).resolve().parent / "templates/stacking.parms",
    )
    try:
        main(parser.parse_args().parms)
    except (ValueError, OSError, RuntimeError) as exc:
        parser.error(str(exc))
