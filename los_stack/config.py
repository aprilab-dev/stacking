"""Strict JSON configuration. All paths are relative to the parameter file."""

import json, math
from pathlib import Path
from types import SimpleNamespace as NS

FIELDS = {
    "paths": "input output existing_result los_file pair_list max_days",
    "alignment": "enabled max_pixels",
    "stacking": "enabled method min_pairs min_fraction",
    "reference": "enabled box exclude_boxes reference_samples min_reference ref_strides ref_radii_px ref_valid ref_speed ref_rms ref_half_speed max_ref_reject block min_points min_blocks local_trend neighbor_med neighbor_p85 support_valid support_fraction holdout_interval min_pair_blocks",
    "robust": "reject_outliers outlier_sigma min_clip_n huber_k min_scale iterations tol",
    "layover": "enabled dem geometry res incidence heading side",
    "visualization": "enabled velocity_limit velocity_cmap rmse_limit rmse_cmap dpi",
    "runtime": "threads cache_mb",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique(items):
    result = {}
    for k, v in items:
        require(k not in result, f"重复参数 {k}")
        result[k] = v
    return result


def number(v):
    return type(v) in (int, float) and math.isfinite(v)


def parse(filename):
    file = Path(filename).expanduser().resolve()
    conf = json.loads(file.read_text(encoding="utf-8-sig"), object_pairs_hook=unique)
    require(
        isinstance(conf, dict) and conf.keys() == FIELDS.keys(),
        f"请核对配置分组 {list(FIELDS)}",
    )
    for group, keys in FIELDS.items():
        sec = conf[group]
        require(isinstance(sec, dict), group)
        diff = set(keys.split()) ^ sec.keys()
        require(not diff, f"{group} 未识别或缺少参数 {diff}")
        for k in ["enabled", "reject_outliers"]:
            if k in sec:
                require(type(sec[k]) == bool, group + "." + k + " 需要 true 或 false")

    def path(value):
        require(isinstance(value, str) and value.strip(), "路径不能为空")
        return (file.parent / Path(value).expanduser()).resolve()

    def existing(value):
        v = path(value)
        require(v.is_file(), f"找不到文件 {v}")
        return str(v)

    paths = conf["paths"]
    root = path(paths["output"])
    enabled = conf["stacking"]["enabled"]
    vis = conf["visualization"]
    mask = conf["layover"]
    require(enabled or mask["enabled"] or vis["enabled"], "没有启用处理步骤")
    params = {
        k: v
        for g in (
            "runtime",
            "stacking",
            "reference",
            "robust",
            "visualization",
            "alignment",
        )
        for k, v in conf[g].items()
        if k != "enabled"
    }
    cfg = NS(**params)
    cfg.root = path(paths["input"] if enabled else paths["existing_result"])
    require(cfg.root.is_dir(), f"输入目录不存在 {cfg.root}")
    cfg.out = root / "stacking"
    cfg.output = root / "aligned" / "pairs"
    cfg.list = (
        Path(existing(paths["pair_list"]))
        if enabled and paths["pair_list"] is not None
        else None
    )
    cfg.max_days = paths["max_days"]
    cfg.los_file = paths["los_file"]
    require(
        isinstance(cfg.los_file, str)
        and Path(cfg.los_file).name
        and not Path(cfg.los_file).is_absolute()
        and ".." not in Path(cfg.los_file).parts,
        "los_file 必须为配对目录下的相对路径",
    )
    cfg.plot = vis["enabled"]
    cfg.no_ref = not conf["reference"]["enabled"]
    cfg.ref = cfg.box
    require(
        cfg.method in ["stack", "ls", "robust_stack", "robust_ls"],
        "stacking.method 无效",
    )
    for (
        k
    ) in "threads cache_mb max_pixels reference_samples min_reference block min_points min_blocks min_pair_blocks min_clip_n iterations dpi holdout_interval".split():
        v = getattr(cfg, k)
        require(type(v) == int and v > 0, k + " 必须是正整数")
    for k in ("min_pairs", "max_days"):
        v = getattr(cfg, k)
        require(v is None or type(v) == int and v > 0, k + " 应为正整数或 null")
    for (
        k
    ) in "velocity_limit rmse_limit ref_speed ref_rms ref_half_speed local_trend neighbor_med neighbor_p85 huber_k min_scale tol outlier_sigma".split():
        v = getattr(cfg, k)
        require(number(v) and v > 0, k + " 必须大于零")
    for k in "min_fraction ref_valid support_valid support_fraction".split():
        v = getattr(cfg, k)
        require(number(v) and 0 < v <= 1, k + " 应在 (0,1]")
    require(
        cfg.support_valid <= cfg.ref_valid
        and cfg.holdout_interval >= 2
        and cfg.min_points <= cfg.block**2,
        "请检查参考区覆盖率、留出间隔或区块大小",
    )
    require(
        cfg.outlier_sigma > cfg.huber_k
        and number(cfg.max_ref_reject)
        and 0 <= cfg.max_ref_reject < 1,
        "请检查异常值参数",
    )
    for v in (cfg.ref_strides, cfg.ref_radii_px):
        require(
            isinstance(v, list) and v and all(type(i) == int and i > 0 for i in v),
            "步长和半径必须为正整数列表",
        )
    require(isinstance(cfg.exclude_boxes, list), "exclude_boxes 应为列表")
    for box in cfg.exclude_boxes + ([] if cfg.ref is None else [cfg.ref]):
        require(
            isinstance(box, list)
            and len(box) == 4
            and all(number(i) for i in box)
            and -180 <= box[0] < box[2] <= 180
            and -90 <= box[1] < box[3] <= 90,
            "范围应为 [西,南,东,北]",
        )
    if cfg.plot:
        from matplotlib import colormaps

        require(
            cfg.velocity_cmap in colormaps and cfg.rmse_cmap in colormaps, "无效色带"
        )
    source = cfg.out if enabled else cfg.root
    if not enabled:
        require(
            (source / "velocity.tif").is_file(), "existing_result 目录缺少 velocity.tif"
        )
    lay = None
    if mask["enabled"]:
        lay = NS(
            velocity=str(source / "velocity.tif"),
            out=str(root / "layover"),
            dem=existing(mask["dem"]),
            res=None,
            side=None,
            heading=None,
            incidence=None,
        )
        if mask["geometry"] == "orbit":
            lay.res = existing(mask["res"])
            from .layover import orbit

            orbit(lay.res)
        else:
            require(mask["geometry"] == "manual", "geometry 应为 orbit 或 manual")
            lay.side, lay.heading = mask["side"], mask["heading"]
            require(
                lay.side in ("left", "right") and number(lay.heading),
                "手动模式须指定 left/right 及航向角",
            )
            inc = mask["incidence"]
            if number(inc):
                require(0 < inc < 90, "入射角应在 (0,90) 度")
                lay.incidence = inc
            else:
                lay.incidence = existing(inc)
    require(not root.exists(), f"为避免覆盖请使用新的输出路径 {root}")
    return conf, cfg, lay, root
