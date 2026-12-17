"""Build one AnnData per Xenium section: DATA/h5ad/<section>.h5ad.

Standalone version of the `prepare` step of the BMCS 4480 pipeline (github.com/falakpabari/niche-project), plus the
anatomical-feature (af) label of each cell, which the 4480 pipeline computes in its consensus-niche step.
Inputs (see config.yaml; DATA is $SPATIAL_DATA, default ./data): the extracted Xenium sections and the authors' per-cell label table
and anatomical-feature bin tables. Output obs columns: x_centroid, y_centroid, transcript_counts, cell_area, nucleus_area,
celltype, major, combine, annotated, section, patient, is_myeloid, af. layers['counts'] holds the raw counts.
Needs scanpy and pyyaml (pip install scanpy pyyaml)."""
import argparse, os, re, time
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent.parent
DATA = Path(os.environ.get("SPATIAL_DATA", HERE / "data"))


def load_bins(path):
    """Anatomical-feature bin table: one square bin per row (WKT polygon in 'geometry', label in 'Assigned_AF')."""
    d = pd.read_csv(path, usecols=lambda c: c in ("geometry", "Assigned_AF", "sample"))
    xy = np.array([[float(v) for v in re.findall(r"-?\d+\.?\d*", g)][:6] for g in d.geometry])
    d["xmin"] = xy[:, 0]; d["ymin"] = xy[:, 1]; d["xmax"] = xy[:, 2]; d["ymax"] = xy[:, 5]
    return d


def af_lookup(b, x, y):
    """Label of the bin containing each point (None if the point falls outside every bin)."""
    w = np.median(b.xmax - b.xmin)
    x0, y0 = b.xmin.min(), b.ymin.min()
    key = lambda i, j: i.astype(np.int64) * 1_000_003 + j.astype(np.int64)
    t = dict(zip(key(np.floor((b.xmin.values - x0) / w + 0.5), np.floor((b.ymin.values - y0) / w + 0.5)), b.Assigned_AF.values))
    return np.array([t.get(k, None) for k in key(np.floor((x - x0) / w), np.floor((y - y0) / w))], dtype=object)


def prepare(cfg, sections=None, force=False):
    """Write one AnnData per section from the Xenium files and the authors' labels."""
    import scanpy as sc
    P = cfg["paths"]; D = cfg["data"]
    lab = pd.read_csv(DATA / P["labels_csv"], low_memory=False)
    meta = lab.set_index("bc", drop=False)
    bins = {f: load_bins(DATA / P["af_dir"] / f) for f in set(cfg["af_files"].values())}
    outdir = DATA / P["out_h5ad"]; outdir.mkdir(parents=True, exist_ok=True)
    for sec in sections or list(D["sections"]):
        sp = D["sections"][sec]
        out = outdir / f"{sec}.h5ad"
        if out.exists() and not force:
            print("skip", out); continue
        t0 = time.time()
        d = DATA / P["xenium_extracted"] / sp["dir"]
        ad = sc.read_10x_h5(str(d / "cell_feature_matrix.h5"), gex_only=True)
        ad.var_names_make_unique()
        cells = pd.read_csv(d / "cells.csv.gz").set_index("cell_id").loc[ad.obs_names]
        ad.obs = cells[["x_centroid", "y_centroid", "transcript_counts", "cell_area", "nucleus_area"]].copy()
        ad.obsm["spatial"] = ad.obs[["x_centroid", "y_centroid"]].to_numpy(dtype=np.float64)
        L = lab[lab["sample"] == sp["sample"]].set_index("bc")[["celltype", "major", "combine"]]
        ad.obs = ad.obs.join(L)
        ad.obs["annotated"] = ad.obs_names.isin(L.index)
        for c_ in ["celltype", "major", "combine"]:
            ad.obs.loc[ad.obs["annotated"], c_] = ad.obs.loc[ad.obs["annotated"], c_].fillna(D["fill_missing_label"])
        n_all = ad.n_obs
        if D["keep_only_annotated"]:
            ad = ad[ad.obs["annotated"]].copy()
        if D["qc_filter"]:
            ad = ad[ad.obs["transcript_counts"] >= D["min_total_counts"]].copy()
        ad.obs["section"] = sec
        ad.obs["patient"] = sp["patient"]
        ad.obs["is_myeloid"] = ad.obs["major"].isin(D["myeloid_major"])
        # anatomical feature (af): bin of the authors' AF table that contains the cell centre (x1,x2,y1,y2 of the labels table)
        b = bins[cfg["af_files"][sp["patient"]]]
        if sp["patient"] in ("SNU18", "SNU25"):
            b = b[b["sample"] == ("SNU18" if sec == "S6" else sec)]
        mm = meta[meta["sample"] == sp["sample"]].loc[ad.obs_names]
        af = pd.Series(af_lookup(b, ((mm.x1 + mm.x2) / 2).values, ((mm.y1 + mm.y2) / 2).values), index=ad.obs_names)
        ad.obs["af"] = af.fillna("NA").astype(str)             # "NA": cell outside every bin
        ad.layers["counts"] = ad.X.copy()
        ad.write_h5ad(out, compression="gzip")
        print(sec, "cells", ad.n_obs, "of", n_all, "myeloid", int(ad.obs["is_myeloid"].sum()),
              "af coverage %.3f" % (ad.obs["af"] != "NA").mean(), "%.0fs" % (time.time() - t0), "->", out, flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=str(HERE / "config.yaml"))
    ap.add_argument("--sections", nargs="*", help="subset of sections (default: all in the config)")
    ap.add_argument("--force", action="store_true", help="overwrite existing h5ad files")
    a = ap.parse_args(argv)
    import yaml
    cfg = yaml.safe_load(open(a.config))
    prepare(cfg, a.sections, a.force)


if __name__ == "__main__":
    main()
