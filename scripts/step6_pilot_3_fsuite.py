"""Step 6 pilot (crop of SNU21, 19,999 native cells, pilot, not comparable to the SNU21 tables).
Stage 3 (adapter, no edits to any existing script): (1) write three inputs in the exact format of spatial_input_myeloid.h5ad (same obs, var, obsm, uns; X replaced) for the SAME cells
(native myeloid cells of the crop with a one-to-one Baysor cell): native whole-cell, nucleus-only, Baysor-corrected counts. obs, neighbor fractions, labels, control flags are the native ones for all three
(only the measured expression changes). (2) run the unedited scripts/05_f_items.py --quick on each (SPATIAL_INPUT points at the new file) as the load test. (3) the pilot table: the same per-fold
computation as 05 (SNU21 only, lowfrac, ridge alpha 1.0, 5 block folds, seed 0, per-fold r / own ceiling, 30-cell floor, 20 halves) on the 63 and 285 gene sets, plus the shuffled-columns control
(pair columns row-shuffled among all cells, as in scripts/confirmatory_zenodo16703438.py) and net = gain - shuffled gain.
Usage: python scripts/step6_pilot_3_fsuite.py --input INPUT --mat-dir DIR --out-tables DIR"""
import argparse, subprocess, sys, os, time, json, shutil
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad
from sklearn.linear_model import Ridge
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from spatialkit.holdout import holdout_block
from sherlock_spatial.data import MYELOID_63, SPILLOVER_285, lcpm
from sherlock_spatial.models import design, effects, flat_r, cen, ceilings
ap = argparse.ArgumentParser(); ap.add_argument("--input"); ap.add_argument("--mat-dir"); ap.add_argument("--out-tables"); ap.add_argument("--skip-05", action="store_true"); a = ap.parse_args()
V = {"native_whole": "native_whole.npz", "native_nuclear": "native_nuclear.npz", "corrected": "corrected.npz"}
A0 = ad.read_h5ad(a.input); ids = pd.read_csv(f"{a.mat_dir}/paired_native_cell_ids.csv").cell_id.values
sec = A0[(A0.obs.section == "SNU21").values & A0.obs.cell_id.isin(ids).values]; sec = sec[pd.Index(sec.obs.cell_id).get_indexer(ids)].copy()
assert (sec.obs.cell_id.values == ids).all(); print("cells", sec.n_obs, flush=True)
paths = {}
for v, f in V.items():
    B = sec.copy(); B.X = sp.load_npz(f"{a.mat_dir}/{f}").astype(np.float32).tocsr(); B.uns = dict(B.uns); B.uns["description"] = "PILOT (19,999-cell crop of SNU21, not comparable to the SNU21 tables): " + v + " counts. " + str(B.uns["description"])
    paths[v] = f"{a.mat_dir}/input_{v}.h5ad"; B.write_h5ad(paths[v], compression="gzip")
res = {}
if not a.skip_05:
    for v, p in paths.items():
        od = Path(a.mat_dir) / f"f05_quick_{v}"; env = dict(os.environ, SPATIAL_INPUT=p); t0 = time.time()
        r = subprocess.run([sys.executable, str(HERE / "scripts/05_f_items.py"), "--quick", "--gene-sets", "all348,my63,non285", "--outdir", str(od)], capture_output=True, text=True, env=env, cwd=str(HERE))
        res[v] = dict(returncode=r.returncode, seconds=time.time() - t0, tail=r.stdout.strip().splitlines()[-12:] + r.stderr.strip().splitlines()[-5:])
        print(v, "05_f_items.py --quick exit", r.returncode, f"{time.time()-t0:.0f}s", flush=True)
        if r.returncode == 0: shutil.copy(od / "f_items_summary.csv", f"{a.out_tables}/f05_quick_{v}_summary.csv")
    json.dump(res, open(f"{a.out_tables}/f05_quick_loadtest.json", "w"), indent=1)
# ---- pilot table
g63 = pd.read_csv(MYELOID_63)["gene"].tolist(); g285 = pd.read_csv(SPILLOVER_285)["gene"].tolist(); NT = ("myeloid", "microglia"); MIN_HELD = 30
rows = []
for v, p in paths.items():
    A_all = ad.read_h5ad(p); genes = np.array(A_all.var_names); types = list(A_all.uns["neighbor_types"]); nm = [i for i, t in enumerate(types) if t not in NT]
    GS = {"my63": np.isin(genes, g63), "non285": np.isin(genes, g285)}
    keepmask = (A_all.obs["pert_lowfrac"] != "drop").values; A = A_all[keepmask]; lab = A.obs["pert_lowfrac"].astype(str).values
    Y = lcpm(A.X.toarray().astype(np.float64)); F = A.obsm["neighbor_fractions"][:, nm]; xy = A_all.obsm["spatial"]
    X = {d: design(F, d) for d in ("a_additive", "b_squares", "c_squares_pairs")}; Xc = X["c_squares_pairs"].copy(); NB = 2 * F.shape[1]
    Xc[:, NB:] = Xc[np.random.default_rng(7000).permutation(len(Xc))][:, NB:]; X["c_shuf"] = Xc
    for rep in range(5):
        held = holdout_block(xy, rep, grid=5, fraction=0.2, seed=0)[keepmask]; train = ~held
        labh = lab[held]; nh = pd.Series(labh).value_counts(); keep = [l for l in nh.index if l != "NTC" and nh[l] >= MIN_HELD]
        if "NTC" not in nh.index or len(keep) < 3: print("skip fold", v, rep, len(keep), flush=True); continue
        Yh = Y[held]; Eo = effects(Yh, labh, keep); cl = ceilings(Yh, labh, keep, np.random.default_rng(rep), GS, n=20)
        for dn, Xd in X.items():
            Ep = effects(Ridge(alpha=1.0).fit(Xd[train], Y[train]).predict(Xd[held]), labh, keep)
            for g, mk in GS.items():
                rc = flat_r(cen(Ep[:, mk]), cen(Eo[:, mk])); rows.append(dict(matrix=v, gene_set=g, design=dn, fold=rep, n_labels=len(keep), n_held=int(held.sum()), r_contrast=rc, ceiling_contrast=cl[g][0], frac_contrast=rc / cl[g][0]))
    print(v, "table done", flush=True)
R = pd.DataFrame(rows); R.to_csv(f"{a.out_tables}/pilot_folds.csv", index=False)
W = R.pivot_table(index=["matrix", "gene_set", "fold"], columns="design", values="frac_contrast").reset_index()
W["gain"] = W.c_squares_pairs - W.b_squares; W["shuffled_gain"] = W.c_shuf - W.b_squares; W["net"] = W.gain - W.shuffled_gain
T = W.groupby(["matrix", "gene_set"]).agg(n_folds=("fold", "count"), additive_fraction=("a_additive", "mean"), squares_fraction=("b_squares", "mean"), gain_after_squares=("gain", "mean"), gain_sd=("gain", "std"), folds_gain_positive=("gain", lambda x: int((x > 0).sum())),
                                           shuffled_gain=("shuffled_gain", "mean"), net=("net", "mean")).reset_index()
T.insert(0, "label", "pilot, 19,999-cell centred crop of SNU21, not comparable to the SNU21 tables"); T.to_csv(f"{a.out_tables}/pilot_table.csv", index=False); print(T.round(4).to_string())
