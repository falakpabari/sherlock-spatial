"""Breadth suite, direction A (niche from cell; 4480 pipeline, DM head, R2 over the Spearman-Brown reliability of the composition target), preregistered in docs/PREREGISTRATION_BREADTH.md.
Adapter around the niche-project 4480 code (private repo, NOT modified; clone it and point NICHE_DIR at the clone): niche.evaluate.build_section / holdout_block / r2, niche.model.train_dm / predict_dm / stats / zs / n_val,
niche.context.rings (used only to check the spatialkit ring code against it), niche.graph.adjacency. The sparse survey is spatialkit/sparse_survey.py (vendored from origin/spatialkit-unify).
Steps (each writes results/breadth/<dataset>/raw/<step>.csv and is skipped when the file exists):
  within    5 block repeats per section, DM head (identical to the within_dm of niche-project notebooks/10_cortex_neurons.ipynb), unit = donor (mean of section means of repeat means)
  loso      leave-one-donor-out: train on every other donor (all focal cells with N >= 1), score the held-out donor's sections on the same 5 held-out block tiles as within (as niche.evaluate.run_loso)
  oracle    same with the true composition of the annulus (50-100 um minus 1- and 2-hop neighbours) and the 100-200 um ring of ALL labelled cells appended (run_loso(use_ctx=True))
  survey    same with rings from a random 10, 3, 1 percent of the typed cells (5 draws = one per repeat; train and test units independent draws) and the 100 percent reference
  placebo   within-sample refit with the neighbour-composition rows (C, N, Y) shuffled across the focal cells of the same section (features, folds, ceiling unchanged); shuffles 0..99
MELANOMA (simvi_melanoma: focal macrophage; simvi_melanoma_tcd8: T CD8, secondary; written to simvi_melanoma/tcd8): section = (patient, TMA core), unit = patient, only patients with >= 100 focal cells are scored (others still train in LOSO);
LOSO is scored twice, on all focal cells of the held unit (scoring = all, the preregistration text, PRIMARY) and on the 5 held tiles (scoring = tiles, as cortex); a repeat with an empty fit set (n_train <= n_val) or a ceiling <= 0 is NaN.
NSCLC (cosmx_nsclc): section = slide, unit = patient, focal = the fine type of results/breadth/cosmx_nsclc/focal_choice.json; scored like melanoma (LOSO on all cells primary and on the 5 tiles). Extra steps run first and alone:
build (sections cached in $NSCLC_CACHE/S.pkl) and ctx (ring features cached in $NSCLC_CACHE/ctx.pkl), so that each later step runs in its own process with one fork pool. NSCLC_DATA = compact per-slide folders.
NSCLC myeloid second reading (POST HOC, preregistration amendment, fourth entry): cosmx_nsclc_myeloid, focal = the six myeloid labels of results/breadth/cosmx_nsclc/myeloid/focal_choice.json, written to cosmx_nsclc/myeloid; use its own NSCLC_CACHE.
GBM (gbm; 4480 Xenium, 4 patients, one section each; analysed before the preregistration, not independent): scripts/breadth_gbm_data.py (GBM_PATIENTS), focal = results/breadth/gbm/focal_choice.json (major in {myeloid, microglia}); scored like NSCLC; cache in $NSCLC_CACHE (set it to a GBM folder).
Usage: NICHE_DIR=... python3 scripts/breadth_a.py {seaad,zenodo,simvi_melanoma,simvi_melanoma_tcd8,cosmx_nsclc,cosmx_nsclc_myeloid,gbm} STEP[,STEP...] [--workers 7] [--shuffles 100]"""
import os, sys, time, argparse, warnings, contextlib, io, resource, pickle
from pathlib import Path
os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('MKL_NUM_THREADS','1'); os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np, pandas as pd, scipy.sparse as sp
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE)); sys.path.insert(0, os.environ["NICHE_DIR"])
ap = argparse.ArgumentParser(); ap.add_argument("dataset"); ap.add_argument("steps"); ap.add_argument("--workers", type=int, default=7); ap.add_argument("--shuffles", type=int, default=100); ap.add_argument("--quick", action="store_true"); args = ap.parse_args()
DS = args.dataset; T0 = time.time(); NREP = 5; CAP = 100.0
MEL = DS.startswith("simvi_melanoma"); GBM = DS == "gbm"; NSCLC = DS.startswith("cosmx_nsclc") or GBM; ALLC = MEL or NSCLC;   # GBM takes every NSCLC code path (cache, pools, all-cells LOSO); only its loader differs
OUTDS = {"simvi_melanoma_tcd8": "simvi_melanoma/tcd8", "cosmx_nsclc_myeloid": "cosmx_nsclc/myeloid"}.get(DS, DS)
DATA = Path.home() / "Desktop/BMCS4480"; OUT = HERE / "results/breadth" / (OUTDS + ("_quick" if args.quick else "")) / "raw"; OUT.mkdir(parents=True, exist_ok=True)
def log(m): s = f"{time.strftime('%Y-%m-%d %H:%M:%S')} [{(time.time() - T0) / 60:.1f}min] {m}"; print(s, flush=True); open(OUT.parent / "progress.log", "a").write(s + "\n")
import torch
from niche.evaluate import build_section, r2
from niche.model import stats, zs, train_dm, predict_dm, n_val
torch.set_num_threads(1)   # niche.model sets 6 at import; one thread per worker, 7 workers, and no thread pool in the parent before fork
from niche.graph import adjacency, choose_cap
from niche.context import rings as niche_rings
from spatialkit.sparse_survey import ring_members, ring_fractions, select_labelled, labelled_per_disc

# ---------------------------------------------------------------- data
def load_seaad():
    import h5py
    F = DATA / "niche-project-wt/notebook_data/seaad/data/SEAAD_MTG_MERFISH.2024-12-11.h5ad"; f = h5py.File(F, "r")
    def col(k):
        g = f["obs"][k]
        if isinstance(g, h5py.Group): c = np.array([x.decode() for x in g["categories"][:]], dtype=object); i = g["codes"][:]; return np.where(i >= 0, c[np.maximum(i, 0)], "")
        return g[:]
    genes = [x.decode() for x in f["var"]["_index"][:]]; keep = np.array([i for i, g in enumerate(genes) if "blank" not in g.lower()]); donor, section, cls, subcls, supert = col("Donor ID"), col("Section"), col("Class"), col("Subclass"), col("Supertype"); xy = f["obsm"]["X_spatial_raw"][:].astype(np.float64)
    NAMES = {"Astrocyte": "astrocyte", "Oligodendrocyte": "oligodendrocyte", "OPC": "OPC", "Endothelial": "endothelial", "VLMC": "VLMC", "Microglia-PVM": "microglia"}
    coarse = np.array([NAMES.get(s, "excitatory neuron" if "Glutamatergic" in c else "inhibitory neuron" if "GABAergic" in c else None) for s, c in zip(subcls, cls)], dtype=object); TYPES = sorted(set(t for t in coarse if t)); K = len(TYPES); code = np.array([TYPES.index(t) if t else -1 for t in coarse])
    focal_all = np.isin(coarse, ["excitatory neuron", "inhibitory neuron"]); USE = set(donor) if not args.quick else set(sorted(set(donor))[:3])
    X = np.zeros((len(donor), len(keep)), np.float32); n_log = 0   # same count recovery and log1p(CP10K) (natural log) as niche-project results/cortex_neurons/run.py
    for a in range(0, len(donor), 100000):
        B = f["X"][a:a + 100000][:, keep].astype(np.float64); bad = np.abs(B - np.round(B)).max(1) > 1e-3
        if bad.any():
            E_ = np.exp2(B[bad]) - 1; unit = np.where(E_ > 1e-9, E_, np.inf).min(1, keepdims=True); R = E_ / unit; ok = np.abs(R - np.round(R)).max(1) < 0.05; assert ok.mean() > 0.999; B[bad] = np.round(R); n_log += int(bad.sum())
        X[a:a + len(B)] = np.log1p(B / np.maximum(B.sum(1, keepdims=True), 1) * 1e4)
    secs = sorted(set(section)); first = section == secs[0]; cap, gridtab, deg = choose_cap(xy[first]); log(f"choose_cap on first section: {cap} um; recovered logs {n_log}")
    assert cap == CAP; S = {}
    for i, s in enumerate(secs):
        m = np.where(section == s)[0]
        if donor[m][0] not in USE: continue
        foc = focal_all[m]
        if foc.sum() < 100: continue
        S[s] = build_section(s, xy[m], X[m], code[m], supert[m], foc, K, CAP, with_rings=False); S[s]["group"] = donor[m][0]; S[s]["xy"] = xy[m]; S[s]["code"] = code[m]; S[s]["focal_idx"] = np.where(foc)[0]
    return S, K, TYPES

def load_zenodo():
    import anndata as ad
    D = DATA / "sherlock-spatial-data/external/zenodo_16703438"; a = ad.read_h5ad(D / "processed_xenium_slides.h5ad", backed="r"); o = a.obs[["Donor", "Brain.Region", "metadata", "celltypes"]].copy().reset_index(drop=True); xy = np.asarray(a.obsm["spatial"], np.float64); del a
    Z = np.load(D / "prepared_neurons.npz", allow_pickle=True); rows = Z["row"]; Xn = Z["X"]; TYPES = list(Z["types"]); K = len(TYPES)
    MAP = {"Astrocytes": "astrocyte", "Oligodendrocytes": "oligodendrocyte", "OPC": "OPC", "Microglia": "microglia", "Endothelial": "vascular", "Pericytes": "vascular", "Vascular": "vascular"}   # as scripts/prepare_zenodo16703438.py
    def coarse_of(c): return MAP.get(c, "excitatory neuron" if c.startswith("Ex") else "inhibitory neuron" if c.startswith("In") else None)
    cls = o.celltypes.astype(str).values; coarse = np.array([coarse_of(c) for c in cls], dtype=object); code = np.array([TYPES.index(t) if t else -1 for t in coarse]); reg = o["Brain.Region"].astype(str).values; sec = o.metadata.astype(str).values; don = o.Donor.astype(str).values
    pos = np.full(len(o), -1); pos[rows] = np.arange(len(rows)); S = {}; USE = set(don) if not args.quick else set(sorted(set(don))[:3])
    for s in sorted(set(sec)):
        m = np.where(sec == s)[0]
        if reg[m[0]] not in ("BA9", "BA17") or don[m[0]] not in USE: continue
        foc = np.isin(code[m], [TYPES.index("excitatory neuron"), TYPES.index("inhibitory neuron")])
        if foc.sum() < 100: continue
        Xf = np.zeros((len(m), Xn.shape[1]), np.float32); sel = pos[m] >= 0; Xf[sel] = Xn[pos[m][sel]]   # expression exists for focal cells with >= 1 labelled neighbour (the only cells ever trained or scored)
        S[s] = build_section(s, xy[m], Xf, code[m], cls[m], foc, K, CAP, with_rings=False); S[s]["group"] = don[m[0]]; S[s]["xy"] = xy[m]; S[s]["code"] = code[m]; S[s]["focal_idx"] = np.where(foc)[0]; S[s]["region"] = reg[m[0]]; del Xf
    return S, K, TYPES

def load_melanoma():
    from niche.ceiling import split_half_ceiling
    from breadth_melanoma_data import load
    d = load(DATA); K = len(d["types"]); xy, X, code, cls, pat, sec = d["xy"], d["X"], d["code"], d["celltype"], d["patient"], d["section"]
    focal_labels = ["macrophage"] if DS == "simvi_melanoma" else ["T CD8 memory", "T CD8 naive"]; focal_all = np.isin(cls, focal_labels); S = {}
    for s in sorted(set(sec)):
        m = np.where(sec == s)[0]; foc = focal_all[m]
        if foc.sum() == 0: continue
        S[s] = build_section(s, xy[m], X[m], code[m], cls[m], foc, K, CAP, with_rings=False); S[s]["group"] = pat[m][0]; S[s]["xy"] = xy[m]; S[s]["code"] = code[m]; S[s]["focal_idx"] = np.where(foc)[0]
        A, _ = adjacency(xy[m], CAP); S[s]["ceil_all"] = split_half_ceiling(A, code[m], S[s]["focal_idx"], K, np.ones((int(foc.sum()), 1), bool))[0]
    return S, K, d["types"]

def load_nsclc():
    import json
    from niche.ceiling import split_half_ceiling
    from breadth_nsclc_data import load
    if GBM: from breadth_gbm_data import load
    d = load(); K = len(d["types"]); xy, X, code, cls, pat, sec = d["xy"], d["X"], d["code"], d["celltype"], d["patient"], d["section"]
    focal_all = np.isin(cls, json.load(open(HERE / "results/breadth" / OUTDS / "focal_choice.json"))["he_labels" if not GBM else "major_labels"]); S = {}
    for s in sorted(set(sec)):
        m = np.where(sec == s)[0]; foc = focal_all[m]
        if foc.sum() == 0: continue
        S[s] = build_section(s, xy[m], X[m], code[m], cls[m], foc, K, CAP, with_rings=False); S[s]["group"] = pat[m][0]; S[s]["xy"] = xy[m]; S[s]["code"] = code[m]; S[s]["focal_idx"] = np.where(foc)[0]
        A, _ = adjacency(xy[m], CAP); S[s]["ceil_all"] = split_half_ceiling(A, code[m], S[s]["focal_idx"], K, np.ones((int(foc.sum()), 1), bool))[0]
        log(f"built {s}: cells {len(m)}, focal {int(foc.sum())}, choose_cap would give {choose_cap(xy[m])[0]} um (fixed {CAP})")
    return S, K, d["types"]

CACHE = Path(os.environ.get("NSCLC_CACHE", str(OUT / "cache")))
def cached_nsclc():
    f = CACHE / "S.pkl"
    if f.exists(): return pickle.load(open(f, "rb"))
    r = load_nsclc(); CACHE.mkdir(parents=True, exist_ok=True); pickle.dump(r, open(f, "wb"), protocol=4); return r

t_ = time.time(); S, K, TYPES = {"seaad": load_seaad, "zenodo": load_zenodo, "simvi_melanoma": load_melanoma, "simvi_melanoma_tcd8": load_melanoma, "cosmx_nsclc": cached_nsclc, "cosmx_nsclc_myeloid": cached_nsclc, "gbm": cached_nsclc}[DS](); names = sorted(S, key=lambda s: -S[s]["n_focal"]); GROUPS = sorted(set(S[s]["group"] for s in S)); grp = {s: S[s]["group"] for s in S}
if ALLC:
    nfoc = pd.Series({s: S[s]["n_focal"] for s in S}).groupby(pd.Series(grp)).sum(); GROUPS = sorted(nfoc.index[nfoc >= 100]); names = [s for s in names if grp[s] in GROUPS]; log(f"units with >= 100 focal cells: {len(GROUPS)} {GROUPS}")
def frac(r, c): return float(r / c) if c > 0 else float("nan")   # a ceiling <= 0 (or undefined) gives no score
log(f"{DS}: {len(S)} sections, {len(GROUPS)} donors, focal cells {sum(S[s]['n_focal'] for s in S)}, K={K} {TYPES}, load {(time.time() - t_) / 60:.1f}min")
pd.DataFrame([dict(section=s, donor=grp[s], cells=S[s]["n_cells"], focal=S[s]["n_focal"], focal_with_labelled_neighbor=int((S[s]["N"] >= 1).sum()), cap_um=CAP, mean_labelled_neighbors=S[s]["mean_labelled_neighbors"], ceiling_mean=float(np.mean(S[s]["ceil"])), **(dict(ceiling_all=S[s]["ceil_all"], scored_unit=grp[s] in GROUPS) if ALLC else {})) for s in sorted(S)]).to_csv(OUT.parent / "sections.csv", index=False)

# ---------------------------------------------------------------- survey / oracle context features (spatialkit)
RATES = [0.10, 0.03, 0.01]; DRAWS = [(1.0, 0)] + [(r, k) for r in RATES for k in range(NREP)]; DI = {d: i for i, d in enumerate(DRAWS)}
SIDX = {s: i for i, s in enumerate(sorted(S))}
def ctx_task(s):
    d = S[s]; A, _ = adjacency(d["xy"], CAP); mem = ring_members(d["xy"], d["focal_idx"], A, 50.0, 100.0, 200.0, 2); out = np.zeros((len(DRAWS), d["n_focal"], 2 * K), np.float32); disc = []
    for (r, k) in DRAWS:
        j = DI[(r, k)]
        mask = select_labelled(d["code"], r, 100000 * SIDX[s] + 1000 * int(round(r * 100)) + k); fa, na = ring_fractions(mem[0], d["code"], mask, K); fr, nr = ring_fractions(mem[1], d["code"], mask, K); out[j] = np.hstack([fa, fr])
        if k == 0: nd = labelled_per_disc(d["xy"], mask, 100.0, d["focal_idx"]); disc.append(dict(section=s, donor=d["group"], rate=r, labelled_cells_total=int(mask.sum()), n_focal=len(nd), labelled_per_100um_disc_median=float(np.median(nd)), labelled_per_100um_disc_mean=float(nd.mean()), annulus_labelled_mean=float(na.mean()), annulus_empty_share=float((na == 0).mean()), ring_labelled_mean=float(nr.mean()), ring_empty_share=float((nr == 0).mean())))
    return s, out, disc
def mp_pool(n): import multiprocessing as mpc; return mpc.get_context("fork").Pool(n, initializer=lambda: torch.set_num_threads(1))
CTX = None
def need_ctx():
    global CTX
    if CTX is not None: return
    if NSCLC and (CACHE / "ctx.pkl").exists():
        for s, v in pickle.load(open(CACHE / "ctx.pkl", "rb")).items(): S[s]["ctx_draws"] = v
        CTX = True; return
    t = time.time(); disc = []
    # ctx for every section: unscored melanoma units still train in LOSO
    every = sorted(S, key=lambda s: -S[s]['n_focal'])
    if MEL:   # small data, run in the parent: a second fork pool in the same process deadlocked here
        for s, out, dd in map(ctx_task, every): S[s]["ctx_draws"] = out; disc += dd
    else:
        with mp_pool(args.workers) as P:
            for s, out, dd in P.imap_unordered(ctx_task, every): S[s]["ctx_draws"] = out; disc += dd
    pd.DataFrame(disc).to_csv(OUT / "survey_disc_counts.csv", index=False); CTX = True; log(f"context features built for {len(S)} sections, {len(DRAWS)} draws ({(time.time() - t) / 60:.1f}min)")
    s0 = min(S, key=lambda s: S[s]["n_focal"]); d = S[s0]; A, _ = adjacency(d["xy"], CAP); ann, rg = niche_rings(d["xy"], A, d["code"], d["focal_idx"], K); chk = np.abs(np.hstack([ann, rg]) - d["ctx_draws"][0]).max()
    log(f"check: spatialkit rate-1.0 rings vs niche.context.rings on {s0}: max abs diff {chk:.2e}"); assert chk < 1e-5
    if NSCLC: CACHE.mkdir(parents=True, exist_ok=True); pickle.dump({s: S[s]["ctx_draws"] for s in S}, open(CACHE / "ctx.pkl", "wb"), protocol=4)

# ---------------------------------------------------------------- fits
def quiet(): return contextlib.redirect_stdout(io.StringIO())
def within_dm(d, shuffle=None, si=0):
    C, N, Y = d["C"], d["N"], d["Y"]
    if shuffle is not None: p = np.random.default_rng([shuffle, si]).permutation(len(N)); C, N, Y = C[p], N[p], Y[p]
    rows = []
    for rep in range(NREP):
        te = np.where(d["hold"][:, rep] & (N >= 1))[0]; tr = np.where(~d["hold"][:, rep] & (N >= 1))[0]; o = np.random.default_rng(1000 + rep).permutation(tr); nv = n_val(len(tr)); val, fit = o[:nv], o[nv:]
        if ALLC and (len(tr) <= nv or len(te) < 2):   # empty fit set under the committed n_val rule
            rows.append(dict(section=d["name"], donor=d["group"], repeat=rep, n_test=len(te), n_train=len(tr), r2=np.nan, ceiling=float(d["ceil"][rep]), fraction=np.nan)); continue
        mu, sd = stats(d["X"][tr]); Zt = torch.tensor(zs(d["X"], mu, sd)); net = train_dm(Zt, torch.tensor(C), torch.tensor(N), fit, val, rep); p_ = predict_dm(net, zs(d["X"][te], mu, sd)); rr = float(r2(Y[te], p_))
        rows.append(dict(section=d["name"], donor=d["group"], repeat=rep, n_test=len(te), n_train=len(tr), r2=rr, ceiling=float(d["ceil"][rep]), fraction=frac(rr, float(d["ceil"][rep])) if ALLC else rr / float(d["ceil"][rep])))
    return rows
def feat(s, mode, rep):
    X = S[s]["X"]
    if mode == "none": return X
    j = DI[(1.0, 0)] if mode in ("oracle", 1.0) else DI[(mode, rep)]
    return np.hstack([X, S[s]["ctx_draws"][j]]).astype(np.float32)
def loso_task(a):
    g, mode = a; others = [s for s in S if grp[s] != g]; rows = []
    for rep in range(NREP):
        Fs = {s: feat(s, mode, rep) for s in others}; Xo = np.vstack([Fs[s][S[s]["N"] >= 1] for s in others]); Co = np.vstack([S[s]["C"][S[s]["N"] >= 1] for s in others]); No = np.concatenate([S[s]["N"][S[s]["N"] >= 1] for s in others]); del Fs
        o = np.random.default_rng(1000 * rep + 7).permutation(len(Xo)); nv = n_val(len(Xo)); val, fit = o[:nv], o[nv:]; mu, sd = stats(Xo[fit]); Zt = torch.from_numpy(zs(Xo, mu, sd)); ntrain = len(Xo); del Xo; net = train_dm(Zt, torch.tensor(Co), torch.tensor(No), fit, val, rep); del Zt
        for s in [x for x in S if grp[x] == g]:
            d = S[s]; te = np.where(d["hold"][:, rep] & (d["N"] >= 1))[0]
            if not ALLC or len(te) >= 2: p_ = predict_dm(net, zs(feat(s, mode, rep)[te], mu, sd)); rr = float(r2(d["Y"][te], p_))
            if not ALLC: rows.append(dict(section=s, donor=g, mode=str(mode), repeat=rep, n_test=len(te), n_train=ntrain, r2=rr, ceiling=float(d["ceil"][rep]), fraction=rr / float(d["ceil"][rep]))); continue
            ta = np.where(d["N"] >= 1)[0]
            for scoring, idx, ce in (("tiles", te, float(d["ceil"][rep])), ("all", ta, float(d["ceil_all"]))):
                rr = float(r2(d["Y"][idx], predict_dm(net, zs(feat(s, mode, rep)[idx], mu, sd)))) if len(idx) >= 2 else np.nan
                rows.append(dict(section=s, donor=g, mode=str(mode), repeat=rep, scoring=scoring, n_test=len(idx), n_train=ntrain, r2=rr, ceiling=ce, fraction=frac(rr, ce)))
    return rows
def within_task(a):
    s, shuffle = a
    with quiet(): return [dict(r, shuffle=-1 if shuffle is None else shuffle) for r in within_dm(S[s], shuffle, SIDX[s])]
def lg(msg): log(msg)

def run_step(step):
    if step == "build": log("build: sections cached"); return
    if step == "ctx": need_ctx(); return
    f = OUT / f"{step}.csv"
    if f.exists() or Path(str(f) + ".gz").exists(): log(f"{step}: exists, skipped"); return
    t = time.time(); rows = []
    if step == "within":
        with mp_pool(args.workers) as P:
            for k, r in enumerate(P.imap_unordered(within_task, [(s, None) for s in names])): rows += r
    elif step in ("loso", "oracle"):
        need_ctx() if step == "oracle" else None
        with mp_pool(min(args.workers, 5 if NSCLC else 3)) as P:
            for k, r in enumerate(P.imap_unordered(loso_task, [(g, "none" if step == "loso" else "oracle") for g in GROUPS])): rows += r; log(f"{step}: {k + 1}/{len(GROUPS)} donors")
    elif step.startswith("survey"):
        need_ctx(); rate = {"survey10": 0.10, "survey3": 0.03, "survey1": 0.01}[step]
        with mp_pool(min(args.workers, 5 if NSCLC else 3)) as P:
            for k, r in enumerate(P.imap_unordered(loso_task, [(g, rate) for g in GROUPS])): rows += r; log(f"{step}: {k + 1}/{len(GROUPS)} donors")
    elif step == "placebo":
        pf = OUT / "placebo_partial.csv"; done = set(pd.read_csv(pf).shuffle) if pf.exists() else set(); allr = [pd.read_csv(pf)] if pf.exists() else []
        todo = [k for k in range(args.shuffles) if k not in done]; log(f"placebo: {len(done)} shuffles done, {len(todo)} to go")
        with mp_pool(args.workers) as P:
            B_ = 10 if NSCLC else 5
            for blk in range(0, len(todo), B_):
                ks = todo[blk:blk + B_]; res = P.map(within_task, [(s, k) for k in ks for s in names], chunksize=1); allr.append(pd.DataFrame([r for rr in res for r in rr])); pd.concat(allr).to_csv(pf, index=False); log(f"placebo: shuffles {ks} done")
        pd.concat(allr).to_csv(f, index=False); log(f"{step} done in {(time.time() - t) / 60:.1f}min, peak RSS self {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.2f} GiB"); return
    pd.DataFrame(rows).to_csv(f, index=False); log(f"{step} done in {(time.time() - t) / 60:.1f}min; peak RSS self {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.2f} GiB, children {resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 2**30:.2f} GiB")
for st in args.steps.split(","): run_step(st)
log("DONE")
