"""SHERLOCK run helpers: optional per-cell dose channel, set-composition model, and the trainer wrapper that keeps the best validation epoch.
Module settings BETA (KL weight scale) and VAL_EVERY (validation interval) are set by scripts/03_sherlock.py before training."""
import sys, copy, inspect, textwrap
import numpy as np, torch, pyro
from sherlock.tools._models import VAE
from sherlock.tools._trainers import VAETrainer
from sherlock.tools._datasets import PerturbMatchingDataset, _PerturbCollateFn
from sherlock._configs import get_config

BETA = 1.0; VAL_EVERY = 10
# ---------- optional dose channel (side channel from collate to the model; the label tensor is untouched)
class DoseState: dose = None; used = 0; fallback = 0
class DoseVAE(VAE):
    def _parent_scales_from_rho(self, rho_a, rho_b):
        d = DoseState.dose
        if self.training and d is not None and d.shape[0] == rho_a.shape[0]:
            DoseState.used += 1; return d[:, 0:1].to(rho_a), d[:, 1:2].to(rho_a)
        DoseState.fallback += 1
        ones = rho_a.new_ones((*rho_a.shape[:-1], 1)); return ones, ones          # evaluation: the label's typical dose (c = 1, additive default)
class DoseCollate(_PerturbCollateFn):
    def __call__(self, batch):
        DoseState.dose = torch.from_numpy(np.stack([np.asarray(b[0])[-2:] for b in batch]).astype(np.float32))
        return super().__call__([(np.asarray(b[0])[:-2], b[1], b[2]) for b in batch])
class DoseDataset(PerturbMatchingDataset):
    def __init__(self, anndata, seed=None, combinatorial=False):
        super().__init__(anndata, seed=seed, combinatorial=combinatorial)
        m = (anndata.obs[get_config("pert_key")] != get_config("ntc_label")).values; self.dose = np.asarray(anndata.obsm["dose_ab"], dtype=np.float32)[m]
    def __getitem__(self, idx):
        x, p, c = super().__getitem__(idx); return np.concatenate([np.asarray(x, dtype=np.float32).ravel(), self.dose[idx]]), p, c
    def get_collate_fn(self): return DoseCollate(self.X_ntc)

# ---------- set-composition model: every present neighbor type enters with its own dose, a pairwise interaction over all present pairs, no triples.
# The shift block of VAE.model() is patched at the source level (the installed library is not modified); the guide does not use the shift.
class SetState: C = None; used = 0
def _build_set_model():
    src = textwrap.dedent(inspect.getsource(VAE.model))
    block = (
        "    if SetState.C is not None and self.training and SetState.C.shape[0] == n:\n"
        "        Cm = SetState.C.to(device); Kp = Cm.shape[1]\n"
        "        lin_shift_p = Cm @ (A * W)\n"
        "        if self.synergy:\n"
        "            I_, J_ = torch.triu_indices(Kp, Kp, 1, device=device)\n"
        "            S_pairs = self._synergy_shift_from_rho(rho_single[I_], rho_single[J_])\n"
        "            pres = (Cm > 0).to(Cm.dtype)\n"
        "            syn_shift_p = (pres[:, I_] * pres[:, J_]) @ S_pairs\n"
        "            lin_shift_p = lin_shift_p + syn_shift_p\n"
        "            if self.synergy_l2_lambda > 0.0:\n"
        "                pyro.factor('synergy_l2', -self.synergy_l2_lambda * syn_shift_p.pow(2).sum())\n"
        "            pyro.deterministic('syn_shift', syn_shift_p)\n"
        "        SetState.used += 1\n"
        "    elif p.ndim > 1:  # combinatorial")
    key = "    if p.ndim > 1:  # combinatorial"; assert key in src
    src = src.replace(key, block, 1).replace("self.__decode", "self._VAE__decode").replace("self.__poe", "self._VAE__poe")
    ns = dict(vars(sys.modules[VAE.__module__])); ns["SetState"] = SetState; exec(compile(src, "<setvae>", "exec"), ns); return ns["model"]
class SetVAE(VAE):
    def _parent_scales_from_rho(self, rho_a, rho_b):
        ones = rho_a.new_ones((*rho_a.shape[:-1], 1)); return ones, ones
class SetCollate(_PerturbCollateFn):
    def __init__(self, X_ntc, K): super().__init__(X_ntc); self.K = K
    def __call__(self, batch):
        SetState.C = torch.from_numpy(np.stack([np.asarray(b[0])[-self.K:] for b in batch]).astype(np.float32))
        return super().__call__([(np.asarray(b[0])[:-self.K], b[1], b[2]) for b in batch])
class SetDataset(PerturbMatchingDataset):
    def __init__(self, anndata, seed=None, combinatorial=False):
        super().__init__(anndata, seed=seed, combinatorial=combinatorial)
        m = (anndata.obs[get_config("pert_key")] != get_config("ntc_label")).values; self.setC = np.asarray(anndata.obsm["set_c"], dtype=np.float32)[m]; self.K = self.setC.shape[1]
    def __getitem__(self, idx):
        x, p, c = super().__getitem__(idx); return np.concatenate([np.asarray(x, dtype=np.float32).ravel(), self.setC[idx]]), p, c
    def get_collate_fn(self): return SetCollate(self.X_ntc, self.K)

# ---------- trainer wrapper: snapshot the best validation epoch; KL weight scale
BEST = dict(r=-np.inf, epoch=None, vae=None, ps=None); HIST = []
class TrainerBest(VAETrainer):
    def __init__(self, *a, **k):
        super().__init__(*a, **k); orig = self.vae.predict_counterfactual_effects; calls = {"n": 0}
        def wrapped(*aa, **kk):
            out = orig(*aa, **kk); calls["n"] += 1; r = out.get("corr"); ep = calls["n"] * VAL_EVERY; r = float(r) if r is not None else float("nan"); HIST.append((ep, r))
            if r == r and r > BEST["r"]:
                snap = copy.deepcopy(self.vae); snap.__dict__.pop("predict_counterfactual_effects", None)      # the copy must not call the wrapper (it would evaluate the original model)
                BEST.update(r=r, epoch=ep, vae=snap, ps=copy.deepcopy(pyro.get_param_store().get_state()))
            return out
        self.vae.predict_counterfactual_effects = wrapped
    def _kl_weight(self, epoch): return BETA * min(1.0, epoch / self.n_epochs_kl_warmup)
