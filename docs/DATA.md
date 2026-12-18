# Data

## Sources
- Xenium glioblastoma sections, four patients, seven sections (SNU25: S1, S2, S5, S34; SNU18: S6; SNU21; SNU33): Zenodo records 17622242 (S1, S2, S5, S6, SNU21) and 18029149 (S34, SNU33), https://zenodo.org/records/17622242 and https://zenodo.org/records/18029149.
- The authors' per-cell annotations and anatomical-feature bin tables: Zenodo record 21929980, https://zenodo.org/records/21929980. The authors' gene-panel table is not redistributed; the 63 myeloid-state genes derived from it (annotation contains Mg, Mac, Monocyte, DC or Granulocyte) are in `results/myeloid_state_63_genes.csv`, the other 285 panel genes in `results/spillover_285_genes.csv`.
- Paths of the raw downloads are set in `config.yaml`, relative to the data folder (`data/` or `$SPATIAL_DATA`). `scripts/01_prepare_sections.py` writes one `h5ad` per section to `<data>/h5ad/`, `scripts/02_build_input.py` builds the processed input from them.
- SEA-AD human middle temporal gyrus MERFISH (Allen Institute): `SEAAD_MTG_MERFISH.2024-12-11.h5ad`, read by `scripts/08_seaad.py` through `$SEAAD_H5AD`.
- CellChatDB.human (CellChat commit 75253cd): exported to `interaction.csv` and `complex.csv`, read by `scripts/07_interaction_genes.py --cellchat-dir`; see `results/lr_pairs.txt`.
- Nuclear counts for SNU21 (`snu21_myeloid_counts.npz`, with the matching `xenium_meta.csv` and `genes.txt`) come from the companion project (BMCS 4480, https://github.com/falakpabari/niche-project); they are read by `scripts/06_nuclear.py`.

## Processed input
`spatial_input_myeloid.h5ad` (about 164 MB, not committed) holds 163,469 myeloid and microglia cells from the seven sections, 348 genes, raw counts in `X`, the nine non-myeloid neighbor-type fractions in `obsm["neighbor_fractions"]`, the pair labels and both control definitions (`pert_lowfrac`, `pert_avgcomp`), and the five block holdouts of SNU21. It is in the Google Drive folder https://drive.google.com/drive/folders/1XFnpMBX4DxBtcOkvrn2cuBPlassibjos?usp=sharing (the folder has a README.txt listing each file). Download it and point the scripts at it:
```
export SPATIAL_INPUT=/path/to/spatial_input_myeloid.h5ad      # or place it at data/spatial_input_myeloid.h5ad
```
The scripts exit with a message if it is missing. `results/input_build_summary.json` has the cell counts per patient, the supported labels and the control counts.

## SHERLOCK input format (azizilab-sherlock 0.1.0)

Written from the package source (`slk.pp.slk_prepare_data`, `slk.pp.treat_effect`, `slk.tl.run`, `eval`, `predict_counterfactual_effects`) and from running the Norman et al. combinatorial tutorial end to end; the Norman column below is that tutorial.

### What the model needs in the AnnData
| item | what it is | Norman example | our spatial input |
|---|---|---|---|
| `.X` | raw (integer) counts, cells x genes, sparse is fine | 111,255 x 19,018 (3,270 genes after the mean > 0.5 UMI filter) | 163,469 myeloid cells x 348 panel genes |
| `obs[pert_key]` | one label per cell. Control cells carry the control label; a single perturbation is one name; a combination is written `A+B` | `pert`: `NTC`, `AHR`, `AHR+FEV`, ... (105 singles, 131 pairs) | `pert_lowfrac` / `pert_avgcomp`: `NTC` for control cells, `neoplastic+oligodendrocyte`, `fibroblast`, ... (neighbor cell types) |
| `slk.pp.slk_prepare_data(adata, pert_key, ntc_label)` | copies the label column to `obs['pert']` (config key `pert_key`), relabels controls as `NTC` (config `ntc_label`), and adds `obs['treatment']` = the untreated label unless `treatment_key` is given (conditions). It raises if `pert` or `treatment` already exist, unless `force=True` | done by the loader | called on the SNU21 subset (`scripts/03_sherlock.py`) |
| `slk.pp.treat_effect(adata, label_col, control_label, method="perturbseq", key="treat_effect")` | stores `adata.uns["treat_effect"]`, an AnnData with obs = perturbation labels, var = genes, X = mean over cells of log2(CP10K + 1) in that label minus the same in control cells. Training uses it for validation (the "ATE" in the progress bar) | 236 x 3,270 | computed on the training cells only |

Everything else (`z`, `x_pred`, results) is written by SHERLOCK, not supplied. After `slk.tl.eval(model, adata)`: `obsm["z"]` (n x latent_dim), `layers["x_pred"]` (expected counts at each cell's observed library size), `uns["results"]` (latent correlations and model-specific extras).

### Training call (combinatorial mode)
`slk.tl.run(adata, model="vae", combinatorial=True, synergy=True, latent_dim=16, rank=..., l0_lambda=0.1, n_epochs_l0_warmup=..., num_epochs=..., validate_every=..., patience=..., seed=0, device=...)` returns `{"model", "param_store"}`. Defaults: batch size 4096, lr 2e-3, 200 epochs, patience 20 validations. `combinatorial=True` splits each `A+B` label into its two parents; `synergy=True` adds the pairwise interaction term. `rank` is the rank of the covariance over parent perturbations, so it has to be smaller than the number of parents (we use 6 for 7 parents).

### Things that are easy to get wrong
- The perturbation index is built alphabetically from the labels present in the AnnData. `eval` and `predict_counterfactual_effects` must therefore see the same label set as training. For a held-out evaluation, drop cells but keep every label (we drop only held-out control cells when predicting counterfactuals).
- `predict_counterfactual_effects` takes its control backgrounds from the NTC cells of the AnnData it is given.
- The observed effect is the mean of per-cell log2(CP10K + 1), while the predicted effect is the log-normalized difference of expected profiles, so the two are not identical quantities (the same convention is used in the Norman tutorial).
- Raw counts must be in `.X`. The tutorial's Norman loader also keeps a `counts` layer, which is not required.
