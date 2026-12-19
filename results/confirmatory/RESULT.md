# RESULT: confirmatory test on Zenodo 16703438 (Xenium, 8 donors)

## PASS (as written in docs/PREREGISTRATION_CONFIRMATORY.md)

The permuted-expression null gain (+0.0038) matches the real gain (+0.0036) and the within-donor score is negative in 8 of 8 donors, so the effect is not distinguishable from null; the rule passed because it did not include that null.

Primary = all 366 genes, lowfrac, alpha 1.0, leave-one-donor-out. Gain after squares positive in **7 of 8** donors (needs >= 6); mean net (real minus shuffled-columns gain) = **+0.0034** (needs > 0). Rule: PASS if both, else FAIL. Mean gain +0.0036 (sd 0.0037), mean shuffled gain +0.0001.

Preregistration commit: 6bc56af7d30b5445260f7bcf34d3df71ecff5d0a (design file docs/PREREGISTRATION_CONFIRMATORY.md at that commit; one amendment, committed before any model run, in f448d0b). Ceiling: sherlock_spatial/models.py ceiling_bound = sqrt(2 rho/(1+rho)) (spatialkit-unify is not on origin/paper). Data: processed_xenium_slides.h5ad md5 8f96dcd7211d073e60998a4170c36a8e. Run once with the committed design; see the end of this file for any rerun note.

## Primary: per-donor LODO table (fractions of ceiling)

| donor | braak | frac_a_additive | frac_b_squares | frac_c_squares_pairs | frac_c_shuf | gain | shuffled_gain | net | null_gain_permuted_expr | ceiling |
|---|---|---|---|---|---|---|---|---|---|---|
| 85 | 0 | 0.8302 | 0.8748 | 0.8769 | 0.8745 | 0.0022 | -0.0003 | 0.0025 | 0.0175 | 0.9376 |
| 90 | 0 | 0.7864 | 0.8275 | 0.8349 | 0.8279 | 0.0074 | 0.0004 | 0.0070 | 0.0183 | 0.9259 |
| 98 | VI | 0.8986 | 0.8854 | 0.8926 | 0.8854 | 0.0071 | 0.0000 | 0.0071 | 0.0323 | 0.9170 |
| 99 | VI | 0.8891 | 0.8926 | 0.8962 | 0.8931 | 0.0036 | 0.0005 | 0.0030 | 0.0058 | 0.9609 |
| 192 | VI | 0.8148 | 0.8427 | 0.8475 | 0.8431 | 0.0048 | 0.0004 | 0.0045 | -0.0155 | 0.9304 |
| 194 | VI | 0.7872 | 0.8337 | 0.8296 | 0.8335 | -0.0041 | -0.0002 | -0.0039 | -0.0192 | 0.9421 |
| 302 | III | 0.8246 | 0.8473 | 0.8494 | 0.8474 | 0.0021 | 0.0001 | 0.0020 | 0.0315 | 0.9639 |
| 304 | III | 0.8705 | 0.9058 | 0.9112 | 0.9060 | 0.0054 | 0.0002 | 0.0052 | -0.0405 | 0.9389 |

## Primary by Braak stratum (LODO)

| braak | n_donors | gain_mean | donors_gain_positive | shuffled_mean | net_mean | net_donors_positive | frac_a | frac_b | frac_c |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 2.0000 | 0.0048 | 2.0000 | 0.0000 | 0.0047 | 2.0000 | 0.8083 | 0.8511 | 0.8559 |
| III | 2.0000 | 0.0038 | 2.0000 | 0.0001 | 0.0036 | 2.0000 | 0.8476 | 0.8766 | 0.8803 |
| VI | 4.0000 | 0.0029 | 3.0000 | 0.0002 | 0.0027 | 3.0000 | 0.8474 | 0.8636 | 0.8664 |

Permuted-expression null, LODO (reported check): mean null gain after squares +0.0038; mean null r a/b/c = +0.0316 / +0.0317 / +0.0353.

## Fractions of ceiling, primary configuration, means over donors

| scope | frac_a | frac_b | frac_c | frac_cshuf | max_frac | gain_mean | donors_gain_positive | shuffled_mean | net_mean |
|---|---|---|---|---|---|---|---|---|---|
| lodo | 0.8377 | 0.8637 | 0.8673 | 0.8639 | 0.9112 | 0.0036 | 7.0000 | 0.0001 | 0.0034 |
| within | 0.7306 | 0.7523 | 0.7478 | 0.7522 | 0.8446 | -0.0045 | 0.0000 | -0.0001 | -0.0043 |

Per-donor fractions above 1 (primary configuration, any model, LODO or within): 0

## SECONDARY: within-donor (5 block folds, pooled ceiling), primary configuration, with the adoption rule

| donor | braak | frac_a_additive | frac_b_squares | frac_c_squares_pairs | gain | shuffled_gain | net | null_gain |
|---|---|---|---|---|---|---|---|---|
| 192 | VI | 0.7073 | 0.7305 | 0.7219 | -0.0086 | -0.0000 | -0.0085 | -0.0064 |
| 194 | VI | 0.6935 | 0.7454 | 0.7396 | -0.0058 | -0.0006 | -0.0052 | 0.0086 |
| 302 | III | 0.7867 | 0.8044 | 0.8042 | -0.0003 | -0.0001 | -0.0002 | -0.0301 |
| 304 | III | 0.7700 | 0.7896 | 0.7839 | -0.0057 | -0.0000 | -0.0057 | 0.0092 |
| 85 | 0 | 0.6508 | 0.6833 | 0.6810 | -0.0023 | -0.0001 | -0.0022 | -0.0083 |
| 90 | 0 | 0.7108 | 0.7305 | 0.7262 | -0.0043 | 0.0000 | -0.0043 | -0.0070 |
| 98 | VI | 0.6864 | 0.6901 | 0.6881 | -0.0020 | -0.0001 | -0.0019 | 0.0128 |
| 99 | VI | 0.8391 | 0.8446 | 0.8377 | -0.0069 | -0.0001 | -0.0068 | -0.0038 |

Adoption rule (null gain <= +0.005 and |null r| < 0.02): null gain -0.0031, max |null r| 0.0139 -> within-donor design ADOPTED.

## SECONDARY: other configurations and gene sets (never enter pass/fail)

| control | alpha | gene_set | scope | n_donors | gain_mean | donors_gain_positive | shuffled_mean | net_mean | net_donors_positive | frac_a | frac_b | frac_c | max_frac |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| avgcomp | 0.1000 | A_focal | lodo | 8.0000 | 0.0042 | 6.0000 | 0.0001 | 0.0041 | 6.0000 | 0.8248 | 0.8574 | 0.8616 | 0.9026 |
| avgcomp | 0.1000 | A_focal | within | 8.0000 | -0.0106 | 0.0000 | 0.0001 | -0.0107 | 0.0000 | 0.7158 | 0.7397 | 0.7290 | 0.8389 |
| avgcomp | 0.1000 | A_other | lodo | 8.0000 | -0.0007 | 4.0000 | 0.0001 | -0.0008 | 4.0000 | 0.9221 | 0.9313 | 0.9306 | 0.9472 |
| avgcomp | 0.1000 | A_other | within | 8.0000 | -0.0171 | 0.0000 | -0.0000 | -0.0171 | 0.0000 | 0.8100 | 0.8190 | 0.8019 | 0.8744 |
| avgcomp | 0.1000 | B_focal | lodo | 8.0000 | 0.0024 | 7.0000 | 0.0001 | 0.0024 | 7.0000 | 0.8496 | 0.8815 | 0.8839 | 0.9322 |
| avgcomp | 0.1000 | B_focal | within | 8.0000 | -0.0079 | 0.0000 | 0.0001 | -0.0079 | 0.0000 | 0.7325 | 0.7545 | 0.7466 | 0.8528 |
| avgcomp | 0.1000 | B_other | lodo | 8.0000 | 0.0001 | 5.0000 | 0.0001 | -0.0000 | 5.0000 | 0.9221 | 0.9292 | 0.9292 | 0.9434 |
| avgcomp | 0.1000 | B_other | within | 8.0000 | -0.0159 | 0.0000 | -0.0000 | -0.0159 | 0.0000 | 0.8204 | 0.8279 | 0.8120 | 0.8850 |
| avgcomp | 0.1000 | all366 | lodo | 8.0000 | 0.0024 | 5.0000 | 0.0001 | 0.0023 | 5.0000 | 0.8499 | 0.8744 | 0.8768 | 0.9181 |
| avgcomp | 0.1000 | all366 | within | 8.0000 | -0.0132 | 0.0000 | 0.0001 | -0.0133 | 0.0000 | 0.7365 | 0.7554 | 0.7423 | 0.8427 |
| avgcomp | 1.0000 | A_focal | lodo | 8.0000 | 0.0045 | 6.0000 | 0.0001 | 0.0044 | 6.0000 | 0.8248 | 0.8574 | 0.8620 | 0.9025 |
| avgcomp | 1.0000 | A_focal | within | 8.0000 | -0.0038 | 1.0000 | 0.0001 | -0.0039 | 1.0000 | 0.7158 | 0.7397 | 0.7359 | 0.8392 |
| avgcomp | 1.0000 | A_other | lodo | 8.0000 | -0.0005 | 4.0000 | 0.0001 | -0.0006 | 4.0000 | 0.9221 | 0.9313 | 0.9308 | 0.9472 |
| avgcomp | 1.0000 | A_other | within | 8.0000 | -0.0100 | 0.0000 | 0.0000 | -0.0100 | 0.0000 | 0.8100 | 0.8193 | 0.8093 | 0.8745 |
| avgcomp | 1.0000 | B_focal | lodo | 8.0000 | 0.0027 | 7.0000 | 0.0001 | 0.0027 | 7.0000 | 0.8496 | 0.8816 | 0.8843 | 0.9320 |
| avgcomp | 1.0000 | B_focal | within | 8.0000 | -0.0019 | 3.0000 | 0.0001 | -0.0019 | 3.0000 | 0.7326 | 0.7546 | 0.7527 | 0.8530 |
| avgcomp | 1.0000 | B_other | lodo | 8.0000 | 0.0002 | 5.0000 | 0.0001 | 0.0002 | 5.0000 | 0.9221 | 0.9292 | 0.9294 | 0.9436 |
| avgcomp | 1.0000 | B_other | within | 8.0000 | -0.0091 | 0.0000 | -0.0000 | -0.0090 | 0.0000 | 0.8204 | 0.8282 | 0.8191 | 0.8850 |
| avgcomp | 1.0000 | all366 | lodo | 8.0000 | 0.0028 | 5.0000 | 0.0001 | 0.0027 | 6.0000 | 0.8499 | 0.8744 | 0.8771 | 0.9180 |
| avgcomp | 1.0000 | all366 | within | 8.0000 | -0.0060 | 0.0000 | 0.0001 | -0.0061 | 0.0000 | 0.7365 | 0.7556 | 0.7496 | 0.8430 |
| lowfrac | 0.1000 | A_focal | lodo | 8.0000 | 0.0046 | 7.0000 | 0.0002 | 0.0045 | 7.0000 | 0.8127 | 0.8466 | 0.8512 | 0.8919 |
| lowfrac | 0.1000 | A_focal | within | 8.0000 | -0.0090 | 0.0000 | -0.0002 | -0.0088 | 0.0000 | 0.7119 | 0.7391 | 0.7301 | 0.8409 |
| lowfrac | 0.1000 | A_other | lodo | 8.0000 | -0.0007 | 5.0000 | 0.0001 | -0.0008 | 4.0000 | 0.9215 | 0.9291 | 0.9284 | 0.9455 |
| lowfrac | 0.1000 | A_other | within | 8.0000 | -0.0179 | 0.0000 | 0.0000 | -0.0180 | 0.0000 | 0.8052 | 0.8139 | 0.7960 | 0.8737 |
| lowfrac | 0.1000 | B_focal | lodo | 8.0000 | 0.0022 | 4.0000 | 0.0002 | 0.0020 | 4.0000 | 0.8397 | 0.8738 | 0.8760 | 0.9199 |
| lowfrac | 0.1000 | B_focal | within | 8.0000 | -0.0076 | 1.0000 | -0.0001 | -0.0075 | 1.0000 | 0.7331 | 0.7593 | 0.7516 | 0.8589 |
| lowfrac | 0.1000 | B_other | lodo | 8.0000 | 0.0000 | 6.0000 | 0.0001 | -0.0001 | 6.0000 | 0.9236 | 0.9288 | 0.9288 | 0.9486 |
| lowfrac | 0.1000 | B_other | within | 8.0000 | -0.0164 | 0.0000 | 0.0000 | -0.0164 | 0.0000 | 0.8155 | 0.8225 | 0.8061 | 0.8774 |
| lowfrac | 0.1000 | all366 | lodo | 8.0000 | 0.0031 | 7.0000 | 0.0001 | 0.0030 | 7.0000 | 0.8377 | 0.8638 | 0.8669 | 0.9110 |
| lowfrac | 0.1000 | all366 | within | 8.0000 | -0.0122 | 0.0000 | -0.0002 | -0.0121 | 0.0000 | 0.7305 | 0.7526 | 0.7404 | 0.8444 |
| lowfrac | 1.0000 | A_focal | lodo | 8.0000 | 0.0051 | 7.0000 | 0.0002 | 0.0050 | 7.0000 | 0.8127 | 0.8465 | 0.8517 | 0.8920 |
| lowfrac | 1.0000 | A_focal | within | 8.0000 | -0.0017 | 3.0000 | -0.0002 | -0.0015 | 3.0000 | 0.7119 | 0.7386 | 0.7369 | 0.8412 |
| lowfrac | 1.0000 | A_other | lodo | 8.0000 | -0.0005 | 5.0000 | 0.0001 | -0.0005 | 5.0000 | 0.9215 | 0.9291 | 0.9286 | 0.9455 |
| lowfrac | 1.0000 | A_other | within | 8.0000 | -0.0103 | 0.0000 | 0.0001 | -0.0104 | 0.0000 | 0.8053 | 0.8141 | 0.8038 | 0.8738 |
| lowfrac | 1.0000 | B_focal | lodo | 8.0000 | 0.0026 | 6.0000 | 0.0002 | 0.0025 | 6.0000 | 0.8397 | 0.8738 | 0.8764 | 0.9200 |
| lowfrac | 1.0000 | B_focal | within | 8.0000 | -0.0011 | 2.0000 | -0.0001 | -0.0010 | 3.0000 | 0.7331 | 0.7587 | 0.7577 | 0.8591 |
| lowfrac | 1.0000 | B_other | lodo | 8.0000 | 0.0002 | 6.0000 | 0.0001 | 0.0002 | 6.0000 | 0.9236 | 0.9288 | 0.9290 | 0.9489 |
| lowfrac | 1.0000 | B_other | within | 8.0000 | -0.0092 | 0.0000 | 0.0000 | -0.0092 | 0.0000 | 0.8156 | 0.8227 | 0.8136 | 0.8770 |
| lowfrac | 1.0000 | all366 | lodo | 8.0000 | 0.0036 | 7.0000 | 0.0001 | 0.0034 | 7.0000 | 0.8377 | 0.8637 | 0.8673 | 0.9112 |
| lowfrac | 1.0000 | all366 | within | 8.0000 | -0.0045 | 0.0000 | -0.0001 | -0.0043 | 0.0000 | 0.7306 | 0.7523 | 0.7478 | 0.8446 |

Null adoption table (all configurations):

| control | alpha | gene_set | scope | null_gain_mean | null_abs_r_max | adopted |
|---|---|---|---|---|---|---|
| avgcomp | 0.1000 | A_focal | lodo | 0.0058 | 0.0238 | False |
| avgcomp | 0.1000 | A_focal | within | 0.0049 | 0.0099 | True |
| avgcomp | 0.1000 | A_other | lodo | 0.0274 | 0.0137 | False |
| avgcomp | 0.1000 | A_other | within | 0.0016 | 0.0093 | True |
| avgcomp | 0.1000 | B_focal | lodo | 0.0026 | 0.0205 | False |
| avgcomp | 0.1000 | B_focal | within | 0.0119 | 0.0135 | False |
| avgcomp | 0.1000 | B_other | lodo | 0.0257 | 0.0162 | False |
| avgcomp | 0.1000 | B_other | within | -0.0051 | 0.0166 | True |
| avgcomp | 0.1000 | all366 | lodo | 0.0096 | 0.0190 | False |
| avgcomp | 0.1000 | all366 | within | 0.0022 | 0.0085 | True |
| avgcomp | 1.0000 | A_focal | lodo | 0.0053 | 0.0238 | False |
| avgcomp | 1.0000 | A_focal | within | 0.0042 | 0.0098 | True |
| avgcomp | 1.0000 | A_other | lodo | 0.0269 | 0.0133 | False |
| avgcomp | 1.0000 | A_other | within | -0.0016 | 0.0108 | True |
| avgcomp | 1.0000 | B_focal | lodo | 0.0018 | 0.0205 | False |
| avgcomp | 1.0000 | B_focal | within | 0.0104 | 0.0135 | False |
| avgcomp | 1.0000 | B_other | lodo | 0.0252 | 0.0162 | False |
| avgcomp | 1.0000 | B_other | within | -0.0078 | 0.0193 | True |
| avgcomp | 1.0000 | all366 | lodo | 0.0092 | 0.0190 | False |
| avgcomp | 1.0000 | all366 | within | 0.0015 | 0.0085 | True |
| lowfrac | 0.1000 | A_focal | lodo | -0.0002 | 0.0380 | False |
| lowfrac | 0.1000 | A_focal | within | -0.0056 | 0.0161 | True |
| lowfrac | 0.1000 | A_other | lodo | 0.0261 | 0.0502 | False |
| lowfrac | 0.1000 | A_other | within | 0.0041 | 0.0171 | True |
| lowfrac | 0.1000 | B_focal | lodo | -0.0037 | 0.0543 | False |
| lowfrac | 0.1000 | B_focal | within | 0.0003 | 0.0222 | False |
| lowfrac | 0.1000 | B_other | lodo | 0.0164 | 0.0331 | False |
| lowfrac | 0.1000 | B_other | within | 0.0109 | 0.0158 | False |
| lowfrac | 0.1000 | all366 | lodo | 0.0038 | 0.0353 | False |
| lowfrac | 0.1000 | all366 | within | -0.0040 | 0.0145 | True |
| lowfrac | 1.0000 | A_focal | lodo | -0.0000 | 0.0381 | False |
| lowfrac | 1.0000 | A_focal | within | -0.0045 | 0.0155 | True |
| lowfrac | 1.0000 | A_other | lodo | 0.0251 | 0.0493 | False |
| lowfrac | 1.0000 | A_other | within | 0.0035 | 0.0156 | True |
| lowfrac | 1.0000 | B_focal | lodo | -0.0036 | 0.0544 | False |
| lowfrac | 1.0000 | B_focal | within | 0.0008 | 0.0217 | False |
| lowfrac | 1.0000 | B_other | lodo | 0.0161 | 0.0330 | False |
| lowfrac | 1.0000 | B_other | within | 0.0078 | 0.0122 | False |
| lowfrac | 1.0000 | all366 | lodo | 0.0038 | 0.0353 | False |
| lowfrac | 1.0000 | all366 | within | -0.0031 | 0.0139 | True |

## Rerun note
The full script ran once and produced the real-data and null fits and the PASS result. Its summary step then showed a technical bug: the permuted-expression null was divided by a ceiling computed on the permuted data (about 0, so null fractions were meaningless, e.g. 0.93). Fixed in the summary step only (null r divided by the real-data ceiling of the same donor, fold and gene set, as in scripts/followup_f_within_design.py); a second invocation crashed on a donor dtype after reloading the CSVs and was fixed; the third invocation reused the saved fit CSVs. The real-data fit CSVs are byte-identical across invocations (checked with cmp for lowfrac a1.0); the PASS and every real-data number did not change. No design choice was changed.

Files: results/confirmatory/zenodo16703438_{raw,null}_*.csv, zenodo16703438_per_donor.csv, zenodo16703438_summary.csv, zenodo16703438_summary_by_braak.csv, zenodo16703438_null_adoption.csv.
