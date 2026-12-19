"""Followup stage C: run the GBM F items (scripts/05_f_items.py logic, unmodified source) with the followup ceiling settings, output to results/pooled_probation/stage_d/ only.
Usage: SPATIAL_INPUT=... python3 scripts/followup_c_gbm_check.py TAG MIN_HELD N_HALF   (TAG names the output folder results/pooled_probation/stage_d/gbm_TAG)
MIN_HELD 30 / N_HALF 20 reproduces the committed settings."""
import sys, numpy as np
from pathlib import Path
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
tag, min_held, n_half = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
import sherlock_spatial.models as M, sherlock_spatial.ceiling_followup as C
M.ceilings = lambda Yh, labh, labels, rng, gsel, n=20: C.ceilings_fixed(Yh, labh, labels, rng, gsel, n_half=n_half)
src = (HERE / "scripts/05_f_items.py").read_text().replace("MIN_HELD = 30", f"MIN_HELD = {min_held}")
out = HERE / "results/pooled_probation/stage_d" / f"gbm_{tag}"; sys.argv = [str(HERE / "scripts/05_f_items.py"), "--outdir", str(out), "--controls", "lowfrac", "--alphas", "1.0"]
exec(compile(src, str(HERE / "scripts/05_f_items.py"), "exec"), {"__file__": str(HERE / "scripts/05_f_items.py"), "__name__": "__main__"})
