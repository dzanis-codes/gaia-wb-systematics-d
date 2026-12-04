"""Bin-dependent companion fraction: the companion effect on delta_med(low-mid) when f_pop is calibrated on RUWE separately
per acceleration bin (calibrate_companions.py, ruwe1.4:<bin>) instead of jointly. Writes results/companions_perbin.json."""
import json
import numpy as np
import mock_companions as M
from common import BINS

t, core, sig_curve, tgt = M.template()
cal = json.load(open("results/calibrate_companions.json"))["variants"]
out = {}
for name in ("base", "opik_a", "logP_sig=1.5"):
    cfg = dict(M.BASE, **M.VARIANTS[name]); rng = np.random.default_rng(777)
    fb = cal[name]["f_cal"]; fu = fb["ruwe1.4"]
    lab = np.where(t.log_gN.values < BINS["low"][1], "low", np.where(t.log_gN.values < BINS["mid"][1], "mid", "high"))
    fpb = np.array([fb[f"ruwe1.4:{b}"] for b in lab])
    d_u, d_b = [], []
    for r in range(12):
        R = M.realize(t, core, sig_curve, cfg, rng)
        s0 = M.stats(*M.observe(R, 0.0, cfg)[:4], R["theta"])["dmed_lm"]
        d_u.append(M.stats(*M.observe(R, fu, cfg)[:4], R["theta"])["dmed_lm"] - s0)
        d_b.append(M.stats(*M.observe(R, fpb, cfg)[:4], R["theta"])["dmed_lm"] - s0)
    out[name] = dict(f_uniform=fu, f_per_bin=[fb[f"ruwe1.4:{b}"] for b in ("low", "mid", "high")],
                     change_uniform=[float(np.mean(d_u)), float(np.std(d_u) / np.sqrt(12))],
                     change_per_bin=[float(np.mean(d_b)), float(np.std(d_b) / np.sqrt(12))])
    print(name, out[name])
json.dump(out, open("results/companions_perbin.json", "w"), indent=1)
