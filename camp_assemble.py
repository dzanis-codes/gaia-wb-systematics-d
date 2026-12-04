"""Offsets of the data from the camp-matched Newtonian templates (camp_mock.py) on delta_med(low-mid).

Offset = data - template, same sample and cuts; stat = data paired-bootstrap error (+) template MC error.
Chae-style calibration: Chae 2023 tunes f_multi until the template matches the data at high acceleration (x0 ~ -8.0,
Sec. IV.2). Emulated here by interpolating, in f = 0.4 ... 1.0 (no noise, no projection), the f at which the
template's high-bin log median v~ equals the data's, and the template contrast at that f.
Reads results/cuts_data.json, results/camp_mock.json, results/budget.json; writes results/camps.json.
No statement about which gravity law the offsets favour is made or implied.
"""
import json
import numpy as np

SAMPLES = ["Chae-like", "Chae-like + sigma(v~) cut", "Banik-like"]


def main():
    D = json.load(open("results/cuts_data.json")); C = json.load(open("results/camp_mock.json"))
    key = C["samples"]
    out = {"offsets": {}, "chae_calibration": {}}
    for lab in SAMPLES:
        sm = key[lab]
        dd, de = D["samples"][sm]["dmed_lm"], D["samples"][sm]["dmed_lm_err"]
        o = {"data": [dd, de]}
        for kk, v in C["dmed_lm"].items():
            m = v[sm]; st = float(np.hypot(de, m[1]))
            o[kk] = dict(expectation=m[:2], offset=dd - m[0], stat=st, z=(dd - m[0]) / st)
        out["offsets"][lab] = o
    # Chae-style f calibration on the high bin
    fs = [0.4, 0.6, 0.8, 1.0]
    names = {0.4: "chae: comp f0.4, no noise, no proj", 0.6: "chae: comp, no noise, no proj",
             0.8: "chae: comp f0.8, no noise, no proj", 1.0: "chae: comp f1.0, no noise, no proj"}
    for lab in SAMPLES[:2]:
        sm = key[lab]
        hi_d = C["data_logmed_bins"][sm]["high"]
        hi_m = np.array([C["logmed_bins"][names[f] + "|hwang_eq29"][sm]["high"][0] for f in fs])
        con = np.array([C["dmed_lm"][names[f] + "|hwang_eq29"][sm][0] for f in fs])
        order = np.argsort(hi_m)
        inside = hi_m.min() <= hi_d <= hi_m.max()
        f_cal = float(np.interp(hi_d, hi_m[order], np.array(fs)[order]))
        c_cal = float(np.interp(f_cal, fs, con))
        dd, de = D["samples"][sm]["dmed_lm"], D["samples"][sm]["dmed_lm_err"]
        out["chae_calibration"][lab] = dict(data_high_logmed=hi_d, template_high_logmed=dict(zip(map(str, fs), hi_m.tolist())),
                                            template_contrast=dict(zip(map(str, fs), con.tolist())), f_calibrated=f_cal,
                                            within_grid=bool(inside), contrast_at_f=c_cal, offset=dd - c_cal, z=(dd - c_cal) / de)
    json.dump(out, open("results/camps.json", "w"), indent=1)
    for lab, o in out["offsets"].items():
        print(f"== {lab}: data {o['data'][0]:+.4f} +- {o['data'][1]:.4f}")
        for kk, v in o.items():
            if kk != "data":
                print(f"   {kk:48s} exp {v['expectation'][0]:+.4f}+-{v['expectation'][1]:.4f}  offset {v['offset']:+.4f}+-{v['stat']:.4f} ({v['z']:+.1f}s)")
    for lab, c in out["chae_calibration"].items():
        print(f"Chae-style calibration, {lab}: data high-bin log med {c['data_high_logmed']:+.4f}; template "
              + ", ".join(f"f{f}: {h:+.4f}" for f, h in c["template_high_logmed"].items())
              + f" -> f = {c['f_calibrated']:.2f} (within grid: {c['within_grid']}); contrast {c['contrast_at_f']:+.4f}, offset {c['offset']:+.4f} ({c['z']:+.1f}s)")


if __name__ == "__main__":
    main()
