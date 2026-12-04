"""Extract the columns used in this analysis from the pinned El-Badry, Rix & Heintz (2021) wide-binary catalogue
(Zenodo record 4435257) into compact .npz files, and record file checksums.

Inputs  (Zenodo 4435257, CC BY 4.0):
  data/all_columns_catalog.fits.gz        1,817,594 candidate pairs (md5 9644d53f056758fb2ab1d3d04a45e25d)
  data/all_columns_catalog_shift.fits.gz    517,993 'shifted' chance-alignment pairs (md5 dd34343c5a3947f5db0fbb79b85f4622)
Outputs:
  data/real.npz, data/shift.npz, data/manifest.json
"""
import hashlib, json, os
import numpy as np
from astropy.io import fits

FILES = {"real": "data/all_columns_catalog.fits.gz", "shift": "data/all_columns_catalog_shift.fits.gz"}
MD5 = {"real": "9644d53f056758fb2ab1d3d04a45e25d", "shift": "dd34343c5a3947f5db0fbb79b85f4622"}
PER_STAR = ["source_id", "ra", "dec", "l", "b", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error",
            "pmra_pmdec_corr", "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "astrometric_chi2_al",
            "astrometric_n_good_obs_al", "dr2_radial_velocity", "dr2_radial_velocity_error"]
PAIR = ["pairdistance", "sep_AU", "binary_type", "R_chance_align", "Sigma18"]


def digest(path, algo):
    h = hashlib.new(algo)
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 24), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    man = {"source": "https://doi.org/10.5281/zenodo.4435257", "files": {}}
    for tag, path in FILES.items():
        md5 = digest(path, "md5")
        assert md5 == MD5[tag], f"{path}: md5 {md5} != Zenodo {MD5[tag]}"
        man["files"][path] = {"md5": md5, "sha256": digest(path, "sha256"), "bytes": os.path.getsize(path)}
        d = fits.open(path, memmap=False)[1].data
        out = {}
        for c in PER_STAR:
            for k in ("1", "2"):
                out[c + k] = np.asarray(d[c + k])
        for c in PAIR:
            out[c] = np.asarray(d[c]).astype(str) if c == "binary_type" else np.asarray(d[c])
        np.savez(f"data/{tag}.npz", **out)
        man["files"][path]["rows"] = int(len(d))
        print(tag, len(d), "rows")
        del d
    json.dump(man, open("data/manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
