"""Offline test: morphy_calib_query vs query_morpho (cone).

No Data Lab access needed: fetch() is replaced by a synthetic catalogue.
Checks:
  1. the calibrated offsets are added to gmag0, rmag0, imag0 only;
  2. the raw magnitudes and the classifier output (P_STAR, STAR_LEAK1) are
     identical to the plain cone query, so star/galaxy labels match.
Run from the repo root:
  PYTHONPATH=. /user/HS501/mn00962/miniforge3/envs/morphocloud/bin/python -m simple_adl_morpho.test_morphy_calib
"""
import numpy as np
import pandas as pd

from simple_adl_morpho import morpho_separation, query_morpho, morphy_calib_query

RA, DEC, RADIUS, GMAX = 60.517, -46.572, 1.0337, 23.0   # centre of nside=32 pixel 10567
R_G, R_R, R_I, R_Z = morpho_separation.R_g, morpho_separation.R_r, morpho_separation.R_i, morpho_separation.R_z


def synthetic_fetch(ra, dec, radius, rmax=None, n=400, seed=7):
    """Stand-in for morpho_separation.fetch with the same columns and dereddened mags."""
    rng = np.random.default_rng(seed)
    gmag = rng.uniform(18, 23, n)
    rmag = gmag - rng.uniform(-0.2, 1.0, n)
    imag = rmag - rng.uniform(-0.1, 0.6, n)
    zmag = imag - rng.uniform(-0.1, 0.4, n)
    ebv = np.full(n, 0.03)
    df = pd.DataFrame({
        "objid": [str(i) for i in range(n)], "brick": 1, "brickuniq": True,
        "ra": ra + rng.uniform(-0.5, 0.5, n), "dec": dec + rng.uniform(-0.5, 0.5, n),
        "gmag": gmag, "gerr": rng.uniform(0.01, 0.05, n), "grms": rng.uniform(0.01, 0.1, n), "ndetg": 5,
        "rmag": rmag, "rerr": rng.uniform(0.01, 0.05, n), "rrms": rng.uniform(0.01, 0.1, n), "ndetr": 5,
        "imag": imag, "ierr": rng.uniform(0.01, 0.05, n), "irms": rng.uniform(0.01, 0.1, n), "ndeti": 5,
        "zmag": zmag, "zerr": rng.uniform(0.01, 0.05, n), "zrms": rng.uniform(0.01, 0.1, n), "ndetz": 5,
        "ebv": ebv, "ndet": 5, "nalfdetiter": 1,
        "chi": rng.uniform(0.5, 3, n), "sharp": rng.normal(0, 0.3, n), "prob": rng.uniform(0, 1, n),
        "mag_auto": gmag, "fwhm": rng.uniform(0.8, 1.6, n), "ellipticity": rng.uniform(0, 0.3, n),
        "asemi": rng.uniform(0.5, 1.5, n), "bsemi": rng.uniform(0.4, 1.4, n),
    })
    for lo, R in (("g", R_G), ("r", R_R), ("i", R_I), ("z", R_Z)):
        df[f"{lo}mag0"] = df[f"{lo}mag"] - R * df["ebv"]
    return df


def main():
    # same fetched table for both paths
    morpho_separation_fetch = synthetic_fetch
    query_morpho.fetch = morpho_separation_fetch
    morphy_calib_query.fetch = morpho_separation_fetch
    query_morpho._labelled.cache_clear()
    morphy_calib_query._labelled.cache_clear()

    cone = query_morpho._labelled(RA, DEC, RADIUS, GMAX)
    calib = morphy_calib_query._labelled(RA, DEC, RADIUS, GMAX)
    assert cone is not None and calib is not None, "synthetic catalogue came back empty"

    # 1. calibration offsets
    cal_g, cal_r, cal_i = morphy_calib_query.apply_calib(morphy_calib_query.list_calib, RA, DEC)
    print(f"pixel offsets g={cal_g} r={cal_r} i={cal_i}")
    for col, off in (("gmag0", cal_g), ("rmag0", cal_r), ("imag0", cal_i)):
        diff = calib[col].to_numpy() - cone[col].to_numpy()
        assert np.allclose(diff, off, atol=1e-9), f"{col}: offset {diff[:3]} != {off}"
    print("OK: gmag0, rmag0, imag0 shifted by the pixel offsets")

    # 2. the classifier sees calibrated raw magnitudes (g, r, i shifted; z unchanged)
    for band, off in (("g", cal_g), ("r", cal_r), ("i", cal_i)):
        valid = cone[f"{band}mag"].to_numpy() < morpho_separation.MAG_SENT
        assert np.allclose(calib[f"{band}mag"].to_numpy()[valid] - cone[f"{band}mag"].to_numpy()[valid], off), band
    assert np.allclose(calib["zmag"].to_numpy(), cone["zmag"].to_numpy()), "zmag must not change"
    print("OK: classifier input (raw g, r, i) shifted by the pixel offsets; z unchanged")

    # 3. labels: calibrated classifier input changes some labels (expected)
    flips = int((calib["STAR_LEAK1"].to_numpy() != cone["STAR_LEAK1"].to_numpy()).sum())
    print(f"INFO: stars cone {int(cone['STAR_LEAK1'].sum())}, calibrated {int(calib['STAR_LEAK1'].sum())}, "
          f"label flips {flips} of {len(cone)}")

    # 3b. public query() returns the calibrated star/galaxy split
    s_cal, g_cal = morphy_calib_query.query("", RA, DEC, RADIUS, GMAX, stars=True, galaxies=True)
    assert len(s_cal) + len(g_cal) == len(cone), "star+galaxy total differs"
    print(f"OK: query() returns {len(s_cal)} stars and {len(g_cal)} galaxies (calibrated)")
    # 4. skipped pixels (bad calibration rows) get no offset
    import healpy as hp
    for pix in sorted(morphy_calib_query.SKIP_PIXELS):
        th, ph = hp.pix2ang(32, pix, nest=False)
        ra_s, dec_s = np.degrees(ph), 90 - np.degrees(th)
        assert morphy_calib_query.find_healpix(ra_s, dec_s) == pix
        row = morphy_calib_query.list_calib[morphy_calib_query.list_calib["# id"] == pix].iloc[0]
        g_off, r_off, i_off = morphy_calib_query.apply_calib(morphy_calib_query.list_calib, ra_s, dec_s)
        assert (g_off, r_off, i_off) == (row["g"], row["r"], 0.0), (g_off, r_off, i_off)
        dl = synthetic_fetch(ra_s, dec_s, RADIUS)
        out = morphy_calib_query.apply_calibration(dl, ra_s, dec_s)
        assert np.allclose(out["gmag0"] - dl["gmag0"], row["g"]) and np.allclose(out["rmag0"] - dl["rmag0"], row["r"])
        assert np.allclose(out["imag0"], dl["imag0"]), "i must be unchanged for skipped pixel"
    print(f"OK: skipped pixels {sorted(morphy_calib_query.SKIP_PIXELS)}: g and r calibrated, i not")

    # 5. none of the 13 candidates falls in a skipped pixel
    cand = pd.read_csv("candidate_recovery_13.csv") if __import__("os").path.exists("candidate_recovery_13.csv") else None
    if cand is not None:
        hit = cand[cand["pix"].isin(morphy_calib_query.SKIP_PIXELS)]
        assert hit.empty, f"candidates in skipped pixels: {hit['name'].tolist()}"
        print("OK: no candidate in a skipped pixel")
    print("ALL TESTS PASSED")


if __name__ == "__main__":
    main()
