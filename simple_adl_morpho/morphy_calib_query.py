"""DELVE-MC DR3 cone search with the DELVE-wide pixel calibration, then
morphocloud star/galaxy separation.

Same signature and output as query_morpho.query. The calibration offsets (r, g,
i per nside=32 pixel, table_calibration.csv) are added to the raw magnitudes, so
the classifier sees calibrated input, and to the dereddened magnitudes gmag0,
rmag0, imag0, as in simple_delvemc/simple_adl_fig/query_calib.py. The shared
classify() in morpho_separation.py is not changed, so plain cone is unaffected.

Select it per run with search.py / plot_hotspot.py --query morphy_calib.

Author: Mahdieh Navabi
"""
import warnings
from functools import lru_cache

import healpy as hp
import os

import numpy as np
import pandas as pd

from simple_adl_morpho.morpho_separation import fetch, classify, MAG_SENT

# DELVE-wide calibration: one row per nside=32 pixel, offsets r, g, i (mag).
# The table is stored next to this module, so the path works from any checkout.
CALIB_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "calibration", "table_calibration.csv")
list_calib = pd.read_csv(CALIB_FILE)

# Pixels whose i-band calibration is invalid (i offset about -80 mag). For these
# pixels the i offset is set to 0; g and r offsets are kept (they are fine).
SKIP_PIXELS = {12087, 12191}


def find_healpix(ra_c, dec_c):
    """nside=32 (RING) pixel index of a sky position, as in query_calib.py."""
    return int(hp.ang2pix(32, ra_c, dec_c, lonlat=True))


def apply_calib(list, ra_c, dec_c):
    """Return (calib_g, calib_r, calib_i) for the pixel containing (ra_c, dec_c)."""
    healpix_index = find_healpix(ra_c, dec_c)
    rows = np.where(list["# id"] == healpix_index)[0]
    if len(rows) == 0:
        raise KeyError(f"no calibration entry for nside=32 pixel {healpix_index} "
                       f"(RA {ra_c}, Dec {dec_c})")
    number = rows[0]
    calib_r = list["r"][number]
    calib_g = list["g"][number]
    calib_i = list["i"][number]
    if healpix_index in SKIP_PIXELS:
        calib_i = 0.0  # bad i-band value: no i offset for this pixel
    for name, val in (("g", calib_g), ("r", calib_r), ("i", calib_i)):
        if abs(val) > 1.0:
            warnings.warn(f"calibration {name} = {val} mag for pixel {healpix_index} "
                          "looks invalid; applied as in query_calib.py")
    return calib_g, calib_r, calib_i


def apply_calibration(dl, ra, dec):
    """Add the pixel calibration to the raw magnitudes and to gmag0, rmag0, imag0.

    The raw magnitudes are what the morphocloud classifier reads (via to_raw), so
    the classifier sees calibrated input. Missing values (MAG_SENT = 99.0) are left
    as they are. The dereddened columns get the same offset:
    query_calib.py: gmag0 = gmag + calib_g - R_g*ebv.
    """
    calib_g, calib_r, calib_i = apply_calib(list_calib, ra, dec)
    dl = dl.copy()
    for band, off in (("g", calib_g), ("r", calib_r), ("i", calib_i)):
        raw = dl[f"{band}mag"].astype(float)
        valid = raw < MAG_SENT
        dl[f"{band}mag"] = raw.where(~valid, raw + off)
        dl[f"{band}mag0"] = dl[f"{band}mag0"] + off
    return dl


@lru_cache(maxsize=8)
def _labelled(ra, dec, radius, gmax):
    """Fetch + calibrate + classify once per cone; the stars and galaxies calls share it."""
    dl = fetch(ra, dec, radius, rmax=gmax)
    dl = dl[dl["brickuniq"].map({"t": True, "f": False, True: True, False: False}).astype(bool)]
    if len(dl) == 0:
        return None
    dl = apply_calibration(dl, ra, dec)
    return classify(dl)


def query(profile, ra, dec, radius, gmax, stars=True, galaxies=False):
    labelled = _labelled(float(ra), float(dec), float(radius), float(gmax))
    if labelled is None:
        empty = np.array([])
        return (empty, empty) if (stars and galaxies) else empty

    star_tab = labelled[labelled["STAR_LEAK1"]].reset_index(drop=True).to_records(index=False)
    gal_tab = labelled[~labelled["STAR_LEAK1"]].reset_index(drop=True).to_records(index=False)

    # return numpy structured arrays, as query_dl did (plot code relies on this)
    if stars and galaxies:
        return star_tab, gal_tab
    if stars:
        return star_tab
    if galaxies:
        return gal_tab
    return None
