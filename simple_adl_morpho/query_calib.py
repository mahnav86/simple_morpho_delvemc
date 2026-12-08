#!/usr/bin/env python
"""
Generic python script.

Modified for DELVE-MC by 
Mahdieh Navabi
"""
__author__ = "Sidney Mau"
import os

import pandas as pd
import numpy as np
import healpy as hp
from astropy.table import Table
from dl import queryClient as qc

#-------------------------------------------------------------------------------

# DES Redenning coefficients

#R_u = 3.9631
R_g = 3.1863
R_r = 2.1401
R_i = 1.5690
R_z = 1.196
R_y = 1.048 

def find_healpix(ra_c,dec_c):
    # Define the Nside parameter
    nside = 32
    # Convert RA and Dec to radians
    ra = np.deg2rad(ra_c)  # Replace ra_deg with your RA in degrees
    dec = np.deg2rad(dec_c)  # Replace dec_deg with your Dec in degrees
    # Convert RA and Dec to theta and phi
    theta = np.pi/2 - dec  # theta is the polar angle
    phi = ra  # phi is the azimuthal angle
    # Get the HEALPix pixel index
    pix_index = hp.ang2pix(nside, theta, phi, nest=False)
    print(f"The HEALPix pixel index is: {pix_index}")
    return pix_index

# Define the calibration function
def apply_calib(list, ra_c, dec_c):
    healpix_index = find_healpix(ra_c,dec_c)
    number = np.where(list['# id']==healpix_index)[0][0]
    # Define calibration values
    calib_r = list['r'][number]
    calib_g = list['g'][number]
    calib_i = list['i'][number]
    return calib_g, calib_r, calib_i

# Define the main path
CALIB_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calibration', 'table_calibration.csv')
list_calib = pd.read_csv(CALIB_FILE)



#--------------------------------------------------------------------------------

def query(profile, ra, dec, radius, gmax, stars=True, galaxies=True):
    """Return data queried from datalab
    Parameters
    ----------
    profile : Profile for data lab query [str]
    ra      : Right Ascension [deg]
    dec     : Declination [deg]
    radius  : radius around (ra, dec) [deg]

    Returns
    -------
    data : numpy recarray of data
    """

    calib_g, calib_r, calib_i = apply_calib(list_calib, ra, dec)

    qc.set_profile(profile)


    sql_stars = f'''
        SELECT ra,
               dec,
               gmag,
               (gmag+{calib_g}-{R_g}*ebv) AS gmag0,
               gerr,
               rmag,
               (rmag+{calib_r}-{R_r}*ebv) AS rmag0,
               rerr,
               imag,
               (imag+{calib_i}-{R_i}*ebv) AS imag0,
               ierr,
               ebv,
               ndetg,
               ndetr,
               chi,
               prob,
               sharp,
               brickuniq,
               nalfdetiter
        FROM delvemc_y4t2.object 
        WHERE q3c_radial_query(ra,dec,{ra},{dec},{radius})
              AND brickuniq = 1
              AND imag < 23.5
              AND ndetg > 2
              AND ndetr > 2
              AND abs(gmag-{R_g}*ebv - rmag-{R_r}*ebv) < 1.2 
              AND prob >0.35
              AND abs(sharp) < 0.8
    '''
            #   AND chi < 2.5
 
    sql_galaxies = f'''
        SELECT ra,
               dec,
               gmag,
               (gmag+{calib_g}-{R_g}*ebv) AS gmag0,
               gerr,
               rmag,
               (rmag+{calib_r}-{R_r}*ebv) AS rmag0,
               rerr,
               imag,
               (imag+{calib_i}-{R_i}*ebv) AS imag0,
               ierr,
               ebv,
               ndetg,
               ndetr,
               chi,
               prob,
               sharp,
               brickuniq
        FROM delvemc_y4t2.object
        WHERE q3c_radial_query(ra,dec,{ra},{dec},{radius})
              AND brickuniq = 1
              AND imag < 23.5
              AND ndetg > 2
              AND ndetr > 2
              AND abs(gmag-{R_g}*ebv - rmag-{R_r}*ebv) < 1.2
              AND prob < 0.35
              AND abs(sharp)> 0.8
    '''
                #  AND chi>5


    if stars:
        query_stars = qc.query(sql=sql_stars,fmt='structarray')
    if galaxies:
        query_galaxies = qc.query(sql=sql_galaxies,fmt='structarray')


    if stars and not galaxies:
        return(query_stars)
    elif not stars and galaxies:
        return(query_galaxies)
    elif stars and galaxies:
        return(query_stars, query_galaxies)
    else:
        return(None)

#-------------------------------------------------------------------------------

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',type=str,required=False,
                        help='Profile for data lab query [str]')
    parser.add_argument('--ra',type=float,required=True,
                        help='Right Ascension of target position [deg]')
    parser.add_argument('--dec',type=float,required=True,
                        help='Declination of target position [deg]')
    parser.add_argument('--radius',type=float,default=1.0,
                        help='Radius around target position [deg]')
    parser.add_argument('--gmax',type=float,default=24,
                        help='Maximum g-band magnitude [mag]')
    args = parser.parse_args()
    data = query(args.profile, args.ra, args.dec, args.radius, args.gmax)

