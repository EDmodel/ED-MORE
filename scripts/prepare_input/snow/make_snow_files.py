#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""make_snow_files.py -- write ED-MORE's two snow data files (format 1) from their published sources.
This is how data/snow/snow_grain_growth_fz06.txt and data/snow/snow_optics_wb08.txt, the defaults of
[ground_surface_layer.water].grain_growth_file and .snow_optics_file, were built; rerun it to rebuild them.
docs/science/ground_surface_layers.md §2 gives the laws that read them, and each file's header gives
its format, so every file this tool writes is its own template.

Inputs:
  * Flanner and Zender (2006)'s fit of dry snow's grain growth, as CESM distributes it for CLM's SNICAR
    (snicar_drdt_bst_fit_60_c070416.nc), and the solar spectrum's weights at SNICAR's 480 wavelengths
    (snicar_optics_480bnd_c012422.nc, 51 MB), both from CESM's input data:
      BASE=https://svn-ccsm-inputdata.cgd.ucar.edu/trunk/inputdata/lnd/clm2/snicardata
      curl -O $BASE/snicar_drdt_bst_fit_60_c070416.nc
      curl -O $BASE/snicar_optics_480bnd_c012422.nc
  * Warren and Brandt (2008)'s optical constants of ice, the ASCII table of their compilation:
      curl -O https://atmos.uw.edu/ice_optical_constants/IOP_2008_ASCIItable.dat

Usage (the default files):
  python make_snow_files.py snicar_drdt_bst_fit_60_c070416.nc snicar_optics_480bnd_c012422.nc \\
      IOP_2008_ASCIItable.dat --out ../../../data/snow

The grain growth file carries the fit's three parameters over its grid of temperature, temperature
gradient and density in SI units, for the rate law CLM5 takes (Lawrence et al. 2018, eq. 2.3.73), and
the radius the fit starts from, r0 = 54.5 micrometres (a specific surface area of 60 m2/kg; Flanner
et al. 2007), read from the source file's description. The source file's unit attributes are not
the fit's: CLM reads tau in micrometres and the rate in micrometres per hour, as Flanner and Zender
(2006) give them, and so does this tool. The optics file carries, at each of SNICAR's 480 wavelengths, ice's absorption index
(the imaginary part of its refractive index, Warren and Brandt's, interpolated in log-log) and the
sunlight's share there, for a direct beam and for diffuse light under a mid-latitude winter sky
(SNICAR's default). Dependencies: numpy + netCDF4.
"""
import argparse
import os

import netCDF4
import numpy as np

MICRO = 1.0e-6     # [m per micrometre]
HOUR = 3600.0      # [s per hour]
SKY = 'mlw'        # SNICAR's mid-latitude winter atmosphere, CLM's default


def grain_growth(path):
    """The fit's grid and parameters, in SI: temperature [K], gradient [K/m], density [kg/m3]; tau [m],
    kappa [-] and the rate at the initial radius [m/s], indexed (temperature, gradient, density); and
    the initial radius r0 [m] the file's description gives."""
    d = netCDF4.Dataset(path)
    desc = d.getncattr('description')
    r0_um = float(desc.split('r_e0=')[1].split('um')[0])
    temp = np.asarray(d['T'][:], dtype=float)
    grad = np.asarray(d['dTdz'][:], dtype=float)
    dens = np.asarray(d['sno_dns'][:], dtype=float)
    tau = np.asarray(d['tau'][:], dtype=float) * MICRO
    kappa = np.asarray(d['kappa'][:], dtype=float)
    rate = np.asarray(d['drdsdt0'][:], dtype=float) * MICRO / HOUR
    if tau.shape != (temp.size, grad.size, dens.size):
        raise SystemExit(f'{path}: tau is {tau.shape}, not (T, dTdz, sno_dns)')
    return r0_um * MICRO, temp, grad, dens, tau, kappa, rate


def write_grain_growth(out, src, r0, temp, grad, dens, tau, kappa, rate):
    with open(out, 'w') as f:
        f.write('# ED-MORE snow grain growth file, format 1: dry snow\'s grain growth, Flanner and Zender (2006),\n')
        f.write('#   dr/dt = rate0 * (tau / (r - r0 + tau))**(1 / kappa)\n')
        f.write('# r the grains\' effective radius [m], r0 the radius the fit starts from [m]; tau [m], kappa [-] and\n')
        f.write('# rate0 [m/s] fitted at each temperature [K], temperature gradient [K/m] and snow density [kg/m3].\n')
        f.write(f'# Source: {os.path.basename(src)} (CESM input data, lnd/clm2/snicardata), converted to SI\n')
        f.write('# by scripts/prepare_input/snow/make_snow_files.py. Then, after this header:\n')
        f.write('#   the counts of temperatures, gradients and densities; r0; the temperatures; the gradients;\n')
        f.write('#   the densities; and one row "tau kappa rate0" per point, density fastest, temperature slowest.\n')
        f.write(f'{temp.size} {grad.size} {dens.size}\n')
        f.write(f'{r0:.6e}\n')
        for axis in (temp, grad, dens):
            f.write(' '.join(f'{x:.6g}' for x in axis) + '\n')
        for i in range(temp.size):
            for j in range(grad.size):
                for k in range(dens.size):
                    f.write(f'{tau[i, j, k]:.8e} {kappa[i, j, k]:.8e} {rate[i, j, k]:.8e}\n')


def optics(snicar, wb):
    """SNICAR's wavelengths [m] and its direct and diffuse weights; ice's absorption index there."""
    d = netCDF4.Dataset(snicar)
    wvl = np.asarray(d['wvl'][:], dtype=float) * MICRO
    w_dir = np.asarray(d[f'flx_wgt_dir480_{SKY}'][:], dtype=float)
    w_dif = np.asarray(d[f'flx_wgt_dif480_{SKY}'][:], dtype=float)
    table = np.loadtxt(wb)
    lam, m_im = table[:, 0] * MICRO, table[:, 2]
    if not (np.all(np.diff(lam) > 0) and lam[0] <= wvl[0] and lam[-1] >= wvl[-1]):
        raise SystemExit(f'{wb}: its wavelengths do not rise through SNICAR\'s range')
    m_im_at = np.exp(np.interp(np.log(wvl), np.log(lam), np.log(m_im)))
    return wvl, m_im_at, w_dir / w_dir.sum(), w_dif / w_dif.sum()


def write_optics(out, snicar, wb, wvl, m_im, w_dir, w_dif):
    with open(out, 'w') as f:
        f.write('# ED-MORE snow optics file, format 1: at each wavelength, ice\'s absorption index and the\n')
        f.write('# sunlight\'s share there, for a direct beam and for diffuse light (each summing to one), which\n')
        f.write('# the snow albedo law integrates over each band.\n')
        f.write(f'# Sources: ice, Warren and Brandt (2008), {os.path.basename(wb)}, interpolated in log-log;\n')
        f.write(f'# sunlight, {os.path.basename(snicar)} (CESM input data, lnd/clm2/snicardata), its\n')
        f.write(f'# flx_wgt_dir480_{SKY} and flx_wgt_dif480_{SKY} (mid-latitude winter); written by\n')
        f.write('# scripts/prepare_input/snow/make_snow_files.py. Then, after this header: the count of\n')
        f.write('# wavelengths, and one row "wavelength [m] index [-] direct [-] diffuse [-]" each, rising.\n')
        f.write(f'{wvl.size}\n')
        for row in zip(wvl, m_im, w_dir, w_dif):
            f.write(' '.join(f'{x:.8e}' for x in row) + '\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('growth', help='snicar_drdt_bst_fit_60_c070416.nc')
    ap.add_argument('snicar', help='snicar_optics_480bnd_c012422.nc')
    ap.add_argument('ice', help='Warren and Brandt (2008) IOP_2008_ASCIItable.dat')
    ap.add_argument('--out', default='.', help='the folder to write the two files into')
    a = ap.parse_args()
    write_grain_growth(os.path.join(a.out, 'snow_grain_growth_fz06.txt'), a.growth, *grain_growth(a.growth))
    write_optics(os.path.join(a.out, 'snow_optics_wb08.txt'), a.snicar, a.ice, *optics(a.snicar, a.ice))


if __name__ == '__main__':
    main()
