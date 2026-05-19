import numpy as np
from astropy.io import fits
from scipy.signal import medfilt
from scipy.ndimage import gaussian_filter1d
import os
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d
import pandas as pd
from astropy.table import Table
import glob

import numpy as np
from scipy.ndimage import median_filter, gaussian_filter1d

def normalize_spectrum(flux, kernel=3, method='median', sigma=2):
    """
    Normalize the spectrum by dividing by a smoothed continuum.
    
    Parameters:
    flux: 1D numpy array
        The input flux spectrum to be normalized.
    kernel: int, optional (default=101)
        The size of the kernel for smoothing (only used if method='median').
    method: str, optional (default='median')
        The smoothing method to use: 'median' for median filter, 'gaussian' for Gaussian filter.
    sigma: float, optional (default=2)
        The standard deviation for Gaussian smoothing (only used if method='gaussian').

    Returns:
    flux_norm: 1D numpy array
        The normalized spectrum.
    cont: 1D numpy array
        The smoothed continuum used for normalization.

    NOTE: For keck_lris_red kernel should be higher, over 51
    """
    
    # Check for NaN or Inf values and replace them with the median of the flux
    flux = np.nan_to_num(flux, nan=np.nanmedian(flux), posinf=np.nanmedian(flux), neginf=np.nanmedian(flux))
    
    # Apply smoothing based on the chosen method
    if method == 'median':
        cont = median_filter(flux, size=kernel)
        #cont = medfit(flux, kernel)
    elif method == 'gaussian':
        cont = gaussian_filter1d(flux, sigma=sigma)
    else:
        raise ValueError("Unknown method: choose 'median' or 'gaussian'.")
    
    # Normalize the flux by the smoothed continuum
    flux_norm = flux / cont
    
    return flux_norm, cont
    
# -------------------------------------------------
# read spec1d
# -------------------------------------------------

def read_spec1d(filename, wave_start=None, wave_end=None,tag=None):
    """
    filename: str,
    path to your spec1d.*fits,like : /Volumes/PortableSSD/new_program/DA/J0353 0956/keck_lris_red_A/Science/spec1d_LR.20201015.55591J03530956_LRISr_20201015T152631.229.fits

    wave_start: int/float
    wave_end:   int/float
    
    
    """
    if tag=='coadd':
        with fits.open(filename) as hdu:
            data = hdu[1].data
        
            wave = data["wave"]
            flux = data["flux"]
            ivar = data["ivar"]
    else:   
        txtfile = filename.replace(".fits", ".txt")
        if not os.path.exists(txtfile):
            print("No txt:", txtfile)
    
        tab = Table.read(txtfile, format="ascii")
        s2n = np.array(tab['col8'][1:], dtype=float)#choose the highest s2n,it's usually stored at the column 8 in spec1d*.txt
        idx = np.argmax(s2n)+1
        with fits.open(filename) as hdu:
            data = hdu[idx].data
            
            wave = data["OPT_WAVE"]
            flux = data["OPT_FLAM"]
            ivar = data["OPT_COUNTS_IVAR"]

    # error
    err = np.zeros_like(flux)

    good = ivar > 0
    err[good] = 1.0 / np.sqrt(ivar[good])
    err[~good] = np.inf

    # wavelength mask
    mask = np.ones_like(wave, dtype=bool)

    if wave_start is not None:
        mask &= wave > wave_start

    if wave_end is not None:
        mask &= wave < wave_end

    wave = wave[mask]
    flux = flux[mask]
    err  = err[mask]

    mask_2 = np.isfinite(wave) & np.isfinite(flux)


    return wave[mask_2], flux[mask_2], err[mask_2]


# -------------------------------------------------
# cosmic ray removal
# -------------------------------------------------

def remove_cosmic(flux, kernel=101, sigma=3):

    smooth = medfilt(flux, kernel)

    resid = flux - smooth
    std = np.std(resid)

    mask = np.abs(resid) < sigma * std

    clean = flux.copy()
    clean[~mask] = smooth[~mask]

    return clean

def remove_cosmic_2(flux, bin_size=100, sigma_threshold=5):
    # 确定总数据点数
    n = len(flux)
    
    # 初始化清理后的 flux
    clean = flux.copy()
    
    # 迭代每一个 bin
    for i in range(0, n, bin_size):
        # 选择当前 bin 的数据
        bin_flux = flux[i:i+bin_size]
        
        # 计算 bin 的标准差
        bin_std = np.std(bin_flux)
        
        # 计算 bin 内的残差（离均值的偏差）
        residual = bin_flux - np.median(bin_flux)
        
        # 创建一个 mask，标记离中位数超过 5 倍标准差的点
        mask = np.abs(residual) < sigma_threshold * bin_std
        
        # 对超出标准差范围的数据点用当前 bin 的中位数替代
        clean[i:i+bin_size] = np.where(mask, bin_flux, np.median(bin_flux))
    
    return clean

# -------------------------------------------------
# match spectral resolution
# -------------------------------------------------

def match_resolution(wave, flux, sigma_pix):

    return gaussian_filter1d(flux, sigma_pix)


# -------------------------------------------------
# detect overlap
# -------------------------------------------------

def find_overlap(wb, wr):

    overlap_min = max(wb.min(), wr.min())
    overlap_max = min(wb.max(), wr.max())

    if overlap_min >= overlap_max:
        return None

    return overlap_min, overlap_max


# -------------------------------------------------
# robust scaling
# -------------------------------------------------

def robust_scale(wb, fb, wr, fr, overlap):

    if overlap is None:
        return 1.0

    overlap_min, overlap_max = overlap

    mb = (wb > overlap_min) & (wb < overlap_max)
    mr = (wr > overlap_min) & (wr < overlap_max)

    if mb.sum() < 20 or mr.sum() < 20:
        return 1.0

    fb2 = fb[mb]
    fr2 = fr[mr]

    # remove extreme outliers
    fb2 = sigma_clip(fb2)
    fr2 = sigma_clip(fr2)

    dwb = np.gradient(wb[mb])
    dwr = np.gradient(wr[mr])

    bonorm = np.sum(fb2 * dwb[:len(fb2)]) / np.sum(dwb[:len(fb2)])
    ronorm = np.sum(fr2 * dwr[:len(fr2)]) / np.sum(dwr[:len(fr2)])

    if ronorm == 0:
        return 1.0

    scale = bonorm / ronorm

    if scale < 0.1 or scale > 10:
        scale = 1.0

    return scale


# -------------------------------------------------
# sigma clipping
# -------------------------------------------------

def sigma_clip(data, nsig=3):

    med = np.median(data)
    std = np.std(data)

    mask = np.abs(data - med) < nsig * std

    return data[mask]


# -------------------------------------------------
# weighted merge in overlap
# -------------------------------------------------

def weighted_merge(wb, fb, wr, fr, overlap):

    overlap_min, overlap_max = overlap

    w_common = np.linspace(overlap_min, overlap_max, 500)

    fb_interp = np.interp(w_common, wb, fb)
    fr_interp = np.interp(w_common, wr, fr)

    weight = np.linspace(0, 1, len(w_common))

    flux = (1 - weight) * fb_interp + weight * fr_interp

    return w_common, flux


# -------------------------------------------------
# main connect
# -------------------------------------------------

def lris_connect(blue_file, red_file,Normalized=None,wave_end=7000):

    print("Reading spectra")

    wb, fb, eb = read_spec1d(blue_file,wave_start=4000,wave_end=5600)
    wr, fr, er = read_spec1d(red_file,wave_start=5800,wave_end=wave_end)
    
    #fb-=fb.min()
    #fr-=fr.min()
    print("Removing cosmic rays")

    fb = remove_cosmic(fb,kernel=41)
    fr = remove_cosmic(fr,kernel=21)
    
    if Normalized:
        fb,_=normalize_spectrum(fb,kernel=101)
        fr,_=normalize_spectrum(fr,kernel=101)
        #fb,_=normalize_spectrum(fb,method='gaussian',sigma=30)
        #fr,_=normalize_spectrum(fr,method='gaussian',sigma=30)



    #print("Matching resolution")

    #fb = match_resolution(wb, fb, sigma_pix=1.5)

    print("Finding overlap")

    overlap = find_overlap(wb, wr)

    print("Overlap =", overlap)

    print("Computing scale")

    scale = robust_scale(wb, fb, wr, fr, overlap)

    print("Scale =", scale)

    fr *= scale

    if overlap is None:

        attach = (wb.max() + wr.min()) / 2

        print("No overlap -> attach =", attach)

        mb = wb < attach
        mr = wr >= attach

        wave = np.concatenate([wb[mb], wr[mr]])
        flux = np.concatenate([fb[mb], fr[mr]])

        return wave, flux

    overlap_min, overlap_max = overlap

    print("Weighted merge in overlap")

    w_common, f_common = weighted_merge(wb, fb, wr, fr, overlap)

    mb = wb < overlap_min
    mr = wr > overlap_max

    wave = np.concatenate([wb[mb], w_common, wr[mr]])
    flux = np.concatenate([fb[mb], f_common, fr[mr]])

    order = np.argsort(wave)

    return wave[order], flux[order]


# -------------------------------------------------
# save
# -------------------------------------------------

def save_spectrum(outfile, wave, flux):

    data = np.column_stack([wave, flux])

    np.savetxt(outfile, data, delimiter=",",fmt="%.6f")

    print("Saved ->", outfile)


