"""
Reusable LRIS/PypeIt reduction helpers.

This module collects repeated utility functions from:
    - coadd.py
    - LRIS_br_connect_v1.py
    - match_flux_calib_tellfit.py
    - senstivity_tellfit_production.py

The original scripts can stay as runnable notebooks/scripts.  New code can
import from this file instead of copying helpers such as `write_coadd1d`,
`run_flux_calib`, `get_best_obj_and_snr`, or `lris_connect`.
"""

from __future__ import annotations

import glob
import os
import subprocess
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np
from astropy.io import fits
from astropy.table import Table
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.signal import medfilt


class Spec1DTools:
    """Helpers for reading PypeIt spec1d products and choosing objects."""

    @staticmethod
    def run(cmd: Sequence[str], cwd: str | Path | None = None) -> None:
        """Print and run a shell command with `subprocess.run(check=True)`."""

        cmd = [str(c) for c in cmd]
        print("[RUN]", " ".join(cmd))
        subprocess.run(cmd, cwd=cwd, check=True)

    @staticmethod
    def get_best_obj_and_snr(
        specfile: str | Path,
        min_snr: float = 0.0,
        max_fwhm: float | None = 2.5,
    ) -> tuple[str | None, float]:
        """
        Return the best PypeIt `obj_id` and S/N from the matching spec1d txt file.

        PypeIt writes a `spec1d*.txt` summary next to each `spec1d*.fits`.
        In the current LRIS workflow, `col3` stores the object id, `col8`
        stores S/N, and `col7` stores the fitted FWHM.
        """

        txt = str(specfile).replace(".fits", ".txt")

        if not os.path.exists(txt):
            return None, -np.inf

        tab = Table.read(txt, format="ascii")
        data = tab[1:]  # skip the table/header-like first row

        obj_id = np.array(data["col3"])
        s2n = np.array(data["col8"], dtype=float)

        good = np.isfinite(s2n) & (s2n > min_snr)

        if max_fwhm is not None and "col7" in data.colnames:
            opt_fwhm = np.array(data["col7"], dtype=float)
            good &= opt_fwhm < max_fwhm

        if np.sum(good) == 0:
            return None, -np.inf

        idx = np.argmax(s2n[good])
        return obj_id[good][idx], float(s2n[good][idx])

    @staticmethod
    def get_objects_in_txt(
        specfile: str | Path,
        min_snr: float = 0.0,
        max_fwhm: float | None = None,
    ) -> list[tuple[str, float]]:
        """
        Return all valid `(obj_id, snr)` rows from the matching spec1d txt file.

        This is useful when a file's highest-S/N object is not the same object
        selected in most other exposures.  In that case the coadd can still use
        the majority object id if it exists in this exposure.
        """

        txt = str(specfile).replace(".fits", ".txt")

        if not os.path.exists(txt):
            return []

        tab = Table.read(txt, format="ascii")
        data = tab[1:]

        obj_id = np.array(data["col3"])
        s2n = np.array(data["col8"], dtype=float)
        good = np.isfinite(s2n) & (s2n > min_snr)

        if max_fwhm is not None and "col7" in data.colnames:
            opt_fwhm = np.array(data["col7"], dtype=float)
            good &= opt_fwhm < max_fwhm

        rows = zip(obj_id[good], s2n[good])
        return [(str(obj), float(snr)) for obj, snr in rows]

    @staticmethod
    def get_best_obj_in_txt(
        specfile: str | Path,
        min_snr: float = 0.0,
        max_fwhm: float | None = None,
    ) -> str | None:
        """Return only the best `obj_id` from a spec1d txt summary."""

        obj_id, _ = Spec1DTools.get_best_obj_and_snr(
            specfile,
            min_snr=min_snr,
            max_fwhm=max_fwhm,
        )
        return obj_id

    @staticmethod
    def get_slit(obj_id: str | None) -> str | None:
        """Extract the slit id from a PypeIt object id such as OBJ-SLITxxxx-DET."""

        if obj_id is None:
            return None

        try:
            return obj_id.split("-")[1]
        except (AttributeError, IndexError):
            return None

    @staticmethod
    def select_best_exposure(
        spec_files: Iterable[str | Path],
        min_snr: float = 0.0,
        max_fwhm: float | None = 2.5,
    ) -> tuple[str | None, str | None, float]:
        """Select the spec1d exposure with the highest valid S/N."""

        best_file, best_obj, best_snr = None, None, -np.inf

        for specfile in spec_files:
            obj_id, snr = Spec1DTools.get_best_obj_and_snr(
                specfile,
                min_snr=min_snr,
                max_fwhm=max_fwhm,
            )
            if snr > best_snr:
                best_file = str(specfile)
                best_obj = obj_id
                best_snr = snr

        return best_file, best_obj, best_snr

    @staticmethod
    def read_spec1d(
        filename: str | Path,
        wave_start: float | None = None,
        wave_end: float | None = None,
        tag: str | None = None,
        max_fwhm: float | None = None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Read a PypeIt spec1d FITS file.

        For normal `spec1d*.fits` files, the method uses the matching txt
        summary to choose the highest-S/N object extension.  For coadded files,
        pass `tag="coadd"` to read `wave`, `flux`, and `ivar` from extension 1.
        """

        filename = str(filename)

        if tag == "coadd":
            with fits.open(filename) as hdu:
                data = hdu[1].data
                wave = data["wave"]
                flux = data["flux"]
                ivar = data["ivar"]
        else:
            txtfile = filename.replace(".fits", ".txt")
            if not os.path.exists(txtfile):
                raise FileNotFoundError(f"No txt summary found: {txtfile}")

            tab = Table.read(txtfile, format="ascii")
            data = tab[1:]
            s2n = np.array(data["col8"], dtype=float)
            good = np.isfinite(s2n) & (s2n > 0)

            if max_fwhm is not None and "col7" in data.colnames:
                opt_fwhm = np.array(data["col7"], dtype=float)
                good &= opt_fwhm < max_fwhm

            if np.sum(good) == 0:
                raise ValueError(f"No valid object found in {txtfile}")

            idx = np.arange(len(data))[good][np.argmax(s2n[good])] + 1

            with fits.open(filename) as hdu:
                data = hdu[idx].data
                wave = data["OPT_WAVE"]
                flux = data["OPT_FLAM"]
                ivar = data["OPT_COUNTS_IVAR"]

        err = np.zeros_like(flux)
        good_ivar = ivar > 0
        err[good_ivar] = 1.0 / np.sqrt(ivar[good_ivar])
        err[~good_ivar] = np.inf

        mask = np.ones_like(wave, dtype=bool)

        if wave_start is not None:
            mask &= wave > wave_start

        if wave_end is not None:
            mask &= wave < wave_end

        mask &= np.isfinite(wave) & np.isfinite(flux)

        return wave[mask], flux[mask], err[mask]

    @staticmethod
    def normalize_spectrum(
        flux: np.ndarray,
        kernel: int = 3,
        method: str = "median",
        sigma: float = 2,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Normalize flux by a smoothed continuum."""

        fill = np.nanmedian(flux)
        flux = np.nan_to_num(flux, nan=fill, posinf=fill, neginf=fill)

        if method == "median":
            cont = median_filter(flux, size=kernel)
        elif method == "gaussian":
            cont = gaussian_filter1d(flux, sigma=sigma)
        else:
            raise ValueError("Unknown method: choose 'median' or 'gaussian'.")

        return flux / cont, cont

    @staticmethod
    def remove_cosmic(
        flux: np.ndarray,
        kernel: int = 101,
        sigma: float = 3,
    ) -> np.ndarray:
        """Replace strong deviations from a median-filtered spectrum."""

        smooth = medfilt(flux, kernel)
        resid = flux - smooth
        std = np.std(resid)
        mask = np.abs(resid) < sigma * std
        clean = flux.copy()
        clean[~mask] = smooth[~mask]
        return clean

    @staticmethod
    def remove_cosmic_binned(
        flux: np.ndarray,
        bin_size: int = 100,
        sigma_threshold: float = 5,
    ) -> np.ndarray:
        """Simple binned cosmic-ray rejection using the median per bin."""

        clean = flux.copy()

        for i in range(0, len(flux), bin_size):
            bin_flux = flux[i : i + bin_size]
            bin_std = np.std(bin_flux)
            residual = bin_flux - np.median(bin_flux)
            mask = np.abs(residual) < sigma_threshold * bin_std
            clean[i : i + bin_size] = np.where(mask, bin_flux, np.median(bin_flux))

        return clean

    @staticmethod
    def match_resolution(flux: np.ndarray, sigma_pix: float) -> np.ndarray:
        """Smooth a spectrum to approximately match a lower resolution."""

        return gaussian_filter1d(flux, sigma_pix)

    @staticmethod
    def save_spectrum(outfile: str | Path, wave: np.ndarray, flux: np.ndarray) -> None:
        """Save two-column wavelength/flux spectrum as CSV-style text."""

        data = np.column_stack([wave, flux])
        np.savetxt(outfile, data, delimiter=",", fmt="%.6f")
        print("Saved ->", outfile)



    @staticmethod
    def get_arm(header):
        """
        Infer the LRIS arm from the PypeIt spectrograph keyword.
    
        Parameters
        ----------
        header : astropy.io.fits.Header
            FITS header from a PypeIt product.
    
        Returns
        -------
        str
            "blue" if the header looks like an LRIS blue-arm setup,
            "red" if it looks like an LRIS red-arm setup, otherwise "unknown".
        """
        inst = header.get("PYP_SPEC", "").upper()
        if "BLUE" in inst:
            return "blue"
        elif "RED" in inst:
            return "red"
        return "unknown"

    @staticmethod
    def wavelength_mask(wave, band):
        """
        Build a wavelength mask for the useful LRIS wavelength range.
    
        The default ranges are empirical cuts used by this reduction workflow:
        blue-arm spectra are kept from 3500-5600 Angstrom, and red-arm spectra are
        kept from 5800-9000 Angstrom.  Unknown bands are left unmasked.
    
        Parameters
        ----------
        wave : numpy.ndarray
            Wavelength array.
        band : str
            Spectral arm, usually "blue" or "red".
    
        Returns
        -------
        numpy.ndarray
            Boolean mask with the same shape as `wave`.
        """
        if band == "blue":
            return (wave >= 3500) & (wave <= 5600)
        elif band == "red":
            return (wave >= 5800) & (wave <= 9000)
        return np.ones_like(wave, dtype=bool)

    @staticmethod
    def get_setup_key_blue(header):
        """
        Build a compact setup identifier for LRIS blue-arm spectra.
    
        The returned tuple is used to compare science and standard-star setups.
        For the blue arm, the disperser is usually stored as `GRISNAME`; if that
        keyword is missing, the function falls back to `DISPNAME`.  The remaining
        entries describe the dichroic, slit/decker, and detector binning.
    
        Parameters
        ----------
        header : astropy.io.fits.Header
            FITS header containing LRIS/PypeIt setup keywords.
    
        Returns
        -------
        tuple[str, str, str, str]
            `(grism, dichroic, slit, binning)` with whitespace stripped.
        """
        def clean(x):
            return str(x).strip() if x is not None else ""
    
        return (
            clean(header.get("GRISNAME") or header.get("DISPNAME")),
            clean(header.get("DICHNAME") or header.get("DICHROIC")),
            clean(header.get("SLITNAME") or header.get("DECKER")),
            clean(header.get("BINNING")),
        )

    @staticmethod
    def get_setup_key_red(header):
        """
        Build a compact setup identifier for LRIS red-arm spectra.
    
        This is the red-arm version of `get_setup_key`.  The main difference is
        that red-arm gratings are usually stored as `GRASNAME`; if that keyword is
        missing, the function falls back to `DISPNAME`.
    
        Parameters
        ----------
        header : astropy.io.fits.Header
            FITS header containing LRIS/PypeIt setup keywords.
    
        Returns
        -------
        tuple[str, str, str, str]
            `(grating, dichroic, slit, binning)` with whitespace stripped.
        """
        def clean(x):
            return str(x).strip() if x is not None else ""
    
        return (
            clean(header.get("GRASNAME") or header.get("DISPNAME")),
            clean(header.get("DICHNAME") or header.get("DICHROIC")),
            clean(header.get("SLITNAME") or header.get("DECKER")),
            clean(header.get("BINNING")),
        )

    @staticmethod
    def process_sensfunc(file):
        hdul = fits.open(file)
        hdr = hdul[0].header
        tbl = hdul["SENS"].data
    
        wave = tbl["SENS_WAVE"][0]
        zp = tbl["SENS_ZEROPOINT"][0]
        zpf = tbl["SENS_ZEROPOINT_FIT"][0]
    
        residual = zp - zpf
    
        band = Spec1DTools.get_arm(hdr)
        mask = Spec1DTools.wavelength_mask(wave, band)
    
        std_res = np.nanstd(residual[mask])
    
        if band == "blue":
            setup = Spec1DTools.get_setup_key_blue(hdr)
        else:
            setup = Spec1DTools.get_setup_key_red(hdr)
    
        return std_res, setup




class PypeItWorkflow:
    """Writers and runners for common PypeIt sensfunc/flux/coadd/tellfit steps."""

    @staticmethod
    def match_sensfunc(sci_row, df_std):
        """
        Match science setup information to the best standard-star sensfunc rows.

        The score follows the previous empirical rule:
        setup and arm must match, then candidates are ranked by date difference,
        airmass difference, and standard sensfunc residual quality.
        """

        best_list = []

        for setup in ["setup_blue", "setup_red"]:
            arm = "blue" if setup == "setup_blue" else "red"

            mask = (
                df_std["setup"].apply(lambda x: x[:3] == sci_row[setup][:3])
            ) & (df_std["arm"] == arm)

            candidates = df_std[mask].copy()

            if len(candidates) == 0:
                return None

            candidates["dt"] = np.abs(candidates["mjd"] - sci_row["mjd"])
            candidates["da"] = np.abs(candidates["airmass"] - sci_row["airmass"])
            candidates["q"] = candidates["std_res"]
            candidates["score"] = (
                0.5 * candidates["dt"]
                + 2.0 * candidates["da"]
                + 15.0 * candidates["q"]
            )

            best_list.append(candidates.sort_values("score").iloc[0])

        return best_list

    @staticmethod
    def write_sens_par(path: str | Path) -> Path:
        """Write a stable LRIS standard-star sensfunc parameter file.To acquire smoother or rougher sensfunc curve,adjust the parameters in sensfunc.par"""

        path = Path(path)
        lines = [
            "[sensfunc]",
            #"extr = BOX",
            #"polyorder = 5",
            "extrap_blu = 200.0",
            "extrap_red = 200.0",
            "mask_hydrogen_lines = True",
            "hydrogen_mask_wid = 20.0",
            "",
            "[[UVIS]]",
            #"nresln = 60",
            "resolution = 3000",
            "polycorrect = True",
        ]
        path.write_text("\n".join(lines))
        return path

    @staticmethod
    def write_fluxing_par(path: str | Path) -> Path:
        """Write a small fluxing parameter file that allows sensfunc extrapolation."""

        path = Path(path)
        lines = [
            "[fluxcalib]",
            "extrap_sens = True",
        ]
        path.write_text("\n".join(lines))
        return path

    @staticmethod
    def write_flux_file(
        spec_files: Iterable[str | Path],
        sensfile: str | Path,
        outpath: str | Path,
        include_fluxcalib_block: bool = False,
        redux_path: str | Path | None = None,
        use_basename: bool = False,
        extrap_sens: bool = True,
    ) -> Path:
        """
        Write a PypeIt flux calibration file.

        Set `include_fluxcalib_block=True` for the fuller format used by
        `run_flux_calib`; set `use_basename=True` when a `path` line provides
        the directory containing all science files.
        """

        outpath = Path(outpath)
        spec_files = [Path(f) for f in spec_files]

        if len(spec_files) == 0:
            raise ValueError("No spec1d files supplied for flux calibration")

        lines = []

        if include_fluxcalib_block:
            lines.extend([
                "[fluxcalib]",
                f"    extrap_sens = {str(extrap_sens)}",
                "",
            ])

        lines.append("flux read")

        if redux_path is not None:
            lines.append(f" path {redux_path}")
            lines.append("")

        lines.append("filename | sensfile")

        for specfile in spec_files:
            filename = specfile.name if use_basename else str(specfile)
            lines.append(f"{filename} | {sensfile}")

        lines.append("flux end")
        outpath.write_text("\n".join(lines))
        return outpath

    @staticmethod
    def run_flux_calib(
        sci_pattern: str,
        sensfunc_path: str | Path,
        output_fluxfile: str | Path = "fluxfile.txt",
        redux_path: str | Path | None = None,
        cwd: str | Path | None = None,
    ) -> Path:
        """Write a fluxfile for matched science files and run `pypeit_flux_calib`."""

        sci_files = sorted(glob.glob(sci_pattern))

        if len(sci_files) == 0:
            raise ValueError(f"No science files found: {sci_pattern}")

        if redux_path is None:
            redux_path = os.path.dirname(sci_files[0])

        output_fluxfile = PypeItWorkflow.write_flux_file(
            sci_files,
            sensfunc_path,
            output_fluxfile,
            include_fluxcalib_block=True,
            redux_path=redux_path,
            use_basename=True,
        )

        print(f"Created fluxfile: {output_fluxfile}")
        Spec1DTools.run(["pypeit_flux_calib", str(output_fluxfile)], cwd=cwd)
        print("Flux calibration finished.")
        return output_fluxfile

    @staticmethod
    def write_coadd1d(
        science_dir: str | Path,
        output_cfg: str | Path = "coadd1d.cfg",
        output_fits: str = "coadd_flux.fits",
        max_fwhm: float | None = None,
    ) -> Path:
        """
        Write a PypeIt coadd1d config for the majority best-S/N object.

        `science_dir` can point either to the setup directory or directly to the
        `Science` directory.

        The method first finds the highest-S/N `obj_id` in every matching
        `spec1d.txt`, then chooses the most frequent best `obj_id` as the coadd
        target.  This avoids mixing spectra when a few exposures have a
        different highest-S/N extraction because of binaries, nearby bright
        stars, or extraction artifacts.
        """

        science_dir = Path(science_dir)

        if (science_dir / "Science").is_dir():
            setup_dir = science_dir
            science_dir = science_dir / "Science"
        else:
            setup_dir = science_dir.parent

        spec_files = sorted(glob.glob(str(science_dir / "spec1d*.fits")))

        if len(spec_files) == 0:
            raise ValueError(f"No spec1d files found in {science_dir}")

        print(f"[FOUND] {len(spec_files)} files")

        best_by_file = []
        snr_sum_by_obj = defaultdict(float)

        for specfile in spec_files:
            obj_id, snr = Spec1DTools.get_best_obj_and_snr(
                specfile,
                max_fwhm=max_fwhm,
            )

            if obj_id is None:
                print(f"[SKIP] no valid object in {specfile}")
                continue

            obj_id = str(obj_id)
            best_by_file.append((specfile, obj_id, snr))
            snr_sum_by_obj[obj_id] += snr

        if len(best_by_file) == 0:
            raise ValueError(f"No valid spec1d txt summaries found in {science_dir}")

        counts = Counter(obj_id for _, obj_id, _ in best_by_file)
        target_obj = sorted(
            counts,
            key=lambda obj: (counts[obj], snr_sum_by_obj[obj]),
            reverse=True,
        )[0]

        print(f"[COADD OBJ] {target_obj}")
        print(f"[COADD OBJ] selected from {counts[target_obj]}/{len(best_by_file)} best-S/N files")

        lines = [
            "[coadd1d]",
            f"coaddfile = {output_fits}",
            "wave_method = velocity",
            "scale_method = none" if len(spec_files) == 1 else "scale_method = auto",
            "sn_smooth_npix = 30",
            "sigrej_exp = 3",
            "",
            "coadd1d read",
            "filename | obj_id",
        ]

        used = 0
        for specfile in spec_files:
            objects = Spec1DTools.get_objects_in_txt(specfile, max_fwhm=max_fwhm)
            available = {obj_id for obj_id, _ in objects}

            if target_obj not in available:
                best_obj, best_snr = Spec1DTools.get_best_obj_and_snr(
                    specfile,
                    max_fwhm=max_fwhm,
                )
                print(
                    f"[SKIP] {specfile} does not contain majority obj_id "
                    f"{target_obj}; best was {best_obj} (S/N={best_snr:.2f})"
                )
                continue

            lines.append(f"{specfile} | {target_obj}")
            used += 1

        if used == 0:
            raise ValueError(
                f"Majority obj_id {target_obj} was not found in any usable spec1d file"
            )

        lines.append("coadd1d end")

        cfg = Path(output_cfg)
        if not cfg.is_absolute():
            cfg = setup_dir / cfg

        cfg.write_text("\n".join(lines))
        print(f"[WRITE] {cfg}")
        return cfg

    @staticmethod
    def write_coadd_single(
        best_spec: str | Path,
        best_obj: str,
        outpath: str | Path,
        output_fits: str = "coadd_flux.fits",
    ) -> Path:
        """Write a coadd1d config for one selected exposure/object."""

        outpath = Path(outpath)
        lines = [
            "[coadd1d]",
            f"coaddfile = {output_fits}",
            "scale_method = auto",
            "",
            "coadd1d read",
            "filename | obj_id",
            f"{best_spec} | {best_obj}",
            "coadd1d end",
        ]
        outpath.write_text("\n".join(lines))
        return outpath

    @staticmethod
    def run_coadd(cfg_path: str | Path, cwd: str | Path | None = None) -> None:
        """Run `pypeit_coadd_1dspec` on a coadd config file."""

        Spec1DTools.run(["pypeit_coadd_1dspec", str(cfg_path)], cwd=cwd)

    @staticmethod
    def run_tellfit_on_fluxed(
        flux_pattern: str,
        objmodel: str = "poly",
        redo: bool = False,
        cwd: str | Path | None = None,
    ) -> None:
        """Run `pypeit_tellfit` for each flux-calibrated file matching a glob."""

        flux_files = sorted(glob.glob(flux_pattern))

        if len(flux_files) == 0:
            raise ValueError(f"No fluxed files found: {flux_pattern}")

        for fluxfile in flux_files:
            print()
            print("=" * 60)
            print("Telluric fitting:")
            print(fluxfile)

            cmd = ["pypeit_tellfit", fluxfile, "--objmodel", objmodel]

            if redo:
                cmd.append("--redo")

            Spec1DTools.run(cmd, cwd=cwd)

        print()
        print("All tellfit finished.")

    @staticmethod
    def process_standard_setup(
        setup_dir: str | Path,
        min_snr: float = 0.0,
        objmodel: str = "poly",
    ) -> None:
        """
        Run the standard-star workflow:
        best exposure -> sensfunc -> flux calibration -> coadd -> tellfit.
        """

        setup_dir = Path(setup_dir)
        spec_files = sorted(setup_dir.glob("Science/spec1d*.fits"))

        if len(spec_files) == 0:
            print(f"[SKIP] {setup_dir}")
            return

        best_spec, best_obj, best_snr = Spec1DTools.select_best_exposure(spec_files)

        if best_spec is None or best_obj is None or best_snr < min_snr:
            print(f"[SKIP] no good spec {setup_dir}")
            return

        print(f"[BEST] {best_spec}")
        print(f"[OBJ ] {best_obj}")

        PypeItWorkflow.write_sens_par(setup_dir / "sensfunc.par")
        Spec1DTools.run(
            [
                "pypeit_sensfunc",
                best_spec,
                "-o",
                "sensfunc.fits",
                "-s",
                "sensfunc.par",
            ],
            cwd=setup_dir,
        )

        flux_txt = setup_dir / "flux_calib.txt"
        PypeItWorkflow.write_flux_file([best_spec], "sensfunc.fits", flux_txt)
        Spec1DTools.run(["pypeit_flux_calib", "flux_calib.txt"], cwd=setup_dir)

        coadd_cfg = setup_dir / "coadd.cfg"
        PypeItWorkflow.write_coadd_single(best_spec, best_obj, coadd_cfg)
        Spec1DTools.run(["pypeit_coadd_1dspec", "coadd.cfg"], cwd=setup_dir)

        Spec1DTools.run(
            ["pypeit_tellfit", "coadd_flux.fits", "--objmodel", objmodel],
            cwd=setup_dir,
        )

        print(f"[DONE] {setup_dir}")


class LRISConnector:
    """Utilities for cleaning, scaling, and connecting LRIS blue/red spectra."""

    @staticmethod
    def sigma_clip(data: np.ndarray, nsig: float = 3) -> np.ndarray:
        """Return data within `nsig` standard deviations of the median."""

        med = np.median(data)
        std = np.std(data)
        mask = np.abs(data - med) < nsig * std
        return data[mask]

    @staticmethod
    def find_overlap(wb: np.ndarray, wr: np.ndarray) -> tuple[float, float] | None:
        """Return the wavelength overlap between blue and red arrays."""

        overlap_min = max(wb.min(), wr.min())
        overlap_max = min(wb.max(), wr.max())

        if overlap_min >= overlap_max:
            return None

        return float(overlap_min), float(overlap_max)

    @staticmethod
    def robust_scale(
        wb: np.ndarray,
        fb: np.ndarray,
        wr: np.ndarray,
        fr: np.ndarray,
        overlap: tuple[float, float] | None,
    ) -> float:
        """Scale the red spectrum to the blue spectrum in the overlap region."""

        if overlap is None:
            return 1.0

        overlap_min, overlap_max = overlap
        mb = (wb > overlap_min) & (wb < overlap_max)
        mr = (wr > overlap_min) & (wr < overlap_max)

        if mb.sum() < 20 or mr.sum() < 20:
            return 1.0

        fb2 = LRISConnector.sigma_clip(fb[mb])
        fr2 = LRISConnector.sigma_clip(fr[mr])

        dwb = np.gradient(wb[mb])
        dwr = np.gradient(wr[mr])

        bonorm = np.sum(fb2 * dwb[: len(fb2)]) / np.sum(dwb[: len(fb2)])
        ronorm = np.sum(fr2 * dwr[: len(fr2)]) / np.sum(dwr[: len(fr2)])

        if ronorm == 0:
            return 1.0

        scale = bonorm / ronorm

        if scale < 0.1 or scale > 10:
            return 1.0

        return float(scale)

    @staticmethod
    def weighted_merge(
        wb: np.ndarray,
        fb: np.ndarray,
        wr: np.ndarray,
        fr: np.ndarray,
        overlap: tuple[float, float],
        ngrid: int = 500,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Linearly blend blue and red spectra across the overlap region."""

        overlap_min, overlap_max = overlap
        w_common = np.linspace(overlap_min, overlap_max, ngrid)
        fb_interp = np.interp(w_common, wb, fb)
        fr_interp = np.interp(w_common, wr, fr)
        weight = np.linspace(0, 1, len(w_common))
        flux = (1 - weight) * fb_interp + weight * fr_interp
        return w_common, flux

    @staticmethod
    def lirs_connect(
        blue_file: str | Path,
        red_file: str | Path,
        normalized: bool = False,
        wave_end: float = 7000,
        blue_range: tuple[float, float] = (4000, 5600),
        red_start: float = 5800,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Read, clean, scale, and connect LRIS blue/red spectra."""

        print("Reading spectra")
        wb, fb, _ = Spec1DTools.read_spec1d(
            blue_file,
            wave_start=blue_range[0],
            wave_end=blue_range[1],
        )
        wr, fr, _ = Spec1DTools.read_spec1d(
            red_file,
            wave_start=red_start,
            wave_end=wave_end,
        )

        print("Removing cosmic rays")
        fb = Spec1DTools.remove_cosmic(fb, kernel=41)
        fr = Spec1DTools.remove_cosmic(fr, kernel=21)

        if normalized:
            fb, _ = Spec1DTools.normalize_spectrum(fb, kernel=101)
            fr, _ = Spec1DTools.normalize_spectrum(fr, kernel=101)

        print("Finding overlap")
        overlap = LRISConnector.find_overlap(wb, wr)
        print("Overlap =", overlap)

        print("Computing scale")
        scale = LRISConnector.robust_scale(wb, fb, wr, fr, overlap)
        print("Scale =", scale)
        fr = fr * scale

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
        w_common, f_common = LRISConnector.weighted_merge(wb, fb, wr, fr, overlap)

        mb = wb < overlap_min
        mr = wr > overlap_max

        wave = np.concatenate([wb[mb], w_common, wr[mr]])
        flux = np.concatenate([fb[mb], f_common, fr[mr]])
        order = np.argsort(wave)

        return wave[order], flux[order]


# Backwards-friendly aliases for common imports.
run = Spec1DTools.run
get_best_obj_and_snr = Spec1DTools.get_best_obj_and_snr
get_objects_in_txt = Spec1DTools.get_objects_in_txt
get_best_obj_in_txt = Spec1DTools.get_best_obj_in_txt
get_slit = Spec1DTools.get_slit
select_best_exposure = Spec1DTools.select_best_exposure
read_spec1d = Spec1DTools.read_spec1d
normalize_spectrum = Spec1DTools.normalize_spectrum
remove_cosmic = Spec1DTools.remove_cosmic
remove_cosmic_2 = Spec1DTools.remove_cosmic_binned
match_resolution = Spec1DTools.match_resolution
save_spectrum = Spec1DTools.save_spectrum
wavelength_mask =Spec1DTools.wavelength_mask
get_arm = Spec1DTools.get_arm
get_setup_key_blue = Spec1DTools.get_setup_key_blue
get_setup_key_red = Spec1DTools.get_setup_key_red
process_sensfunc = Spec1DTools.process_sensfunc


match_sensfunc = PypeItWorkflow.match_sensfunc
write_sens_par = PypeItWorkflow.write_sens_par
write_fluxing_par = PypeItWorkflow.write_fluxing_par
write_flux_file = PypeItWorkflow.write_flux_file
run_flux_calib = PypeItWorkflow.run_flux_calib
write_coadd1d = PypeItWorkflow.write_coadd1d
write_coadd_single = PypeItWorkflow.write_coadd_single
run_coadd = PypeItWorkflow.run_coadd
run_tellfit_on_fluxed = PypeItWorkflow.run_tellfit_on_fluxed
process_standard_setup = PypeItWorkflow.process_standard_setup

sigma_clip = LRISConnector.sigma_clip
find_overlap = LRISConnector.find_overlap
robust_scale = LRISConnector.robust_scale
weighted_merge = LRISConnector.weighted_merge
lris_connect = LRISConnector.lris_connect

__all__ = [
    "Spec1DTools",
    "PypeItWorkflow",
    "LRISConnector",
    "run",
    "get_best_obj_and_snr",
    "get_objects_in_txt",
    "get_best_obj_in_txt",
    "get_slit",
    "select_best_exposure",
    "read_spec1d",
    "normalize_spectrum",
    "remove_cosmic",
    "remove_cosmic_2",
    "match_resolution",
    "save_spectrum",
    "wavelength_mask",
    "get_arm",
    "get_setup_key_blue",
    "get_setup_key_red",
    "process_sensfunc",
    "match_sensfunc",
    "write_sens_par",
    "write_fluxing_par",
    "write_flux_file",
    "run_flux_calib",
    "write_coadd1d",
    "write_coadd_single",
    "run_coadd",
    "run_tellfit_on_fluxed",
    "process_standard_setup",
    "sigma_clip",
    "find_overlap",
    "robust_scale",
    "weighted_merge",
    "lris_connect",
]
