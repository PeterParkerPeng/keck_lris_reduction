import os
import numpy as np
from pathlib import Path
from astropy.table import Table
import subprocess


# =========================
# run shell command
# =========================
def run(cmd, cwd=None):
    print("[RUN]", " ".join(cmd))
    subprocess.run(cmd, cwd=cwd, check=True)


# =========================
# 解析 spec1d.txt → best obj_id + SNR
# =========================
def get_best_obj_and_snr(specfile):
    txt = specfile.replace(".fits", ".txt")

    if not os.path.exists(txt):
        return None, -np.inf

    tab = Table.read(txt, format="ascii")
    data = tab[1:]

    obj_id = np.array(data['col3'])
    s2n = np.array(data['col8'], dtype=float)
    opt_fwhm=np.array(data['col7'], dtype=float)
    

    good = np.isfinite(s2n) & (s2n > 0) &(opt_fwhm<2.5)

    if np.sum(good) == 0:
        return None, -np.inf

    idx = np.argmax(s2n[good])
    return obj_id[good][idx], s2n[good][idx]


# =========================
# 从 obj_id 提取 slit
# =========================
def get_slit(obj_id):
    try:
        return obj_id.split('-')[1]   # SLITXXXX
    except:
        return None


# =========================
# 找全局 best exposure（给 sensfunc）
# =========================
def select_best_exposure(spec_files):
    best_file, best_obj, best_snr = None, None, -np.inf

    for f in spec_files:
        obj, snr = get_best_obj_and_snr(str(f))
        if snr > best_snr:
            best_file, best_obj, best_snr = str(f), obj, snr

    return best_file, best_obj, best_snr


# =========================
# sensfunc 参数（稳定版）
# =========================
def write_sens_par(path):

    lines = [

        "[sensfunc]",
        "extr = BOX",
        "polyorder = 5",
        "extrap_blu = 200.0",
        "extrap_red = 200.0",
        "mask_hydrogen_lines = True",
        "hydrogen_mask_wid = 20.0",

        "[[UVIS]]",
        "nresln = 60",
        "resolution = 3000",
        "polycorrect = True",

    ]

    Path(path).write_text("\n".join(lines))
    
# =========================
# 允许拓展sens边界，使得和science一样（波长范围）
# =========================

def write_fluxing_par(path):
    lines = [
        "[fluxcalib]",
        #Default=False",
        "extrap_sens = True",
    ]
    Path(path).write_text("\n".join(lines))
    
# =========================
# flux_calib.txt
# =========================
def write_flux_file(spec_files, sensfile, outpath):
    lines = ["flux read", "filename | sensfile"]

    for f in spec_files:
        lines.append(f"{f} | {sensfile}")

    lines.append("flux end")
    Path(outpath).write_text("\n".join(lines))


# =========================
# coadd.cfg（稳定版）
# =========================
def write_coadd_single(best_spec, best_obj, outpath):

    lines = []
    lines.append("[coadd1d]")
    lines.append("coaddfile = coadd_flux.fits")
    lines.append("scale_method = median\n")

    lines.append("coadd1d read")
    lines.append("filename | obj_id")

    lines.append(f"{best_spec} | {best_obj}")

    lines.append("coadd1d end")

    Path(outpath).write_text("\n".join(lines))


# =========================
# 主流程
# =========================
def process_setup(setup_dir):

    setup_dir = Path(setup_dir)
    spec_files = sorted(setup_dir.glob("Science/spec1d*.fits"))[0:1]

    if len(spec_files) == 0:
        print(f"[SKIP] {setup_dir}")
        return

    # -------------------------
    # Step 1: best exposure
    # -------------------------
    best_spec, best_obj, best_snr = select_best_exposure(spec_files)
    
    if best_spec is None or best_snr < 0.5:
        print(f"[SKIP] no good spec {setup_dir}")
        return
    
    print(f"[BEST] {best_spec}")
    print(f"[OBJ ] {best_obj}")
    
    # -------------------------
    # Step 2: sensfunc（只用 best）
    # -------------------------
    sens_par = setup_dir / "sensfunc.par"
    write_sens_par(sens_par)
    
    run([
        "pypeit_sensfunc",
        best_spec,
        "-o", "sensfunc.fits",
        "-s", "sensfunc.par"
    ], cwd=setup_dir)
    
    # -------------------------
    # Step 3: flux calibration（只用 best）
    # -------------------------
    flux_txt = setup_dir / "flux_calib.txt"
    write_fluxing_par(flux_txt)
    write_flux_file([best_spec], "sensfunc.fits", flux_txt)
    
    run(["pypeit_flux_calib", "flux_calib.txt"], cwd=setup_dir)
    
    # -------------------------
    # Step 4: coadd（只用一个 spec）
    # -------------------------
    coadd_cfg = setup_dir / "coadd.cfg"
    write_coadd_single(best_spec, best_obj, coadd_cfg)
    
    run(["pypeit_coadd_1dspec", "coadd.cfg"], cwd=setup_dir)
    
    # -------------------------
    # Step 5: tellfit（用 coadd 输出）
    # -------------------------
    run([
        "pypeit_tellfit",
        "coadd_flux.fits",
        "--objmodel", "poly"
    ], cwd=setup_dir)
    
    print(f"[DONE] {setup_dir}")


# =========================
# batch runner
# =========================
def main(base):

    base = Path(base)
    setup_list = [
    #base / "2022-05-31/Feige110/keck_lris_blue_B",
    #base / "2022-05-31/Feige110/keck_lris_red_mark4_B",
    #base / "2021-04-06/Feige34/keck_lris_blue_A",
    #base / "2021-02-15/G1919B2B/keck_lris_blue_B",
    #base / "2021-02-15/BD+332642/keck_lris_red_D",
    #base / "2020-07-18/BD 28d4211/keck_lris_red_D",
    #base / "2020-07-18/BD 28d4211/keck_lris_red_E",
    #base / "2020-08-19/11566014/keck_lris_red_B",
    #base / "2020-08-19/11566014/keck_lris_blue_B",
    #base / "2019-01-27/G191B2B/keck_lris_blue_D",
    #base / "2019-03-03/BD+262606/keck_lris_blue_A",
    #base / "2019-03-03/Feige34/keck_lris_blue_A",
    #base / "2021-05-12/BD262606/keck_lris_blue_A",
    #base / "2021-05-12/BD284211/keck_lris_blue_A",
    #base / "2021-05-12/Feige_34/keck_lris_blue_A",
        
    #base / "2020-08-18/bd28d4211/keck_lris_blue_C",
    #base / "2020-08-18/G191-B2B/keck_lris_blue_C",
    #base / "2020-08-18/std_Feige110/keck_lris_blue_C",
    base / "2023-08-13/BD+284211/keck_lris_blue_B",
    #base / "2021-04-07/HD19445_red/keck_lris_blue_A",
    #base / "2022-11-19/BD174708_red/keck_lris_blue_A",
    #base / "2022-11-19/BD284211_blue/keck_lris_blue_A"
        
    #base / "2020-08-18/bd28d4211/keck_lris_red_C",
    #base / "2020-08-18/G191-B2B/keck_lris_red_C",
    #base / "2020-08-18/std_Feige110/keck_lris_red_C",
    
    #base / "2023-04-17/BD33d2642/keck_lris_blue_B",
    #base / "2023-10-12/Feige34/keck_lris_blue_A",


    #base / "2020-09-16/Feige110/keck_lris_blue_C",
    #base / "2020-09-16/Feige110/keck_lris_blue_B",
    #base / "2020-10-15/BD284211/keck_lris_red_A",
        
        
   
        
    #base / "2022-06-03/Feige34/keck_lris_blue_D",
    #base / "2022-06-03/Feige34/keck_lris_red_mark4_B",
    #base / "2022-06-03/Feige34/keck_lris_red_mark4_C",
    #base / "2022-07-04/BD+332642/keck_lris_red_mark4_C",
    #base / "2022-08-26/BD+332642/keck_lris_blue_C",
    #base / "2022-09-24/BD+284211/keck_lris_blue_C",
    
    #base / "2022-05-31/BD+332642/keck_lris_red_mark4_C",
    #base/ "2022-09-24/BD+284211/keck_lris_red_mark4_A",
    #base/ "2022-08-26/Feige110/keck_lris_red_mark4_C"
]

    for setup in setup_list:
        print(setup)
        
        if setup.is_dir():
            try:
                process_setup(setup)
            except Exception as e:
                print(f"[FAIL] {setup}\n{e}")


if __name__ == "__main__":
    main("/Volumes/PortableSSD/standard_spectra")
