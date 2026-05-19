import glob
import subprocess
import numpy as np
from pathlib import Path
from astropy.table import Table
import os
import pandas as pd



def get_best_obj_in_txt(spec1d_fits):

    txt = spec1d_fits.replace(".fits", ".txt")

    if not Path(txt).exists():
        return None

    tab = Table.read(txt, format="ascii")

    data = tab[1:]   # skip header row

    obj_ids = np.array(data["col3"])
    s2n = np.array(data["col8"], dtype=float)

    good = np.isfinite(s2n) & (s2n > 0)

    if np.sum(good) == 0:
        return None

    idx = np.argmax(s2n[good])

    return obj_ids[good][idx]





def write_coadd1d(science_dir,
                  output_cfg="coadd1d.cfg",
                  output_fits="coadd_flux.fits"):
    
    science_dir=target_dir+"/science"
    science_dir = Path(science_dir)

    spec_files = sorted(
        glob.glob(str(science_dir / "spec1d*.fits"))
    )

    if len(spec_files) == 0:
        raise ValueError("No spec1d files found")

    print(f"[FOUND] {len(spec_files)} files")

    lines = []

    lines.append("[coadd1d]")
    lines.append(f"coaddfile = {output_fits}")
    lines.append("wave_method = velocity")
    if len(spec_files) == 1:
        lines.append("scale_method = none")
    else:
        lines.append("scale_method = median")
    lines.append("sn_smooth_npix = 30")
    lines.append("sigrej_exp = 3")
    lines.append("")

    lines.append("coadd1d read")
    lines.append("filename | obj_id")

    # ⭐ 每个 spec1d 自己找 best obj
    for f in spec_files:

        obj = get_best_obj_in_txt(f)

        if obj is None:
            print(f"[SKIP] {f}")
            continue

        lines.append(f"{f} | {obj}")

    lines.append("coadd1d end")

    cfg = Path(target_dir) / output_cfg
    cfg.write_text("\n".join(lines))

    print(f"[WRITE] {cfg}")

    return cfg

# ==========================================
# 运行 coadd
# ==========================================

def run_coadd(cfg_path):

    subprocess.run(
        ["pypeit_coadd_1dspec", str(cfg_path)],
        check=True, cwd=target_dir
    )




# ==========================================
# main
# ==========================================
if __name__ == "__main__":
    classes = [
    'DA','DA or CV','DA or DAH','DAH','CV',
    'DB','DC','DZ','DQ','hotDQ','unclassified','sdb'
    ]
    failed_log=[]
    for cls in classes[0:1]:
        target_all = glob.glob(f"/Volumes/PortableSSD/new_program/{cls}/*/keck_lris_*")
        target_all.sort()
        for target_dir in target_all:
        #target_dir = "/Volumes/PortableSSD/new_program/DA/ZTFJ1832+0856/keck_lris_blue_E"
            target_name= os.path.basename(os.path.dirname(target_dir))
            print(target_name)
            try:
                cfg = write_coadd1d(target_dir)
                run_coadd(cfg)
            
            except Exception as e:
            
                print(e)
            
                failed_log.append({
                    "target": target_name,
                    "target_dir": target_dir,
                    "error": str(e),
                })
    3df_failed = pd.DataFrame(failed_log)
    #df_failed.to_csv("/Volumes/PortableSSD/KOA_files/failed_coadd_log.csv", index=False)
    