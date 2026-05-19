#!/bin/bash
#
# KOA LRIS blue-arm batch reduction helper.
#
# This script prepares and runs PypeIt reductions for KOA-downloaded LRIS blue
# data.  It assumes each target directory contains the original KOA `lev0`
# structure, runs `pypeit_setup`, edits the generated `.pypeit` file to mark
# science/flat frames, and then launches `run_pypeit`.
#
# Usage notes for GitHub users:
#   1. Edit REDUCTION_PATH and BASE below for your local machine.
#   2. Run this script before activating the PypeIt environment, as in the
#      author's local workflow.
#   3. Confirm the spectrograph name and raw-data subdirectory (`LB`) match
#      your LRIS blue setup.
#   4. This script is intentionally conservative: it does not overwrite raw
#      data, but it does rewrite the generated `.pypeit` files in the reduction
#      directory.

# =============================
# User-configurable paths
# =============================
# Directory where PypeIt setup folders and reduction products will be written.
REDUCTION_PATH="/Users/jc/Documents/folder_for_reducing"

# KOA target directories to process.  Each matched directory is expected to
# contain `lev0/LB` raw files.
BASE="/Users/jc/Documents/raw_data/KOA_files/wait_to_reduce/standard/2022-11-16/*"

for TARGET_PATH in $BASE; do
    RAWDATA_DIR="$TARGET_PATH/lev0"

    # The directory name is used as the target name in the PypeIt table.
    # Example: ZTFJ0713-1521
    TARGETNAME="$(basename "$TARGET_PATH")"
    SPECTROGRAPH="keck_lris_blue"
    OUTNAME="keck_lris_blue"


    cd "$RAWDATA_DIR"

    # Remove stale KOA/PypeIt calibration lists before generating a fresh setup.
    rm -f *.caliblist*

    echo "Using raw data in: $RAWDATA_DIR"

    # =============================
    # Create reduction directory
    # =============================
    TARGET_DIR="$REDUCTION_PATH/$TARGETNAME"
    mkdir -p "$TARGET_DIR"

    cd "$TARGET_DIR" || exit 1

    echo "Reduction dir: $TARGET_DIR"

    # =============================
    # Initial pypeit_setup
    # =============================
    # The first setup pass creates the setup_files/*.sorted table used below to
    # identify which instrumental setups contain this target.
    pypeit_setup \
        -s "$SPECTROGRAPH" \
        -r "$RAWDATA_DIR/LB"

    echo "Initial pypeit_setup done"

    # =============================
    # Find setup with science frames
    # =============================
    SORTED_FILE=$(ls setup_files/*_blue.sorted)

    # PypeIt may split one night into multiple setups.  Keep only setups whose
    # sorted table contains the current target and a potentially useful frame
    # type.  Some KOA LRIS rows arrive as `None`, so those are included here and
    # classified later in the generated `.pypeit` file.
    TARGET_SETUPS=$(awk -v targ="$TARGETNAME" '
    /^Setup / {
        setup=$2
        next
    }
    /\|/ {
        # Trim leading/trailing whitespace before reading table columns.
        gsub(/^[ \t]+|[ \t]+$/, "", $0)

        # Split the PypeIt table row on pipe delimiters.
        split($0, col, "|")

        frametype=col[2]
        targname=col[5]

        gsub(/^[ \t]+|[ \t]+$/, "", frametype)
        gsub(/^[ \t]+|[ \t]+$/, "", targname)

        if (targname == targ && (frametype ~ /None/ || frametype ~ /science/ || frametype ~ /standard/)) {
            print setup
        }
    }
    ' "$SORTED_FILE" | sort -u)

    if [[ -z "$TARGET_SETUPS" ]]; then
        echo "No setup found for target $TARGETNAME with none/standard frames"
        continue
    fi

    echo "Found setups for $TARGETNAME:"
    echo "$TARGET_SETUPS"

    echo "Science frames found in Setup $TARGET_SETUP"

    # =============================
    # Re-run pypeit_setup for this setup
    # =============================
    for SETUP in $TARGET_SETUPS; do
    (
        # Run each setup in a subshell so that `cd` calls inside one setup do
        # not leak into the next setup.
        echo "Running pypeit_setup for Setup $SETUP"

        pypeit_setup \
            -s "$SPECTROGRAPH" \
            -r "$RAWDATA_DIR/LB" \
            -c "$SETUP"

        # =============================
        # Enter setup directory
        # =============================
        SETUP_DIR="${TARGET_DIR}/${OUTNAME}_${SETUP}"
        PYPEIT_FILE="${OUTNAME}_${SETUP}.pypeit"

        cd "$SETUP_DIR" || exit 1

        echo "Editing $PYPEIT_FILE with Python"

        # =============================
        # Use Python to modify .pypeit
        # =============================
        # Stage 1 edit:
        #   - add reduction/calibration parameters near the spectrograph line;
        #   - promote suitable commented `None` rows to flats or science;
        #   - preserve PypeIt's column alignment as much as possible.
python3 - <<EOF
import re

pypeit_file = "$PYPEIT_FILE"
target_name = "$TARGETNAME"
lines_out = []
def parse_header(line):
    # Build a column-name lookup from PypeIt's pipe-delimited data header.
    cols = [c.strip() for c in line.split("|")]
    col_index = {name: i for i, name in enumerate(cols)}
    return col_index


with open(pypeit_file, "r") as f:
    lines = f.readlines()

inserted_baseprocess = False
data_block = False

has_flat = any(
    ("pixelflat" in line and "illumflat" in line and "trace" in line)
    for line in lines)

for line in lines:
    stripped = line.strip()

    # -----------------------------
    # Insert the PypeIt configuration blocks used for this LRIS-blue workflow.
    # -----------------------------
    if not inserted_baseprocess and re.match(r'^\s*spectrograph\s*=', line):
        lines_out.append(line)
        #lines_out.append("    detnum=1")#is not a must
        lines_out.append("\n")
        lines_out.append("[baseprocess]\n")
        lines_out.append("    use_biasimage = False\n")
        lines_out.append("\n")
        
        # Blue-arm wavelength solutions can need slightly tuned detection and
        # RMS thresholds for this dataset.
        lines_out.append("[calibrations]\n")#is not a must
        lines_out.append("    [[wavelengths]]\n")#is not a must
        lines_out.append("        sigdetect = 10.0\n")#is not a must
        lines_out.append("        rms_thresh_frac_fwhm = 0.06\n")#is not a must
        #lines_out.append("        n_first = 2\n")#is not a must
        #lines_out.append("        n_final = 3\n")#is not a must
     
        lines_out.append("   [[slitedges]]\n")#is not a must
        lines_out.append("        sync_predict = nearest\n")#is not a must
        lines_out.append("[reduce]\n")#is not a must
        lines_out.append("    [[findobj]]\n")#is not a must
        lines_out.append("        maxnumber_sci = 1 \n")#is not a must
        lines_out.append("        maxnumber_std = 1 \n")#is not a must
        lines_out.append("        snr_thresh = 100 \n")#is not a must
        
        #lines_out.append("       find_trim_edge=0,0 \n")#is not a must
        
        inserted_baseprocess = True
        continue

    # -----------------------------
    # Track whether the parser is inside the PypeIt `data read` table.
    # -----------------------------
    if line.strip().startswith("data read"):
        data_block = True
        lines_out.append(line)
        continue
    elif line.strip().startswith("data end"):
        data_block = False
        lines_out.append(line)
        continue

    if line.strip().startswith("filename"):

        # Column positions can differ between PypeIt versions/setups, so derive
        # the indices from the table header instead of hard-coding numbers.
        col_index = parse_header(line)
        hatch_index=col_index['hatch']
        lampstat_index=col_index['lampstat01']
        targ_index=col_index['target']
        #exp_time_index=col_index['exptime']

        lines_out.append(line)

        continue

    # -----------------------------
    # Reclassify commented data rows inside the data block.
    # -----------------------------
    if data_block and line.lstrip().startswith("#") and "|" in line:

        cols = line.split("|")    
        
        if len(cols) > 4:
            frametype_raw = cols[1]
            targ = cols[targ_index].strip()
            hatch= cols[hatch_index].strip()
            lampstat= cols[lampstat_index].strip()
            #exp_time=cols[exp_time_index].strip()



            # Dome-flat target names are accepted as flats when no flat is
            # already present in the file.
            if (not has_flat)  and targ in ['NEW DOME FLATS','DOME FLATS', 'unknown'] and frametype_raw.strip().lower() == "none" and hatch=='open':
            
                line_new = re.sub(r'\|\s*None\s*\|', '| pixelflat,illumflat,trace |', line)
                # Uncomment the selected row.
                line_new = re.sub(r'^([ \t]*)#', r'\1 ', line_new)
    
                lines_out.append(line_new)
                continue


            # If no flat has already been selected, use lamp-on open-hatch
            # frames as pixel/illumination/trace flats.
            if (not has_flat) and hatch=='open' and lampstat in ['HgI NeI ArI CdI ZnI','ZnI', 'on']   and  frametype_raw.strip().lower() == "none":

            
                line_new = re.sub(r'\|\s*None\s*\|', '| pixelflat,illumflat,trace |', line)

                # Uncomment the selected row.
                line_new = re.sub(r'^([ \t]*)#', r'\1 ', line_new)
    
                lines_out.append(line_new)
                continue
                


            # Promote the science target from `None` to `science` and uncomment
            # the row so PypeIt will reduce it.
            if targ == target_name and frametype_raw.strip().lower() == "none":
    
                # Keep the frametype column aligned while replacing `None`.
                line_new = re.sub(r'\|\s*None\s*\|', '|                   science |', line)
    
                # Uncomment the selected row.
                line_new = re.sub(r'^([ \t]*)#', r'\1 ', line_new)
    
                lines_out.append(line_new)
                continue
    
        # Leave rows that do not match the selection rules unchanged.
    lines_out.append(line)
    continue


with open(pypeit_file, "w") as f:
    f.writelines(lines_out)
EOF

    if ! grep -Eq "science|standard" "$PYPEIT_FILE"; then
    	echo "No science/standard frames in $PYPEIT_FILE — skipping full reduction"
    	continue
    fi

    echo "Running PypeIt: $PYPEIT_FILE"
  

    # ===============================
    # First run (Stage1)
    # ===============================
    # Try the direct reduction first.  If PypeIt fails, Stage2 relaxes the frame
    # typing by moving `trace` from flats to science/standard frames.
    if run_pypeit "$PYPEIT_FILE" -o; then

    	cd Science || { echo "Science directory not found"; exit 1; }
   	 rm -f spec2d*

    else

    	echo "Stage1 reduction failed — applying Stage2 fix"

    # ===============================
    # Stage2 Python edit
    # ===============================
    # Fallback edit after a failed first run:
    #   - science      -> science,trace
    #   - standard     -> standard,trace
    #   - pixelflat,illumflat,trace -> pixelflat,illumflat
python3 - <<EOF
pypeit_file = "$PYPEIT_FILE"

lines_out = []

with open(pypeit_file) as f:
    lines = f.readlines()

for line in lines:

    if "|" in line and not line.strip().startswith("#"):

        cols = line.split("|")

        if len(cols) > 2:

            ft_raw = cols[1]
            ft = ft_raw.strip()

            width = len(ft_raw)

            if ft == "science":
                new_ft = "science,trace"
                cols[1] = new_ft.center(width)

            if ft == "standard":
                new_ft = "standard,trace"
                cols[1] = new_ft.center(width)

            elif ft == "pixelflat,illumflat,trace":
                new_ft = "pixelflat,illumflat"
                cols[1] = new_ft.center(width)

            line = "|".join(cols)

    lines_out.append(line)

with open(pypeit_file,"w") as f:
    f.writelines(lines_out)

print("Stage2 edit completed")
EOF

    # ===============================
    # Second run
    # ===============================
    # Re-run after the Stage2 frame-type adjustment.
    if run_pypeit "$PYPEIT_FILE" -o; then
        cd Science || { echo "Science directory not found"; exit 1; }
        rm -f spec2d*

    else

        echo "❌ FAILED after Stage2: $TARGETNAME (Setup $SETUP)"
        continue

    fi

fi
    )  # End setup-specific subshell.
    done

done
