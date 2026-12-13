#!/bin/bash
# Analysis of the runs of the gaseous sources of IAXO-D1, 37Ar and 83mKr (files of FEMDAQ, feminos-daq or
# mclient, names in daqFile of ../Common.sh, e.g. R01094_LSC_Calibration_Ar37_Vm_325_..._Clock_0x04.root),
# each run calibrated with the peak of its own source (no 55Fe reference), apart from the chain of the
# nominal runs (../DataChain.sh), to study them against the drift field. The runs and their source are
# given by a file of source runs, written by hand (not in the repository, as the pairs of ../DataChain.sh;
# e.g. <output dir>/sources.txt), not taken from the file names (FEMDAQ names do not carry the source):
#   1. each file of the runs: ../RawToTracks.yaml, the reconstruction of the nominal runs (the Micromegas, no
#      vetoes; R<run>_<subrun>_ANA.root in the folder of its run, <output dir>/<run>), several files at a
#      time; a file already processed is skipped (a marker <output>.done is written when its restManager
#      ends without error), so the script can be launched again after a stop;
#   2. for each run, in <output dir>/datasets, named by its number: its dataset (../datasets/DataSet.yaml,
#      Dataset_<run>_MM.root), calibrated with itself (Calibration.yaml, Dataset_<run>_MM_Calibrated.root,
#      EnergySpectrum_<run>_<source>.pdf); then the summary of all the
#      runs (SourcesSummary.C: peak position and resolution against the drift field, the spectra; the list
#      of the runs, events, peak and FWHM fitted, in SourcesSummary.txt, SourcesSummary.pdf).
# Usage, from any folder (rest-for-physics-toolkit set up, e.g. source <install>/thisREST.sh):
#   IAXO/analysis/sources/SourcesChain.sh <data dir> <output dir> <file of source runs> [jobs]
#   e.g. SETUP=LSC IAXO/analysis/sources/SourcesChain.sh /data/lsc /scratch/sources \
#       /scratch/sources/sources.txt 16 2>&1 | tee sources.log
# File of source runs: a line per run or range of runs first-last (both included) with its source, Ar37 or
# Kr83 (Kr83m also accepted), # a comment, e.g.
#   1094-1096  Ar37
#   1120       Kr83     # drift field scan, fields in runOptions.txt
# A run of a range without files in the data dir is skipped, a single run without files is an error, a run
# on two lines is an error. The type in the file names is only checked: a source in the name other than
# the one of the file is warned.
# jobs: restManager processes at a time in step 1 (8 by default).
# Environment variables (optional):
#   SETUP: IAXOLab or LSC, the settings of that setup of IAXO-D1 (../../setups/<SETUP>/setup.sh:
#     RAW_TO_TRACKS_OPTIONS and RUN_OPTIONS; the drift field of each run in its runOptions.txt: the field of
#     the summary is the one of the reconstruction);
#   STEP: all (default), files (step 1 only) or datasets (step 2 only);
#   RAW_TO_TRACKS_OPTIONS: options of ../RawToTracks.yaml for every run (as for ../DataChain.sh);
#   RUN_OPTIONS: a file of options per run (after the others; format in ../DataChain.sh);
#   CALIBRATION_OPTIONS: options of Calibration.yaml, e.g. "--set minADC=500 --set kr83MaxADC=200000";
#   DRY_RUN=1: the commands are written (with the folder where each one runs), not launched; nothing is
#     created, and the files already processed (.done) are skipped as in a real launch.
# Needs bash 4.3 or later (wait -n).

usage="Usage: SourcesChain.sh <data dir> <output dir> <file of source runs, e.g. sources.txt> [jobs]"
dataDir=${1:?$usage}
outputDir=${2:?$usage}
sourcesFile=${3:?$usage}
jobs=${4:-8}
config=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
analysis=$(dirname "$config")
if [ -n "${SETUP:-}" ]; then
    setupDir=$(realpath -m "$analysis/../setups/$SETUP")
    if [ ! -f "$setupDir/setup.sh" ]; then
        echo "No setup $SETUP ($setupDir/setup.sh)"
        exit 1
    fi
    source "$setupDir/setup.sh"
fi
step=${STEP:-all}
dryRun=${DRY_RUN:-0}
runOptionsFile=${RUN_OPTIONS:-}
source "$analysis/Common.sh"

readoutFile=$(cd "$analysis/../readouts" && pwd)/IAXO.root
dataDir=$(realpath -m "$dataDir")
outputDir=$(realpath -m "$outputDir")
sourcesFile=$(realpath -m "$sourcesFile")
logs=$outputDir/logs
if [ -n "$runOptionsFile" ]; then
    runOptionsFile=$(realpath -m "$runOptionsFile")
    if [ ! -f "$runOptionsFile" ]; then
        echo "No file of options per run $runOptionsFile (RUN_OPTIONS)"
        exit 1
    fi
fi

# The runs of the file of source runs and their source (runSource), checked before anything is created: in
# the data dir (scanDataDir of ../Common.sh), once
scanDataDir "$dataDir"
if [ ! -f "$sourcesFile" ]; then
    echo "No file of source runs $sourcesFile"
    exit 1
fi
declare -A runSource
runs=""
while read -r range source rest; do
    [ -z "$range" ] || [[ $range == \#* ]] && continue
    source=${source%m}
    if ! [[ $range =~ ^[0-9]+(-[0-9]+)?$ ]] || { [ "$source" != "Ar37" ] && [ "$source" != "Kr83" ]; }; then
        echo "$sourcesFile: wrong line '$range $source': a run or a range first-last and Ar37 or Kr83"
        exit 1
    fi
    first=$((10#${range%-*}))
    last=$((10#${range#*-}))
    for ((run = first; run <= last; run++)); do
        if [ -z "${runType[$run]}" ]; then
            if [ "$first" = "$last" ]; then
                echo "$sourcesFile: no files of the run $run in $dataDir"
                exit 1
            fi
            echo "# No files of the run $run in $dataDir: skipped"
            continue
        fi
        if [ -n "${runSource[$run]}" ]; then
            echo "$sourcesFile: the run $run is on two lines"
            exit 1
        fi
        runSource[$run]=$source
        runs+="$run "
        # The source in the file names, if any (e.g. Calibration_Ar37), only checked
        named=${runType[$run]#*_}
        if [ "$named" != "${runType[$run]}" ] && [ "${named%m}" != "$source" ]; then
            echo "# Warning: the run $run is $source in $sourcesFile, its file names say ${runType[$run]}"
        fi
    done
done <"$sourcesFile"
if [ -z "$runs" ]; then
    echo "No runs in $sourcesFile"
    exit 1
fi
for run in $runs; do
    echo "# Run $run: ${runSource[$run]} (${runType[$run]}, ${runInput[$run]})"
done

if [ "$dryRun" = "1" ]; then
    echo "# Dry run: the commands are not launched"
else
    mkdir -p "$logs" "$outputDir/datasets"
    if ! restManager --version 2>&1 | grep -q "rest-for-physics-toolkit"; then
        echo "restManager is not that of rest-for-physics-toolkit (source <install>/thisREST.sh)"
        exit 1
    fi
fi

# Step 1: a file through ../RawToTracks.yaml with the input of its format and the options of its run, in the
# folder of its run, the output named here (R<run>_<subrun>_ANA.root, whatever the format); the output of
# restManager only to its log (several at a time), the screen says when each one starts and ends
processFile() {
    local file=$1 folder=$2 base=${1##*/} run5 output options
    daqFile "$file"
    base=${base%.*}
    printf -v run5 "%05d" "$fileRun"
    output=$folder/R${run5}_${fileSubrun}_ANA.root
    options=$(runOptions "$fileRun")
    changeTo "$folder" || return 1
    if [ ! -f "$output.done" ]; then
        [ "$dryRun" = "1" ] || echo "Start RawToTracks $base $options (log $logs/${base}_ANA.log)"
        if execute "$logs/${base}_ANA.log" 1 restManager --c "$analysis/RawToTracks.yaml" --i "$file" \
            --o "$output" --set "readoutFile=$readoutFile" --set "input=$fileInput" $RAW_TO_TRACKS_OPTIONS \
            $options; then
            [ "$dryRun" = "1" ] || [ ! -f "$output" ] || touch "$output.done"
        else
            echo "FAILED RawToTracks: $file (log $logs/${base}_ANA.log)"
        fi
    fi
    [ "$dryRun" = "1" ] || echo "Done $base"
}

if [ "$step" = "all" ] || [ "$step" = "files" ]; then
    running=0
    for run in $runs; do
        folder=$outputDir/$run
        doCommand mkdir -p "$folder"
        mapfile -t files <<<"${runFiles[$run]%$'\n'}"
        for file in "${files[@]}"; do
            if [ "$dryRun" = "1" ]; then
                processFile "$file" "$folder"
                continue
            fi
            processFile "$file" "$folder" &
            running=$((running + 1))
            if [ "$running" -ge "$jobs" ]; then
                wait -n
                running=$((running - 1))
            fi
        done
    done
    wait
fi

# Step 2: the dataset of each run calibrated with itself, then the summary of the runs
if [ "$step" = "all" ] || [ "$step" = "datasets" ]; then
    changeTo "$outputDir/datasets" || exit 1
    failed=0
    samples=""
    for run in $runs; do
        source=${runSource[$run]}
        sample=$run
        execute "$logs/dataset_$sample.log" 0 restManager --c "$analysis/datasets/DataSet.yaml" \
            --i "$outputDir/$run/R*_ANA.root" --o "Dataset_${sample}_MM.root" || { failed=1; continue; }
        if execute "$logs/calibration_$sample.log" 0 restManager --c "$config/Calibration.yaml" \
            --i "Dataset_${sample}_MM.root" --set source="$source" \
            --set reference="Dataset_${sample}_MM.root" $CALIBRATION_OPTIONS; then
            samples+="$sample "
        else
            failed=1
        fi
    done
    [ "$failed" = "0" ] || echo "FAILED datasets or calibrations of some runs (logs in $logs)"
    if [ -n "$samples" ]; then
        execute "$logs/summary.log" 0 restRoot -l -b -q -e \
            ".x $config/SourcesSummary.C+(\".\", \"${samples% }\")"
    fi
    [ "$dryRun" = "1" ] || echo "Datasets, spectra, SourcesSummary.txt and .pdf in $outputDir/datasets"
fi
