#!/bin/bash
# Analysis of the alphas of the LowGain runs of IAXO-D1 (the Micromegas at a low gain; files of FEMDAQ,
# feminos-daq or mclient, names in daqFile of ../Common.sh, e.g. Run00223_OpenLoop_IAXOD1_LowGain_001.root,
# R00794_LowGain_Vm_240_..._Clock_0x04-000.aqs, R01010_Low_Gain_..._Clock_0x04-007.aqs), as AlphaCAMM: no
# energy calibration, no pairs, run by run, apart from the chain of the nominal runs (../DataChain.sh):
#   1. each file of the runs: RawToAlphas.yaml (R<run>_<subrun>_ALPHA.root in the folder of its run,
#      <output dir>/<run>), several files at a time; a file already processed is skipped (a marker
#      <output>.done is written when its restManager ends without error), so the script can be launched
#      again after a stop;
#   2. for each run, in <output dir>/datasets: its dataset (DataSet.yaml, Dataset_LowGain<run>.root) and its
#      plots (AlphaPlots.yaml, AlphaPlots_LowGain<run>.pdf: origins, spectra, lengths, angles and rates of
#      the alphas of each direction along the drift); then the summary of the runs (LowGainSummary.C:
#      rates, the alphas from the cathode in its window and out of it; the table in logs/summary.log,
#      datasets/LowGainSummary.pdf).
# Usage, from any folder (rest-for-physics-toolkit set up, e.g. source <install>/thisREST.sh):
#   IAXO/analysis/lowgain/LowGainChain.sh <data dir> <output dir> <runs> [jobs]
#   e.g. SETUP=LSC IAXO/analysis/lowgain/LowGainChain.sh /data/lsc /scratch/lowgain "794-803 1010" 16 \
#       2>&1 | tee lowgain.log
# runs: the runs to analyse, separated by spaces, each a run or a range first-last (both included), or all
#   (every LowGain run of the data dir); a run of a range that is not a LowGain run of the data dir is
#   skipped, a single run that is not is an error.
# jobs: restManager processes at a time in step 1 (8 by default).
# Environment variables (optional):
#   SETUP: IAXOLab or LSC, the settings of that setup of IAXO-D1 (../../setups/<SETUP>/setup.sh:
#     RAW_TO_TRACKS_OPTIONS and RUN_OPTIONS, which RawToAlphas.yaml shares with ../RawToTracks.yaml: the same
#     parameters, e.g. the drift field and the sampling of each run in runOptions.txt);
#   STEP: all (default), files (step 1 only) or datasets (step 2 only);
#   RAW_TO_TRACKS_OPTIONS: options of RawToAlphas.yaml for every run (as for ../DataChain.sh);
#   ALPHA_OPTIONS: options of RawToAlphas.yaml for every run after those, e.g. "--set hitThreshold=80";
#   RUN_OPTIONS: a file of options per run (after the others; format in ../DataChain.sh);
#   VELOCITIES: a file of options per run after all the others, the reconstruction velocity of the alphas
#     of each run written by the summary (<output dir>/datasets/RecoDriftVelocity.txt, below);
#   REDO=1: the files already processed again (their .done ignored; after a stop, launch without it);
#   PLOT_OPTIONS: options of AlphaPlots.yaml, e.g. "--set maxEnergy=500000";
#   DRY_RUN=1: the commands are written (with the folder where each one runs), not launched; nothing is
#     created, and the files already processed (.done) are skipped as in a real launch.
# Reconstruction velocity of the alphas (recoDriftVelocity of RawToAlphas.yaml; by default the drift
# velocity of the medium at driftField): the summary gives, for each run, the velocity used and the one
# that puts the edge of the Z extent of the alphas at the drift length (30 mm), written to
# <output dir>/datasets/RecoDriftVelocity.txt; a second pass with them (the edges then at 30 mm):
#   SETUP=IAXOLab REDO=1 VELOCITIES=<output dir>/datasets/RecoDriftVelocity.txt \
#       IAXO/analysis/lowgain/LowGainChain.sh <data dir> <output dir> <runs> 16 2>&1 | tee lowgain2.log
# Needs bash 4.3 or later (wait -n).

usage="Usage: LowGainChain.sh <data dir> <output dir> <runs, e.g. \"794-803 1010\" or all> [jobs]"
dataDir=${1:?$usage}
outputDir=${2:?$usage}
runList=${3:?$usage}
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
velocitiesFile=${VELOCITIES:-}
redo=${REDO:-0}
source "$analysis/Common.sh"

readoutFile=$(cd "$analysis/../readouts" && pwd)/IAXO.root
dataDir=$(realpath -m "$dataDir")
outputDir=$(realpath -m "$outputDir")
logs=$outputDir/logs
if [ -n "$runOptionsFile" ]; then
    runOptionsFile=$(realpath -m "$runOptionsFile")
    if [ ! -f "$runOptionsFile" ]; then
        echo "No file of options per run $runOptionsFile (RUN_OPTIONS)"
        exit 1
    fi
fi
if [ -n "$velocitiesFile" ]; then
    velocitiesFile=$(realpath -m "$velocitiesFile")
    if [ ! -f "$velocitiesFile" ]; then
        echo "No file of velocities per run $velocitiesFile (VELOCITIES)"
        exit 1
    fi
fi

# The LowGain runs given (scanDataDir and selectRuns of ../Common.sh)
scanDataDir "$dataDir"
selectRuns "$runList" "^LowGain$" || exit 1
echo "# LowGain runs: $runs"

if [ "$dryRun" = "1" ]; then
    echo "# Dry run: the commands are not launched"
else
    mkdir -p "$logs" "$outputDir/datasets"
    if ! restManager --version 2>&1 | grep -q "rest-for-physics-toolkit"; then
        echo "restManager is not that of rest-for-physics-toolkit (source <install>/thisREST.sh)"
        exit 1
    fi
fi

# Step 1: a file through RawToAlphas.yaml with the input of its format and the options of its run, in the
# folder of its run, the output named here (R<run>_<subrun>_ALPHA.root, whatever the format); the output of
# restManager only to its log (several at a time), the screen says when each one starts and ends
processFile() {
    local file=$1 folder=$2 base=${1##*/} run5 output options
    daqFile "$file"
    base=${base%.*}
    printf -v run5 "%05d" "$fileRun"
    output=$folder/R${run5}_${fileSubrun}_ALPHA.root
    options=$(runOptions "$fileRun")
    # The velocity of the run, after the other options (runOptions with the file of VELOCITIES)
    [ -z "$velocitiesFile" ] || options+=" $(runOptionsFile=$velocitiesFile runOptions "$fileRun")"
    changeTo "$folder" || return 1
    if [ "$redo" = "1" ] || [ ! -f "$output.done" ]; then
        [ "$dryRun" = "1" ] || rm -f "$output.done"
        [ "$dryRun" = "1" ] || echo "Start RawToAlphas $base $options (log $logs/${base}_ALPHA.log)"
        if execute "$logs/${base}_ALPHA.log" 1 restManager --c "$config/RawToAlphas.yaml" --i "$file" \
            --o "$output" --set "readoutFile=$readoutFile" --set "input=$fileInput" $RAW_TO_TRACKS_OPTIONS \
            $ALPHA_OPTIONS $options; then
            [ "$dryRun" = "1" ] || [ ! -f "$output" ] || touch "$output.done"
        else
            echo "FAILED RawToAlphas: $file (log $logs/${base}_ALPHA.log)"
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

# Step 2: the dataset and the plots of each run
if [ "$step" = "all" ] || [ "$step" = "datasets" ]; then
    changeTo "$outputDir/datasets" || exit 1
    failed=0
    for run in $runs; do
        sample=LowGain$run
        execute "$logs/dataset_$sample.log" 0 restManager --c "$config/DataSet.yaml" \
            --i "$outputDir/$run/R*_ALPHA.root" --o "Dataset_$sample.root" || { failed=1; continue; }
        execute "$logs/plots_$sample.log" 0 restManager --c "$config/AlphaPlots.yaml" \
            --set sample="$sample" $PLOT_OPTIONS || failed=1
    done
    [ "$failed" = "0" ] || echo "FAILED datasets or plots of some runs (logs in $logs)"
    # Summary of the runs: table and LowGainSummary.pdf (LowGainSummary.C)
    execute "$logs/summary.log" 0 restRoot -l -b -q -e ".x $config/LowGainSummary.C+(\".\", \"${runs% }\")"
    [ "$dryRun" = "1" ] || echo "Datasets, AlphaPlots_LowGain<run>.pdf and LowGainSummary.pdf in" \
        "$outputDir/datasets"
fi
