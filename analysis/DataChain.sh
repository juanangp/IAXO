#!/bin/bash
# Analysis of the data of IAXO-D1 with vetoes (FEMDAQ files Run<run>_<tag>_<description>_<type>_<subrun>.root,
# FEM 0 the strips, FEM 1 the vetoes, type Calibration or Background), with the configurations of this
# repository (docs/Datasets.md), in two steps:
#   1. every file of every run of the data dir (Calibration and Background, all of them, whether they are
#      used in the selection or not): RawToTracks.yaml (Micromegas, R<run>_<subrun>_ANA_...) and
#      VetoAnalysis.yaml (vetoes, R<run>_<subrun>_VETO_...), in the folder of its run (<output dir>/<run>),
#      several files at a time; a file already processed is skipped (a marker <output>.done is written when
#      its restManager ends without error), so the script can be launched again after a stop, e.g. when new
#      runs are taken;
#   2. the datasets of the runs of the file of pairs (each background with the calibration that is its
#      reference, the excluded subruns; format in ReadPairs.sh; not in the repository: e.g.
#      <output dir>/pairs.txt), in <output dir>/datasets, a run once even if it is on several
#      lines:
#      - each run, with the files not excluded (links in <output dir>/datasets/files/<sample>): the datasets
#        Dataset_<sample>_MM.root (Micromegas, datasets/DataSet.yaml), _Veto.root
#        (datasets/VetoDataSet.yaml), _Combined.root (datasets/Combine.yaml: the vetoes) and
#        _Combined_Calibrated.root (datasets/Calibration.yaml, with its calibration; a calibration with
#        itself), <sample> Calibration<run> or Background<run>;
#      - the log odds of the Micromegas (datasets/LogOdds.yaml, the PDFs of the calibration: no training
#        with the background) of each run, a background selected at 80 % of its calibration
#        (datasets/LogOddsSelection.yaml: Dataset_Background<run>_Combined_LogOddsSelected.root);
#      - the spectra of each background (datasets/BackgroundPlots.yaml) before the selections and after the
#        log odds (BackgroundPlots_Background<run>_Combined_*.pdf);
#      - the background of all the runs of the file after the log odds, without and with the veto cut
#        (datasets/All/BackgroundPlots_All.pdf: counts and rates in r < 1, 2 cm and 1-7, 1-10 keV, spectra).
# The BDT, trained with all the runs of the file, and the summary are HighLevel.sh, after this one.
# Usage, from any folder (rest-for-physics-toolkit set up, e.g. source <install>/thisREST.sh):
#   IAXO/analysis/DataChain.sh <data dir> <output dir> <file of pairs> [jobs]
#   e.g. IAXO/analysis/DataChain.sh /data/iaxolab /scratch/iaxo-d1 /scratch/iaxo-d1/pairs.txt 16 \
#       2>&1 | tee chain.log
# jobs: restManager processes at a time in step 1 (8 by default; each needs ~1-2 GB of memory). The outputs
# are about as large as the inputs (~1 GB per file of 1.1 GB: ANA ~0.8 GB, VETO ~0.2 GB).
# Environment variables (optional):
#   STEP: all (default), files (step 1 only) or datasets (step 2 only);
#   RAW_TO_TRACKS_OPTIONS, VETO_OPTIONS: options of the two pipelines, e.g. "--set sampling=20ns";
#   DRY_RUN=1: the commands are written (with the folder where each one runs), not launched; nothing is
#     created, and the files already processed (.done) are skipped as in a real launch.
# The readout of the vetoes (IAXO_D1_Vetoes
# of rest-common-readouts) is that of the run 346: check the DAQ channels of the vetoes of earlier runs
# (DaqID warnings of VetoAnalysis.yaml). Needs bash 4.3 or later (wait -n).

usage="Usage: DataChain.sh <data dir> <output dir> <file of pairs, e.g. <output dir>/pairs.txt> [jobs]"
dataDir=${1:?$usage}
outputDir=${2:?$usage}
pairsFile=${3:?$usage}
jobs=${4:-8}
step=${STEP:-all}
dryRun=${DRY_RUN:-0}

config=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
dataDir=$(realpath -m "$dataDir")
outputDir=$(realpath -m "$outputDir")
pairsFile=$(realpath -m "$pairsFile")
logs=$outputDir/logs
source "$config/ReadPairs.sh"

# The runs of the data dir with their type (Calibration or Background) from the name of their first file:
# Run<run>_<tag>_<description>_<type>_<subrun>.root
declare -A runType
runs=""
for file in "$dataDir"/Run[0-9][0-9][0-9][0-9][0-9]_*_[0-9][0-9][0-9].root; do
    [ -f "$file" ] || continue
    base=${file##*/}
    run=$((10#${base:3:5}))
    [ -n "${runType[$run]}" ] && continue
    base=${base%_*}
    type=${base##*_}
    if [ "$type" != "Calibration" ] && [ "$type" != "Background" ]; then
        echo "# The run $run is of type $type (not Calibration nor Background): skipped"
        runType[$run]=other
        continue
    fi
    runType[$run]=$type
    runs+="$run "
done
if [ -z "$runs" ]; then
    echo "No files Run<run>_*_<subrun>.root in $dataDir"
    exit 1
fi
echo "# Runs of $dataDir: $runs"

# The pairs (step 2), checked before anything is launched: their runs in the data dir, of the right type
readPairs "$pairsFile" || exit 1
for run in "${calibrations[@]}" "${backgrounds[@]}"; do
    type=Calibration
    [ -n "${calibrationOf[$run]}" ] && type=Background
    if [ "${runType[$run]}" != "$type" ]; then
        echo "$pairsFile: the run $run is not a ${type,,} run of $dataDir (${runType[$run]:-no files})"
        exit 1
    fi
done
for background in "${backgrounds[@]}"; do
    without=${excluded[$background]:+ (without the subruns ${excluded[$background]})}
    echo "# Background $background$without: calibration ${calibrationOf[$background]}"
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

# A command with its output to a log (and to the screen unless quiet), or written with DRY_RUN=1:
#   execute <log> <quiet: 0 or 1> <command> [arguments]; returns the exit status of the command
execute() {
    local log=$1 quiet=$2
    shift 2
    if [ "$dryRun" = "1" ]; then
        printf '%q ' "$@"
        printf '2>&1 | tee %q\n' "$log"
        return 0
    fi
    if [ "$quiet" = "1" ]; then
        "$@" 2>&1 | tee "$log" >/dev/null
    else
        "$@" 2>&1 | tee "$log"
    fi
    return "${PIPESTATUS[0]}"
}

# A command without log (written with DRY_RUN=1)
doCommand() {
    if [ "$dryRun" = "1" ]; then
        printf '%q ' "$@"
        printf '\n'
    else
        "$@"
    fi
}

# Changes to a folder (written with DRY_RUN=1)
changeTo() {
    [ "$dryRun" = "1" ] && printf 'cd %q\n' "$1"
    [ "$dryRun" = "1" ] || cd "$1"
}

# Step 1: a file of the DAQ through RawToTracks.yaml and VetoAnalysis.yaml, in the folder of its run; the
# output of each restManager only to its log (several at a time), the screen says when each one starts and
# ends (follow one with tail -f <log>)
processFile() {
    local file=$1 folder=$2
    local base=${file##*/}
    base=${base%.root}
    # Run00346_NominalVeto_Test_Background_001: run 00346, subrun 001, NominalVeto_Test_Background
    local run=${base:3:5}
    local subrun=${base##*_}
    local middle=${base:9}
    middle=${middle%_*}
    local ana=$folder/R${run}_${subrun}_ANA_${middle}.root
    local veto=$folder/R${run}_${subrun}_VETO_${middle}.root
    changeTo "$folder" || return 1
    if [ ! -f "$ana.done" ]; then
        [ "$dryRun" = "1" ] || echo "Start RawToTracks $base (log $logs/${base}_ANA.log)"
        if execute "$logs/${base}_ANA.log" 1 restManager --c "$config/RawToTracks.yaml" --i "$file" \
            $RAW_TO_TRACKS_OPTIONS; then
            [ "$dryRun" = "1" ] || [ ! -f "$ana" ] || touch "$ana.done"
        else
            echo "FAILED RawToTracks: $file (log $logs/${base}_ANA.log)"
        fi
    fi
    if [ ! -f "$veto.done" ]; then
        [ "$dryRun" = "1" ] || echo "Start VetoAnalysis $base (log $logs/${base}_VETO.log)"
        if execute "$logs/${base}_VETO.log" 1 restManager --c "$config/VetoAnalysis.yaml" --i "$file" \
            $VETO_OPTIONS; then
            [ "$dryRun" = "1" ] || [ ! -f "$veto" ] || touch "$veto.done"
        else
            echo "FAILED VetoAnalysis: $file (log $logs/${base}_VETO.log)"
        fi
    fi
    [ "$dryRun" = "1" ] || echo "Done $base"
}

if [ "$step" = "all" ] || [ "$step" = "files" ]; then
    running=0
    for run in $runs; do
        folder=$outputDir/$run
        doCommand mkdir -p "$folder"
        printf -v run5 "%05d" "$run"
        for file in "$dataDir"/Run"${run5}"_*_[0-9][0-9][0-9].root; do
            [ -f "$file" ] || continue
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

# The datasets of a run from its analysis outputs without the excluded subruns (links in files/<sample>): of
# the Micromegas and of the vetoes, combined, and calibrated with its calibration
#   makeDataSets <sample> <run> <calibration dataset of the Micromegas>
makeDataSets() {
    local sample=$1 run=$2 calibrationDataSet=$3
    local links=files/$sample name subrun veto
    doCommand mkdir -p "$links"
    # The links of a previous launch (the excluded subruns may have changed)
    doCommand find "$links" -maxdepth 1 -type l -delete
    for ana in "$outputDir/$run"/R*_ANA_*.root; do
        [ -f "$ana" ] || continue
        name=${ana##*/}
        subrun=${name:7:3}
        if isExcluded "$subrun" "${excluded[$run]}"; then
            echo "# $name excluded"
            continue
        fi
        veto=${ana%/*}/${name/_ANA_/_VETO_}
        [ -f "$veto" ] || echo "# Missing $veto: its events without veto data"
        doCommand ln -sfn "$ana" "$links/"
        [ -f "$veto" ] && doCommand ln -sfn "$veto" "$links/"
    done
    local macro="REST_GenerateDataSet(\"$config/datasets/DataSet.yaml\", \"dataSet\","
    macro+=" \"Dataset_${sample}_MM.root\", \"$links/R*_ANA_*.root\")"
    execute "$logs/dataset_${sample}_MM.log" 0 restRoot -l -b -q -e "$macro"
    macro="REST_GenerateDataSet(\"$config/datasets/VetoDataSet.yaml\", \"dataSet\","
    macro+=" \"Dataset_${sample}_Veto.root\", \"$links/R*_VETO_*.root\")"
    execute "$logs/dataset_${sample}_Veto.log" 0 restRoot -l -b -q -e "$macro"
    execute "$logs/combine_$sample.log" 0 restManager --c "$config/datasets/Combine.yaml" \
        --i "Dataset_${sample}_MM.root" --set vetoDataSet="Dataset_${sample}_Veto.root"
    execute "$logs/calibration_$sample.log" 0 restManager --c "$config/datasets/Calibration.yaml" \
        --i "Dataset_${sample}_Combined.root" --set calibration="$calibrationDataSet"
}

# Step 2: the datasets of the runs of the pairs, the log odds and the background (docs/Datasets.md)
if [ "$step" = "all" ] || [ "$step" = "datasets" ]; then
    changeTo "$outputDir/datasets" || exit 1
    # Each calibration with itself, its log odds with its own PDFs
    for run in "${calibrations[@]}"; do
        calibration=Calibration$run
        makeDataSets "$calibration" "$run" "Dataset_${calibration}_MM.root"
        execute "$logs/logodds_$calibration.log" 0 restManager --c "$config/datasets/LogOdds.yaml" \
            --i "Dataset_${calibration}_Combined_Calibrated.root" \
            --set reference="Dataset_${calibration}_Combined_Calibrated.root"
    done
    # Each background with its calibration: the log odds with the PDFs of the calibration, selected at 80 %
    # of the calibration, and its spectra before the selections and after the log odds
    for run in "${backgrounds[@]}"; do
        background=Background$run
        calibration=Calibration${calibrationOf[$run]}
        makeDataSets "$background" "$run" "Dataset_${calibration}_MM.root"
        execute "$logs/logodds_$background.log" 0 restManager --c "$config/datasets/LogOdds.yaml" \
            --i "Dataset_${background}_Combined_Calibrated.root" \
            --set reference="Dataset_${calibration}_Combined_Calibrated.root"
        execute "$logs/logoddsselection_$background.log" 0 restManager \
            --c "$config/datasets/LogOddsSelection.yaml" --i "Dataset_${background}_Combined_LogOdds.root" \
            --set reference="Dataset_${calibration}_Combined_LogOdds.root"
        for stage in Combined_Calibrated Combined_LogOddsSelected; do
            execute "$logs/plots_${background}_$stage.log" 0 restManager \
                --c "$config/datasets/BackgroundPlots.yaml" --set sample="${background}_$stage"
        done
    done
    # The background of all the runs together after the log odds: their LogOddsSelected datasets linked in
    # All and summed (BackgroundPlots.yaml with a pattern; the veto cut in its second row)
    if [ "${#backgrounds[@]}" -gt 0 ]; then
        doCommand mkdir -p All
        doCommand find All -maxdepth 1 -type l -delete
        for run in "${backgrounds[@]}"; do
            doCommand ln -sfn "../Dataset_Background${run}_Combined_LogOddsSelected.root" All/
        done
        changeTo All
        execute "$logs/plots_All.log" 0 restManager --c "$config/datasets/BackgroundPlots.yaml" \
            --set sample="Background*_Combined_LogOddsSelected" --set name=All
        changeTo ..
    fi
    [ "$dryRun" = "1" ] || echo "Datasets in $outputDir/datasets, background after the log odds in" \
        "$outputDir/datasets/All/BackgroundPlots_All.pdf; then HighLevel.sh for the BDT and the summary"
fi
