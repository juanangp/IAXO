#!/bin/bash
# Analysis of the data of IAXO-D1 (FEMDAQ files Run<run>_<tag>_<description>_<type>_<subrun>.root, FEM 0 the
# strips, FEM 1 the vetoes if any, type Calibration or Background), with the configurations of this
# repository (docs/Datasets.md), with vetoes (the IAXOLab) or without them (VETOES=0, e.g. the LSC), in two
# steps:
#   1. every file of the runs of the file of pairs not excluded (with ALL_RUNS=1, every file of every run of
#      the data dir, Calibration and Background): RawToTracks.yaml (Micromegas, R<run>_<subrun>_ANA_...) and
#      VetoAnalysis.yaml (vetoes, R<run>_<subrun>_VETO_...; not with VETOES=0), in the folder of its run
#      (<output dir>/<run>),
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
#        itself), <sample> Calibration<run> or Background<run>; with VETOES=0, Dataset_<sample>_MM.root and
#        _MM_Calibrated.root, and _MM instead of _Combined in the names below;
#      - the log odds of the Micromegas (datasets/LogOdds.yaml, the PDFs of the calibration: no training
#        with the background) of each run, a background selected at 80 % of its calibration
#        (datasets/LogOddsSelection.yaml: Dataset_Background<run>_Combined_LogOddsSelected.root);
#      every run of the pairs, or with APPEND=1 only those of the pairs added (or a background with another
#      calibration) since the last launch;
#      - the spectra of each background (datasets/BackgroundPlots.yaml) before the selections and after the
#        log odds (BackgroundPlots_Background<run>_Combined_*.pdf);
#      - the background of all the runs of the file after the log odds, without and with the veto cut (not
#        with VETOES=0; datasets/All/BackgroundPlots_All.pdf: counts and rates in r < 1, 2 cm and 1-7, 1-10
#        keV, spectra).
# The BDT, trained with all the runs of the file, and the summary are HighLevel.sh, after this one.
# Usage, from any folder (rest-for-physics-toolkit set up, e.g. source <install>/thisREST.sh):
#   IAXO/analysis/DataChain.sh <data dir> <output dir> <file of pairs> [jobs]
#   e.g. IAXO/analysis/DataChain.sh /data/iaxolab /scratch/iaxo-d1 /scratch/iaxo-d1/pairs.txt 16 \
#       2>&1 | tee chain.log
# jobs: restManager processes at a time in step 1 (8 by default; each needs ~1-2 GB of memory). The outputs
# are about as large as the inputs (~1 GB per file of 1.1 GB: ANA ~0.8 GB, VETO ~0.2 GB).
# Environment variables (optional):
#   SETUP: IAXOLab or LSC, the settings of that setup of IAXO-D1 (../setups/<SETUP>/setup.sh: VETOES,
#     RAW_TO_TRACKS_OPTIONS, RUN_OPTIONS), defaults of the variables below;
#   STEP: all (default), files (step 1 only) or datasets (step 2 only);
#   ALL_RUNS=1: step 1 on every file of every run of the data dir, the excluded subruns and the runs not in
#     the file of pairs included (by default only the files of the pairs not excluded);
#   VETOES: 1 (default), the runs have vetoes (FEM 1); 0, without vetoes: only the Micromegas;
#   RAW_TO_TRACKS_OPTIONS, VETO_OPTIONS: options of the two pipelines for every run, e.g.
#     "--set sampling=20ns";
#   RUN_OPTIONS: a file of options of RawToTracks.yaml per run (after RAW_TO_TRACKS_OPTIONS), e.g. the drift
#     field when it changes from run to run: a line per run or range of runs, the first line of the run
#     used, # a comment, e.g.
#       156-190  --set driftField=100V/cm
#       191      --set driftField=95V/cm --set sampling=20ns
#     (values with units without spaces); a run not in the file, only RAW_TO_TRACKS_OPTIONS. A file already
#     processed is not processed again when its options change: remove its .done marker;
#   APPEND=1: step 2 only on the runs of the pairs added to the file of pairs (state in datasets/state,
#     ReadPairs.sh): a new calibration, a new background, or a background with another calibration; the
#     runs already processed are kept. It stops if the configurations of datasets/ or the installation of
#     rest-for-physics-toolkit changed since the last complete launch, or if the excluded subruns of a run
#     already processed changed: those need a complete launch (without APPEND), which processes every run;
#   DRY_RUN=1: the commands are written (with the folder where each one runs), not launched; nothing is
#     created, and the files already processed (.done) are skipped as in a real launch.
# The readout of the vetoes (IAXO_D1_Vetoes
# of ../readouts/IAXO.root) is that of the run 346: check the DAQ channels of the vetoes of earlier runs
# (DaqID warnings of VetoAnalysis.yaml). Needs bash 4.3 or later (wait -n).

usage="Usage: DataChain.sh <data dir> <output dir> <file of pairs, e.g. <output dir>/pairs.txt> [jobs]"
dataDir=${1:?$usage}
outputDir=${2:?$usage}
pairsFile=${3:?$usage}
jobs=${4:-8}
config=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# The settings of a setup of IAXO-D1 (SETUP=IAXOLab or LSC: ../setups/<SETUP>/setup.sh), defaults of the
# environment variables
if [ -n "${SETUP:-}" ]; then
    setupDir=$(realpath -m "$config/../setups/$SETUP")
    if [ ! -f "$setupDir/setup.sh" ]; then
        echo "No setup $SETUP ($setupDir/setup.sh)"
        exit 1
    fi
    source "$setupDir/setup.sh"
fi
step=${STEP:-all}
dryRun=${DRY_RUN:-0}
vetoes=${VETOES:-1}
runOptionsFile=${RUN_OPTIONS:-}
allRuns=${ALL_RUNS:-0}
appendRuns=${APPEND:-0}
# The kind of the datasets of a run: the Micromegas combined with the vetoes, or the Micromegas alone
if [ "$vetoes" != "0" ] && [ "$vetoes" != "1" ]; then
    echo "VETOES must be 0 or 1"
    exit 1
fi
kind=Combined
[ "$vetoes" = "0" ] && kind=MM

# The readouts of the repository (restManager runs in the folder of each run)
readoutFile=$(cd "$config/../readouts" && pwd)/IAXO.root
dataDir=$(realpath -m "$dataDir")
outputDir=$(realpath -m "$outputDir")
pairsFile=$(realpath -m "$pairsFile")
logs=$outputDir/logs
source "$config/ReadPairs.sh"
if [ -n "$runOptionsFile" ]; then
    runOptionsFile=$(realpath -m "$runOptionsFile")
    if [ ! -f "$runOptionsFile" ]; then
        echo "No file of options per run $runOptionsFile (RUN_OPTIONS)"
        exit 1
    fi
fi

# The options of RawToTracks.yaml of a run in the file RUN_OPTIONS (empty if none): runOptions <run>
runOptions() {
    local run=$((10#$1)) range rest first last
    [ -z "$runOptionsFile" ] && return 0
    while read -r range rest; do
        [ -z "$range" ] || [[ $range == \#* ]] && continue
        if ! [[ $range =~ ^[0-9]+(-[0-9]+)?$ ]]; then
            echo "$runOptionsFile: wrong run or range '$range'" >&2
            continue
        fi
        first=$((10#${range%-*}))
        last=$((10#${range#*-}))
        if [ "$run" -ge "$first" ] && [ "$run" -le "$last" ]; then
            echo "${rest%%#*}"
            return 0
        fi
    done <"$runOptionsFile"
}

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

# Step 1: a file of the DAQ through RawToTracks.yaml and VetoAnalysis.yaml (not with VETOES=0, and with
# the options of its run in RUN_OPTIONS), in the folder of its run; the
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
    local options
    options=$(runOptions "$run")
    changeTo "$folder" || return 1
    if [ ! -f "$ana.done" ]; then
        [ "$dryRun" = "1" ] || echo "Start RawToTracks $base $options (log $logs/${base}_ANA.log)"
        if execute "$logs/${base}_ANA.log" 1 restManager --c "$config/RawToTracks.yaml" --i "$file" \
            --set "readoutFile=$readoutFile" $RAW_TO_TRACKS_OPTIONS $options; then
            [ "$dryRun" = "1" ] || [ ! -f "$ana" ] || touch "$ana.done"
        else
            echo "FAILED RawToTracks: $file (log $logs/${base}_ANA.log)"
        fi
    fi
    if [ "$vetoes" != "0" ] && [ ! -f "$veto.done" ]; then
        [ "$dryRun" = "1" ] || echo "Start VetoAnalysis $base (log $logs/${base}_VETO.log)"
        if execute "$logs/${base}_VETO.log" 1 restManager --c "$config/VetoAnalysis.yaml" --i "$file" \
            --set "readoutFile=$readoutFile" $VETO_OPTIONS; then
            [ "$dryRun" = "1" ] || [ ! -f "$veto" ] || touch "$veto.done"
        else
            echo "FAILED VetoAnalysis: $file (log $logs/${base}_VETO.log)"
        fi
    fi
    [ "$dryRun" = "1" ] || echo "Done $base"
}

if [ "$step" = "all" ] || [ "$step" = "files" ]; then
    # The runs of the pairs without their excluded subruns, or with ALL_RUNS=1 every file of the data dir
    filesRuns="${calibrations[*]} ${backgrounds[*]}"
    [ "$allRuns" = "1" ] && filesRuns=$runs
    running=0
    for run in $filesRuns; do
        folder=$outputDir/$run
        doCommand mkdir -p "$folder"
        printf -v run5 "%05d" "$run"
        for file in "$dataDir"/Run"${run5}"_*_[0-9][0-9][0-9].root; do
            [ -f "$file" ] || continue
            subrun=${file%.root}
            subrun=${subrun##*_}
            [ "$allRuns" != "1" ] && isExcluded "$subrun" "${excluded[$run]}" && continue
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
# the Micromegas and of the vetoes, combined, and calibrated with its calibration; with VETOES=0, of the
# Micromegas, calibrated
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
        doCommand ln -sfn "$ana" "$links/"
        [ "$vetoes" = "0" ] && continue
        veto=${ana%/*}/${name/_ANA_/_VETO_}
        [ -f "$veto" ] || echo "# Missing $veto: its events without veto data"
        [ -f "$veto" ] && doCommand ln -sfn "$veto" "$links/"
    done
    execute "$logs/dataset_${sample}_MM.log" 0 restManager --c "$config/datasets/DataSet.yaml" \
        --i "$links/R*_ANA_*.root" --o "Dataset_${sample}_MM.root" || runFailed=1
    if [ "$vetoes" = "0" ]; then
        execute "$logs/calibration_$sample.log" 0 restManager --c "$config/datasets/Calibration.yaml" \
            --i "Dataset_${sample}_MM.root" --set calibration="$calibrationDataSet" || runFailed=1
        return
    fi
    execute "$logs/dataset_${sample}_Veto.log" 0 restManager --c "$config/datasets/VetoDataSet.yaml" \
        --i "$links/R*_VETO_*.root" --o "Dataset_${sample}_Veto.root" || runFailed=1
    execute "$logs/combine_$sample.log" 0 restManager --c "$config/datasets/Combine.yaml" \
        --i "Dataset_${sample}_MM.root" --set vetoDataSet="Dataset_${sample}_Veto.root" || runFailed=1
    execute "$logs/calibration_$sample.log" 0 restManager --c "$config/datasets/Calibration.yaml" \
        --i "Dataset_${sample}_Combined.root" --set calibration="$calibrationDataSet" || runFailed=1
}

# Whether the datasets of a run are to be made: always in a complete launch; with APPEND=1, if its state
# (sampleState) is not the stored one (a run of a pair added, or a background with another calibration)
toProcess() {
    local sample=$1 state=$2
    [ "$appendRuns" = "1" ] || return 0
    [ -f "$stateDir/$sample" ] && [ "$(cat "$stateDir/$sample")" = "$state" ] || return 0
    echo "# $sample: already processed (APPEND=1), kept"
    return 1
}

# Stores the state of a run if all its datasets were made without error (runFailed 0; not with DRY_RUN=1),
# otherwise removes it (processed again by APPEND=1): storeState <sample> <state>
storeState() {
    [ "$dryRun" = "1" ] && return
    if [ "$runFailed" = "0" ]; then
        echo "$2" >"$stateDir/$1"
    else
        rm -f "$stateDir/$1"
        stepFailed=1
        echo "FAILED datasets of $1"
    fi
}

# Step 2: the datasets of the runs of the pairs, the log odds and the background (docs/Datasets.md)
if [ "$step" = "all" ] || [ "$step" = "datasets" ]; then
    plotVetoes=true
    [ "$vetoes" = "0" ] && plotVetoes=false
    stateDir=$outputDir/datasets/state
    signature=$(analysisSignature "$config" "$vetoes")
    if [ "$appendRuns" = "1" ]; then
        # The runs already processed must have been processed as they would be now
        if [ ! -f "$stateDir/signature" ] || [ "$(cat "$stateDir/signature")" != "$signature" ]; then
            echo "APPEND=1: no complete launch of step 2, or the configurations of datasets/ or the" \
                "installation changed since the last one: launch without APPEND"
            exit 1
        fi
        for run in "${calibrations[@]}" "${backgrounds[@]}"; do
            sample=$(sampleOf "$run")
            [ -f "$stateDir/$sample" ] || continue
            stored=$(cat "$stateDir/$sample")
            if [ "${stored%% calibration*}" != "excluded ${excluded[$run]:--}" ]; then
                echo "APPEND=1: the excluded subruns of $sample changed ($stored): launch without APPEND"
                exit 1
            fi
        done
    else
        # A complete launch: the state of the previous launches forgotten
        doCommand mkdir -p "$stateDir"
        doCommand find "$stateDir" -maxdepth 1 -type f -delete
    fi
    stepFailed=0
    changeTo "$outputDir/datasets" || exit 1
    # Each calibration with itself, its log odds with its own PDFs
    for run in "${calibrations[@]}"; do
        calibration=Calibration$run
        toProcess "$calibration" "$(sampleState "$run")" || continue
        runFailed=0
        makeDataSets "$calibration" "$run" "Dataset_${calibration}_MM.root"
        execute "$logs/logodds_$calibration.log" 0 restManager --c "$config/datasets/LogOdds.yaml" \
            --i "Dataset_${calibration}_${kind}_Calibrated.root" \
            --set reference="Dataset_${calibration}_${kind}_Calibrated.root" || runFailed=1
        storeState "$calibration" "$(sampleState "$run")"
    done
    # Each background with its calibration: the log odds with the PDFs of the calibration, selected at 80 %
    # of the calibration, and its spectra before the selections and after the log odds
    for run in "${backgrounds[@]}"; do
        background=Background$run
        calibration=Calibration${calibrationOf[$run]}
        toProcess "$background" "$(sampleState "$run")" || continue
        runFailed=0
        makeDataSets "$background" "$run" "Dataset_${calibration}_MM.root"
        execute "$logs/logodds_$background.log" 0 restManager --c "$config/datasets/LogOdds.yaml" \
            --i "Dataset_${background}_${kind}_Calibrated.root" \
            --set reference="Dataset_${calibration}_${kind}_Calibrated.root" || runFailed=1
        execute "$logs/logoddsselection_$background.log" 0 restManager \
            --c "$config/datasets/LogOddsSelection.yaml" --i "Dataset_${background}_${kind}_LogOdds.root" \
            --set reference="Dataset_${calibration}_${kind}_LogOdds.root" || runFailed=1
        for stage in Calibrated LogOddsSelected; do
            execute "$logs/plots_${background}_${kind}_$stage.log" 0 restManager \
                --c "$config/datasets/BackgroundPlots.yaml" --set sample="${background}_${kind}_$stage" \
                --set vetoes="$plotVetoes" || runFailed=1
        done
        storeState "$background" "$(sampleState "$run")"
    done
    # The background of all the runs together after the log odds: their LogOddsSelected datasets linked in
    # All and summed (BackgroundPlots.yaml with a pattern; the veto cut in its second row)
    if [ "${#backgrounds[@]}" -gt 0 ]; then
        doCommand mkdir -p All
        doCommand find All -maxdepth 1 -type l -delete
        for run in "${backgrounds[@]}"; do
            doCommand ln -sfn "../Dataset_Background${run}_${kind}_LogOddsSelected.root" All/
        done
        changeTo All
        execute "$logs/plots_All.log" 0 restManager --c "$config/datasets/BackgroundPlots.yaml" \
            --set sample="Background*_${kind}_LogOddsSelected" --set name=All --set vetoes="$plotVetoes"
        changeTo ..
    fi
    # A complete launch without errors: APPEND=1 can add pairs to it
    if [ "$appendRuns" != "1" ] && [ "$stepFailed" = "0" ] && [ "$dryRun" != "1" ]; then
        echo "$signature" >"$stateDir/signature"
    fi
    [ "$dryRun" = "1" ] || echo "Datasets in $outputDir/datasets, background after the log odds in" \
        "$outputDir/datasets/All/BackgroundPlots_All.pdf; then HighLevel.sh for the BDT and the summary"
fi
