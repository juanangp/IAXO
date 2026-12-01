#!/bin/bash
# Analysis of the data of IAXO-D1 with vetoes (FEMDAQ files Run<run>_<tag>_<description>_<type>_<subrun>.root,
# FEM 0 the strips, FEM 1 the vetoes, type Calibration or Background), with the configurations of this
# repository (docs/Datasets.md), by campaigns: each background run is analysed with the last calibration run
# before it among the runs given, and with the BDTs of that campaign:
#   1. each file: RawToTracks.yaml (Micromegas, R<run>_<subrun>_ANA_...) and VetoAnalysis.yaml (vetoes,
#      R<run>_<subrun>_VETO_...), in the folder of its run (<output dir>/<run>), several files at a time; a
#      file already processed is skipped (a marker <output>.done is written when its restManager ends
#      without error), so the script can be launched again after a stop;
#   2. datasets (in <output dir>/datasets), for each campaign <N> (its calibration run):
#      - the calibration: Dataset_Calibration<N>_MM.root (Micromegas, datasets/DataSet.yaml),
#        _Veto.root (datasets/VetoDataSet.yaml), _Combined.root (datasets/Combine.yaml: the vetoes) and
#        _Combined_Calibrated.root (datasets/Calibration.yaml,
#        with the calibration of the campaign);
#      - the background of the campaign, all its files (links in <output dir>/campaigns/<N>), the same,
#        named after its runs <B> (joined by +, e.g. 339+342): Dataset_Background<B>_MM.root ...
#        _Combined_Calibrated.root, then its files (sorted by run and subrun) alternately in two halves, A
#        and B (datasets/Halves.yaml): Dataset_Background<B>-A_Combined_Calibrated.root and -B_...;
#      - two BDTs (datasets/TMVA.yaml): BDT, of the Micromegas and the vetoes, and BDTMM, of the Micromegas
#        alone (the vetoes then only the simple veto cut, cuts.yaml:vetoes, as for the simulations); each one
#        trained twice, with the calibration as signal and each half of the background
#        (Dataset_Calibration<N>-TrainA_Combined_BDT.root...), and each half classified by the BDT trained
#        with the other half (two-fold: no background event is classified by a BDT trained with it) and
#        selected at 80 % of the calibration (datasets/Selection.yaml: Dataset_Background<B>-A_Combined_BDT_
#        Selected.root...);
#      - the spectra of the background of the campaign (datasets/BackgroundPlots.yaml): before the BDTs and
#        after each one, the two halves summed (BackgroundPlots_Background<B>_Combined_*.pdf);
#      then the summary of the campaigns (datasets/DataChainSummary.C: runs of each campaign, calibrations,
#      gain in time, efficiencies, background rates; table in logs/summary.log, DataChainSummary.pdf).
# Usage, from any folder (rest-for-physics-toolkit set up, e.g. source <install>/thisREST.sh):
#   IAXO/analysis/DataChain.sh <data dir> <output dir> <runs> [jobs]
#   e.g. IAXO/analysis/DataChain.sh /data/iaxolab /scratch/iaxo-d1 "333-334 339@340 342 344 346" 16 \
#       2>&1 | tee chain.log
# runs: the runs to analyse, separated by spaces, each a run or a range first-last (both included), e.g.
#   "333-334 336 338-342 344 346"; a run without files in the data dir is warned and skipped. A run left out
#   of the list is not analysed nor used as calibration: e.g. without the calibrations 335 (its gain changed
#   during the run), 337 (a single file), 343 (no background before 344) and 345 (another mesh voltage),
#   the backgrounds 334 to 339 go with the calibration 333, 341 and 342 with 340, and 346 with 344. A
#   background without a calibration before it in the list is skipped (warned).
#   A background written <background>@<calibration> (e.g. 339@340) goes with that calibration instead,
#   also a later one (a background without a calibration before it); both runs are analysed, e.g.
#   "333-334 339@340 342 344 346": 334 with 333, 339 and 342 with 340, 346 with 344.
# jobs: restManager processes at a time in step 1 (8 by default; each needs ~1-2 GB of memory). The outputs
# are about as large as the inputs (~1 GB per file of 1.1 GB: ANA ~0.8 GB, VETO ~0.2 GB).
# Environment variables (optional):
#   STEP: all (default), files (step 1 only) or datasets (step 2 only);
#   RAW_TO_TRACKS_OPTIONS, VETO_OPTIONS: options of the two pipelines, e.g. "--set sampling=20ns";
#   DRY_RUN=1: the commands are written (with the folder where each one runs), not launched; nothing is
#     created, and the files already processed (.done) are skipped as in a real launch.
# A campaign needs at least two background files (the two halves). The readout of the vetoes (IAXO_D1_Vetoes
# of rest-common-readouts) is that of the run 346: check the DAQ channels of the vetoes of earlier runs
# (DaqID warnings of VetoAnalysis.yaml). Needs bash 4.3 or later (wait -n).

usage="Usage: DataChain.sh <data dir> <output dir> <runs, e.g. \"333-334 339@340 342 344 346\"> [jobs]"
dataDir=${1:?$usage}
outputDir=${2:?$usage}
runList=${3:?$usage}
jobs=${4:-8}
step=${STEP:-all}
dryRun=${DRY_RUN:-0}

config=$(realpath "${BASH_SOURCE[0]%/*}")
dataDir=$(realpath -m "$dataDir")
outputDir=$(realpath -m "$outputDir")
logs=$outputDir/logs

# The files of a run: Run<run>_<tag>_<description>_<type>_<subrun>.root
filePattern="_*_[0-9][0-9][0-9].root"

# The runs given: each a number, a range first-last or a background with its calibration
# background@calibration (checked before anything is created), sorted
runs=""
declare -A pairedCalibration
for item in $runList; do
    if [[ $item =~ ^([0-9]+)@([0-9]+)$ ]]; then
        background=$((10#${BASH_REMATCH[1]}))
        pairedCalibration[$background]=$((10#${BASH_REMATCH[2]}))
        runs+="$background ${pairedCalibration[$background]} "
    elif [[ $item =~ ^([0-9]+)-([0-9]+)$ ]]; then
        for ((run = 10#${BASH_REMATCH[1]}; run <= 10#${BASH_REMATCH[2]}; run++)); do runs+="$run "; done
    elif [[ $item =~ ^[0-9]+$ ]]; then
        runs+="$((10#$item)) "
    else
        echo "Wrong run '$item': a number, a range first-last or background@calibration"
        exit 1
    fi
done
runs=$(printf '%s\n' $runs | sort -n -u | tr '\n' ' ')

# Only the runs with files in the data dir, with their type (Calibration or Background) from the name of
# their first file
declare -A runType
withFiles=""
for run in $runs; do
    printf -v run5 "%05d" "$run"
    files=("$dataDir"/Run"${run5}"$filePattern)
    if [ ! -f "${files[0]}" ]; then
        echo "# No files of the run $run in $dataDir: skipped"
        continue
    fi
    base=${files[0]##*/}
    base=${base%_*}
    type=${base##*_}
    if [ "$type" != "Calibration" ] && [ "$type" != "Background" ]; then
        echo "# The run $run is of type $type (not Calibration nor Background): skipped"
        continue
    fi
    runType[$run]=$type
    withFiles+="$run "
done
runs=$withFiles
if [ -z "$runs" ]; then
    echo "No files of the runs $runList in $dataDir"
    exit 1
fi

# The runs given as background@calibration: the background and the calibration of the right types
for background in "${!pairedCalibration[@]}"; do
    paired=${pairedCalibration[$background]}
    if [ -n "${runType[$background]}" ] && [ "${runType[$background]}" != "Background" ]; then
        echo "Wrong pair $background@$paired: the run $background is not a background"
        exit 1
    fi
    if [ -n "${runType[$paired]}" ] && [ "${runType[$paired]}" != "Calibration" ]; then
        echo "Wrong pair $background@$paired: the run $paired is not a calibration"
        exit 1
    fi
done

# The campaigns: each background with the last calibration before it in the list, or with its calibration
# given (background@calibration)
declare -A campaignBackgrounds
campaigns=""
for run in $runs; do
    if [ "${runType[$run]}" = "Calibration" ]; then
        campaigns+="$run "
        campaignBackgrounds[$run]=""
    fi
done
calibration=""
for run in $runs; do
    if [ "${runType[$run]}" = "Calibration" ]; then
        calibration=$run
        continue
    fi
    paired=${pairedCalibration[$run]:-$calibration}
    if [ -n "${pairedCalibration[$run]}" ] && [ -z "${runType[$paired]}" ]; then
        echo "# Background $run: its calibration $paired has no files, skipped"
        runs=$(echo " $runs " | sed "s/ $run / /")
    elif [ -z "$paired" ]; then
        echo "# Background $run: no calibration before it in the runs given, skipped"
        runs=$(echo " $runs " | sed "s/ $run / /")
    else
        campaignBackgrounds[$paired]+="$run "
    fi
done
echo "# Runs: $runs"
for campaign in $campaigns; do
    backgrounds=${campaignBackgrounds[$campaign]}
    echo "# Campaign $campaign: calibration $campaign, background ${backgrounds:-none}"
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
        for file in "$dataDir"/Run"${run5}"$filePattern; do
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

# The datasets of a sample from the analysis outputs of a folder: of the Micromegas and of the vetoes,
# combined, and calibrated with the calibration of the campaign
#   makeDataSets <sample> <folder> <calibration dataset of the Micromegas>
makeDataSets() {
    local sample=$1 folder=$2 calibrationDataSet=$3
    local macro="REST_GenerateDataSet(\"$config/datasets/DataSet.yaml\", \"dataSet\","
    macro+=" \"Dataset_${sample}_MM.root\", \"$folder/R*_ANA_*.root\")"
    execute "$logs/dataset_${sample}_MM.log" 0 restRoot -l -b -q -e "$macro"
    macro="REST_GenerateDataSet(\"$config/datasets/VetoDataSet.yaml\", \"dataSet\","
    macro+=" \"Dataset_${sample}_Veto.root\", \"$folder/R*_VETO_*.root\")"
    execute "$logs/dataset_${sample}_Veto.log" 0 restRoot -l -b -q -e "$macro"
    execute "$logs/combine_$sample.log" 0 restManager --c "$config/datasets/Combine.yaml" \
        --i "Dataset_${sample}_MM.root" --set vetoDataSet="Dataset_${sample}_Veto.root"
    execute "$logs/calibration_$sample.log" 0 restManager --c "$config/datasets/Calibration.yaml" \
        --i "Dataset_${sample}_Combined.root" --set calibration="$calibrationDataSet"
}

# Step 2: datasets of each campaign (docs/Datasets.md), with its calibration and its BDTs
if [ "$step" = "all" ] || [ "$step" = "datasets" ]; then
    changeTo "$outputDir/datasets" || exit 1
    # The campaigns of the summary: <calibration>/<background runs joined by +>, the calibration alone
    # without background
    summaryCampaigns=""
    for campaign in $campaigns; do
        calibration=Calibration$campaign
        makeDataSets "$calibration" "$outputDir/$campaign" "Dataset_${calibration}_MM.root"

        # The background of the campaign: its files (links in one folder), its datasets, then its files
        # alternately in the halves A and B
        backgrounds=${campaignBackgrounds[$campaign]}
        if [ -z "$backgrounds" ]; then
            summaryCampaigns+="$campaign "
            continue
        fi
        files=()
        for run in $backgrounds; do
            for file in "$outputDir/$run"/R*_ANA_*.root; do
                [ -f "$file" ] && files+=("$file")
            done
        done
        if [ "${#files[@]}" -lt 2 ]; then
            echo "# Campaign $campaign: ${#files[@]} background files (ANA) of the runs $backgrounds," \
                "at least 2 are needed (two halves): background not analysed"
            summaryCampaigns+="$campaign "
            continue
        fi
        links=$outputDir/campaigns/$campaign
        doCommand mkdir -p "$links"
        # The links of a previous launch (the files of the campaign may have changed)
        doCommand find "$links" -maxdepth 1 -type l -delete
        for ana in "${files[@]}"; do
            name=${ana##*/}
            veto=${ana%/*}/${name/_ANA_/_VETO_}
            [ -f "$veto" ] || echo "# Missing $veto: its events without veto data in the background"
            doCommand ln -sfn "$ana" "$links/"
            [ -f "$veto" ] && doCommand ln -sfn "$veto" "$links/"
        done
        # The background named after its runs, e.g. Background339+342
        backgroundRuns=$(echo $backgrounds | tr ' ' '+')
        summaryCampaigns+="$campaign/$backgroundRuns "
        background=Background$backgroundRuns
        makeDataSets "$background" "$links" "Dataset_${calibration}_MM.root"
        for half in A B; do
            macro="REST_GenerateDataSet(\"$config/datasets/Halves.yaml\", \"half$half\","
            macro+=" \"Dataset_$background-${half}_Combined_Calibrated.root\","
            macro+=" \"Dataset_${background}_Combined_Calibrated.root\")"
            execute "$logs/dataset_$background-$half.log" 0 restRoot -l -b -q -e "$macro"
        done

        # The BDTs: BDT (Micromegas and vetoes) and BDTMM (Micromegas alone), each trained with each half
        # of the background (the calibration processed keeps the BDT trained), each half classified by
        # the BDT of the other half and selected at 80 % of the calibration
        for bdt in BDT BDTMM; do
            vetoes=true
            [ "$bdt" = "BDTMM" ] && vetoes=false
            for half in A B; do
                execute "$logs/tmva_$calibration-Train${half}_$bdt.log" 0 restManager \
                    --c "$config/datasets/TMVA.yaml" --i "Dataset_${calibration}_Combined_Calibrated.root" \
                    --o "Dataset_${calibration}-Train${half}_Combined_$bdt.root" --set vetoes=$vetoes \
                    --set signal="Dataset_${calibration}_Combined_Calibrated.root" \
                    --set background="Dataset_$background-${half}_Combined_Calibrated.root"
            done
            for half in A B; do
                other=B
                [ "$half" = "B" ] && other=A
                sample=$background-$half
                trained=Dataset_${calibration}-Train${other}_Combined_$bdt.root
                execute "$logs/tmva_${sample}_$bdt.log" 0 restManager --c "$config/datasets/TMVA.yaml" \
                    --i "Dataset_${sample}_Combined_Calibrated.root" --set vetoes=$vetoes \
                    --set signal="$trained"
                execute "$logs/selection_${sample}_$bdt.log" 0 restManager \
                    --c "$config/datasets/Selection.yaml" --i "Dataset_${sample}_Combined_$bdt.root" \
                    --set reference="$trained"
            done
        done
        # The spectra of the background of the campaign (the two halves summed)
        execute "$logs/plots_${background}_Combined_Calibrated.log" 0 restManager \
            --c "$config/datasets/BackgroundPlots.yaml" --set sample="${background}_Combined_Calibrated"
        for stage in Combined_BDT_Selected Combined_BDTMM_Selected; do
            execute "$logs/plots_${background}_$stage.log" 0 restManager \
                --c "$config/datasets/BackgroundPlots.yaml" --set sample="$background-*_$stage" \
                --set name="${background}_$stage"
        done
    done
    # Summary of the campaigns: table and DataChainSummary.pdf (datasets/DataChainSummary.C)
    execute "$logs/summary.log" 0 restRoot -l -b -q -e \
        ".x $config/datasets/DataChainSummary.C+(\".\", \"${summaryCampaigns% }\")"
    [ "$dryRun" = "1" ] || echo "Datasets, plots and DataChainSummary.pdf in $outputDir/datasets"
fi
