#!/bin/bash
# Analysis of the data of IAXO-D1 with vetoes (FEMDAQ files Run<run>_<tag>_<description>_<type>_<subrun>.root,
# FEM 0 the strips, FEM 1 the vetoes), with the configurations of this repository (docs/Datasets.md), by
# campaigns: a calibration and the background runs taken after it, analysed with that calibration and their
# own BDT (the gain may change from a campaign to another):
#   1. each file: RawToTracks.yaml (Micromegas, R<run>_<subrun>_ANA_...) and VetoAnalysis.yaml (vetoes,
#      R<run>_<subrun>_VETO_...), in the folder of its campaign (<output dir>/<campaign>), several files at a
#      time; a file already processed is skipped (a marker <output>.done is written when its restManager ends
#      without error), so the script can be launched again after a stop;
#   2. datasets (in <output dir>/datasets), for each campaign: its calibration and its background,
#      Micromegas and vetoes, combined (Combine.yaml), calibrated with the calibration of the campaign
#      (Calibration.yaml), the BDT of the Micromegas and the vetoes (TMVA.yaml) trained with the calibration
#      of the campaign as signal and its background, and the BDT of the Micromegas alone (TMVA.yaml
#      vetoes=false, datasets <sample>-Vetoes-MMBDT, the vetoes then only the simple veto cut, as for the
#      simulations), the selection at 80 % of that calibration
#      (Selection.yaml) and the spectra (BackgroundPlots.yaml) before and after the BDT; then the spectrum of
#      all the campaigns selected together, and the summary of the campaigns (datasets/DataChainSummary.C:
#      calibrations, gain in time, background rates; table in logs/summary.log, DataChainSummary.pdf).
# Usage, from any folder (rest-for-physics-toolkit set up, e.g. source <install>/thisREST.sh):
#   IAXO/analysis/DataChain.sh <data dir> <output dir> [jobs]
#   e.g. IAXO/analysis/DataChain.sh /data/iaxolab /scratch/iaxo-d1 16 2>&1 | tee chain.log
# jobs: restManager processes at a time in step 1 (8 by default; each needs ~1-2 GB of memory). The outputs
# are about as large as the inputs (~1 GB per file of 1.1 GB: ANA ~0.8 GB, VETO ~0.2 GB).
# Environment variables (optional):
#   CAMPAIGNS: the campaigns, separated by spaces, each the calibration runs and the background runs
#     separated by ":" (runs separated by ","), e.g. "343,344,345:346"; the campaign is named after its first
#     calibration run (samples Calibration<run> and Background<run>). Default: the runs with vetoes of
#     October and November 2026 (below): each background with the last good calibration before it; left
#     out the runs 317 and 318 and the calibrations 337 (one file, ~3000 events: its background 338, 339
#     goes with the calibration 335), 343 and 344 (346 with 345, the one right before it);
#   STEP: all (default), files (step 1 only) or datasets (step 2 only);
#   RAW_TO_TRACKS_OPTIONS, VETO_OPTIONS: options of the two pipelines, e.g. "--set sampling=20ns";
#   DRY_RUN=1: the commands are written (with the folder where each one runs), not launched; nothing is
#     created, and the files already processed (.done) are skipped as in a real launch.
# The BDT of a campaign is trained with its whole background: its selection on that background is optimistic
# (a background run left out of the campaign can be classified with its trained BDT, Dataset_Calibration<run>-
# Vetoes_TMVA.root as signal of TMVA.yaml, as in docs/Datasets.md). The readout of the vetoes (IAXO_D1_Vetoes
# of rest-common-readouts) is that of the run 346: check the DAQ channels of the vetoes of earlier runs (DaqID
# warnings of VetoAnalysis.yaml). Needs bash 4.3 or later (wait -n).

dataDir=${1:?"Usage: DataChain.sh <data dir> <output dir> [jobs]"}
outputDir=${2:?"Usage: DataChain.sh <data dir> <output dir> [jobs]"}
jobs=${3:-8}
step=${STEP:-all}
campaigns=${CAMPAIGNS:-"333:334 335:336,338,339 340:341,342 345:346"}
dryRun=${DRY_RUN:-0}

config=$(realpath "${BASH_SOURCE[0]%/*}")
dataDir=$(realpath -m "$dataDir")
outputDir=$(realpath -m "$outputDir")
logs=$outputDir/logs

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

# Changes to a folder (written with DRY_RUN=1)
changeTo() {
    [ "$dryRun" = "1" ] && printf 'cd %q\n' "$1"
    [ "$dryRun" = "1" ] || cd "$1"
}

# Step 1: a file of the DAQ through RawToTracks.yaml and VetoAnalysis.yaml, in the folder of its campaign;
# the output of each restManager only to its log (several at a time), the screen says when each one starts
# and ends (follow one with tail -f <log>)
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
    for campaign in $campaigns; do
        calibrationRuns=${campaign%%:*}
        name=${calibrationRuns%%,*}
        folder=$outputDir/$name
        if [ "$dryRun" = "1" ]; then
            printf 'mkdir -p %q\n' "$folder"
        else
            mkdir -p "$folder"
        fi
        for run in ${campaign//[:,]/ }; do
            printf -v run5 "%05d" "$run"
            found=0
            for file in "$dataDir"/Run"${run5}"_*_[0-9][0-9][0-9].root; do
                [ -f "$file" ] || continue
                found=1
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
            [ "$found" -eq 1 ] || echo "# No files of the run $run in $dataDir"
        done
    done
    wait
fi

# Step 2: datasets of each campaign (docs/Datasets.md), with its calibration and its BDT
if [ "$step" = "all" ] || [ "$step" = "datasets" ]; then
    changeTo "$outputDir/datasets" || exit 1
    for campaign in $campaigns; do
        calibrationRuns=${campaign%%:*}
        name=${calibrationRuns%%,*}
        folder=$outputDir/$name
        calibration=Calibration$name
        background=Background$name
        for type in Calibration Background; do
            sample=$type$name
            macro="REST_GenerateDataSet(\"$config/datasets/DataSet.yaml\", \"dataSet\","
            macro+=" \"Dataset_$sample.root\", \"$folder/R*_ANA_*_$type.root\")"
            execute "$logs/dataset_$sample.log" 0 restRoot -l -b -q -e "$macro"
            macro="REST_GenerateDataSet(\"$config/datasets/VetoDataSet.yaml\", \"dataSet\","
            macro+=" \"Dataset_${sample}_Veto.root\", \"$folder/R*_VETO_*_$type.root\")"
            execute "$logs/dataset_${sample}_veto.log" 0 restRoot -l -b -q -e "$macro"
            execute "$logs/combine_$sample.log" 0 restManager --c "$config/datasets/Combine.yaml" \
                --i "Dataset_$sample.root" --set vetoDataSet="Dataset_${sample}_Veto.root"
            execute "$logs/calibration_$sample.log" 0 restManager --c "$config/datasets/Calibration.yaml" \
                --i "Dataset_$sample-Vetoes.root" --set calibration="Dataset_$calibration.root"
        done
        # The BDT trained with the calibration and the background of the campaign, then the background
        # classified with it (the calibration processed keeps the trained BDT)
        execute "$logs/tmva_$calibration.log" 0 restManager --c "$config/datasets/TMVA.yaml" \
            --i "Dataset_$calibration-Vetoes_Calibrated.root" \
            --set signal="Dataset_$calibration-Vetoes_Calibrated.root" \
            --set background="Dataset_$background-Vetoes_Calibrated.root"
        execute "$logs/tmva_$background.log" 0 restManager --c "$config/datasets/TMVA.yaml" \
            --i "Dataset_$background-Vetoes_Calibrated.root" \
            --set signal="Dataset_$calibration-Vetoes_TMVA.root"
        execute "$logs/selection_$background.log" 0 restManager --c "$config/datasets/Selection.yaml" \
            --i "Dataset_$background-Vetoes_TMVA.root" \
            --set reference="Dataset_$calibration-Vetoes_TMVA.root"
        # The BDT of the Micromegas alone (TMVA.yaml vetoes=false, as for the simulations) trained the same
        # way, the vetoes then the simple veto cut of BackgroundPlots.yaml: datasets <sample>-Vetoes-MMBDT
        execute "$logs/tmva_$calibration-MMBDT.log" 0 restManager --c "$config/datasets/TMVA.yaml" \
            --i "Dataset_$calibration-Vetoes_Calibrated.root" \
            --o "Dataset_$calibration-Vetoes-MMBDT_TMVA.root" \
            --set vetoes=false --set signal="Dataset_$calibration-Vetoes_Calibrated.root" \
            --set background="Dataset_$background-Vetoes_Calibrated.root"
        execute "$logs/tmva_$background-MMBDT.log" 0 restManager --c "$config/datasets/TMVA.yaml" \
            --i "Dataset_$background-Vetoes_Calibrated.root" \
            --o "Dataset_$background-Vetoes-MMBDT_TMVA.root" \
            --set vetoes=false --set signal="Dataset_$calibration-Vetoes-MMBDT_TMVA.root"
        execute "$logs/selection_$background-MMBDT.log" 0 restManager --c "$config/datasets/Selection.yaml" \
            --i "Dataset_$background-Vetoes-MMBDT_TMVA.root" \
            --set reference="Dataset_$calibration-Vetoes-MMBDT_TMVA.root"
        for sample in "$background-Vetoes_Calibrated" "$background-Vetoes_Selected" \
            "$background-Vetoes-MMBDT_Selected"; do
            execute "$logs/plots_$sample.log" 0 restManager --c "$config/datasets/BackgroundPlots.yaml" \
                --set sample="$sample"
        done
    done
    # All the campaigns together (a pattern of the selected datasets), with each BDT
    for sample in "Background*-Vetoes_Selected" "Background*-Vetoes-MMBDT_Selected"; do
        execute "$logs/plots_all${sample#Background\*}.log" 0 restManager \
            --c "$config/datasets/BackgroundPlots.yaml" --set sample="$sample"
    done
    # Summary of the campaigns: table and DataChainSummary.pdf (datasets/DataChainSummary.C)
    execute "$logs/summary.log" 0 restRoot -l -b -q -e ".x $config/datasets/DataChainSummary.C+"
    [ "$dryRun" = "1" ] || echo "Datasets, plots and DataChainSummary.pdf in $outputDir/datasets"
fi
