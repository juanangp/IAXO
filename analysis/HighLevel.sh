#!/bin/bash
# High level analysis of the data of IAXO-D1, after DataChain.sh (its datasets of the runs of the file of
# pairs, in <output dir>/datasets): the selection of events with a BDT trained with all the runs of the file,
# and the summary (docs/Datasets.md):
#   1. the samples of the training (datasets/Training.yaml), merged from the combined and calibrated
#      datasets of the runs (links in datasets/training/signal and datasets/training/background): the
#      events of all the calibrations (55Fe and escape peaks, r < 1 cm) as signal,
#      Dataset_TrainingSignal_Combined_Calibrated.root, and of all the backgrounds (1-10 keV) as background,
#      Dataset_TrainingBackground_Combined_Calibrated.root;
#   2. two BDTs (datasets/TMVA.yaml) trained with them, each one two folds (the BDT trained with the even
#      eventIDs scores the odd ones and the other way round): BDT, of the Micromegas and the vetoes, and
#      BDTMM, of the Micromegas alone (the vetoes then only the simple veto cut, cuts.yaml:vetoes, as for the
#      simulations), kept in Dataset_TrainingSignal_Combined_BDT.root and _BDTMM.root;
#   3. all the events of each run classified by them (Dataset_<sample>_Combined_BDT.root, _BDTMM.root);
#      each background selected at 80 % of its calibration (datasets/Selection.yaml:
#      ..._BDT_Selected.root...);
#   4. the background of all the runs together after each BDT (datasets/AllBDT/BackgroundPlots_All_BDT.pdf
#      and _BDTMM.pdf, the veto cut in their second row), over the whole time of the runs;
#   5. the summary (datasets/DataChainSummary.C: calibrations, gain in time, efficiencies and background of
#      the log odds and of the BDTs; table in logs/summary.log, datasets/DataChainSummary.pdf), with the
#      check of the training: the efficiency and the background of the BDTs in the events of odd eventID
#      and of even eventID (each scored by the BDT of the other half): the efficiencies the same (a cut per
#      fold, Selection.yaml), the backgrounds compatible if both BDTs are equivalent.
# Usage, with the same output dir, file of pairs and VETOES as DataChain.sh:
#   IAXO/analysis/HighLevel.sh <output dir> <file of pairs> 2>&1 | tee highlevel.log
# A change of the file of pairs: DataChain.sh again (STEP=datasets), then this one.
# Environment variables (optional): SETUP, as DataChain.sh (IAXOLab or LSC); DRY_RUN=1, the commands
# are written, not launched; VETOES=0, runs without vetoes (DataChain.sh VETOES=0): the datasets
# Dataset_<sample>_MM_..., only the BDT of the Micromegas (BDTMM), no veto cut; APPEND=1,
# after DataChain.sh APPEND=1: the BDTs are not trained again,
# only the runs whose datasets DataChain.sh made since they were classified (the pairs added) are
# classified and selected with the BDTs of the last complete launch (state in datasets/state,
# ReadPairs.sh), then 4 and 5 as always; the summary checks the training (odd against even eventID) with
# the pairs of that training only (state/training_pairs.txt), the pairs added never seen by the BDTs. It
# stops if the configurations of datasets/ or the installation changed since the last complete launch.

usage="Usage: HighLevel.sh <output dir> <file of pairs, e.g. <output dir>/pairs.txt>"
outputDir=${1:?$usage}
pairsFile=${2:?$usage}
dryRun=${DRY_RUN:-0}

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
outputDir=$(realpath -m "$outputDir")
pairsFile=$(realpath -m "$pairsFile")
logs=$outputDir/logs
# The kind of the datasets of the runs (as DataChain.sh) and the BDTs
kind=Combined
bdts="BDT BDTMM"
plotVetoes=true
if [ "${VETOES:-1}" = "0" ]; then
    kind=MM
    bdts=BDTMM
    plotVetoes=false
fi
source "$config/ReadPairs.sh"
readPairs "$pairsFile" || exit 1
if [ "${#backgrounds[@]}" -eq 0 ]; then
    echo "No background in $pairsFile: no BDT"
    exit 1
fi

# The datasets of DataChain.sh
for run in "${calibrations[@]}" "${backgrounds[@]}"; do
    sample=Background$run
    [ -z "${calibrationOf[$run]}" ] && sample=Calibration$run
    file=$outputDir/datasets/Dataset_${sample}_${kind}_Calibrated.root
    if [ ! -f "$file" ] && [ "$dryRun" != "1" ]; then
        echo "No $file: launch DataChain.sh with $pairsFile (and the same VETOES) first"
        exit 1
    fi
done

# As in DataChain.sh: execute <log> <quiet> <command>..., doCommand <command>..., changeTo <folder>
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
doCommand() {
    if [ "$dryRun" = "1" ]; then
        printf '%q ' "$@"
        printf '\n'
    else
        "$@"
    fi
}
changeTo() {
    [ "$dryRun" = "1" ] && printf 'cd %q\n' "$1"
    [ "$dryRun" = "1" ] || cd "$1"
}

appendRuns=${APPEND:-0}
stateDir=$outputDir/datasets/state
signature=$(analysisSignature "$config" "${VETOES:-1}")
if [ "$appendRuns" = "1" ]; then
    stored=$(cat "$stateDir/highlevel.signature" 2>/dev/null)
    if [ "$stored" != "$signature" ]; then
        echo "APPEND=1: no complete launch of HighLevel.sh, or the configurations of datasets/ or the" \
            "installation changed since the last one: launch without APPEND"
        exit 1
    fi
else
    # A complete launch: the state of the previous classifications forgotten
    doCommand mkdir -p "$stateDir"
    doCommand find "$stateDir" -maxdepth 1 -name "highlevel*" -type f -delete
    doCommand rm -f "$stateDir/training_pairs.txt"
fi
highLevelFailed=0

changeTo "$outputDir/datasets" || exit 1
# A dataset of Training.yaml: generate <sample: signal or background> <output> <input pattern>
generate() {
    local name=${2#Dataset_}
    execute "$logs/training_${name%.root}.log" 0 restManager --c "$config/datasets/Training.yaml" \
        --set sample="$1" --i "$3" --o "$2"
}

# Whether a run is to be classified: always in a complete launch; with APPEND=1, if its datasets were made
# by DataChain.sh since it was classified (its state differs from that of its classification)
toClassify() {
    local sample=$1
    [ "$appendRuns" = "1" ] || return 0
    if [ -f "$stateDir/highlevel_$sample" ] && [ -f "$stateDir/$sample" ] &&
        [ "$(cat "$stateDir/highlevel_$sample")" = "$(cat "$stateDir/$sample")" ]; then
        echo "# $sample: already classified (APPEND=1), kept"
        return 1
    fi
    return 0
}

# Stores the state of a run when it was classified without error (not with DRY_RUN=1): classified <sample>
# <failed: 0 or 1>
classified() {
    [ "$dryRun" = "1" ] && return
    if [ "$2" = "0" ]; then
        cp "$stateDir/$1" "$stateDir/highlevel_$1" 2>/dev/null
    else
        rm -f "$stateDir/highlevel_$1"
        highLevelFailed=1
        echo "FAILED classification of $1"
    fi
}

if [ "$appendRuns" = "1" ]; then
    for bdt in $bdts; do
        if [ ! -f "Dataset_TrainingSignal_${kind}_$bdt.root" ] && [ "$dryRun" != "1" ]; then
            echo "APPEND=1: no trained BDT Dataset_TrainingSignal_${kind}_$bdt.root: launch without APPEND"
            exit 1
        fi
    done
    echo "# APPEND=1: the BDTs of the last complete launch, not trained again"
else
    # 1. The samples of the training: all the runs of the file, all their events
    for role in signal background; do
        doCommand mkdir -p "training/$role"
        doCommand find "training/$role" -maxdepth 1 -type l -delete
    done
    for run in "${calibrations[@]}"; do
        doCommand ln -sfn "../../Dataset_Calibration${run}_${kind}_Calibrated.root" training/signal/
    done
    for run in "${backgrounds[@]}"; do
        doCommand ln -sfn "../../Dataset_Background${run}_${kind}_Calibrated.root" training/background/
    done
    generate signal "Dataset_TrainingSignal_${kind}_Calibrated.root" "training/signal/*.root"
    generate background "Dataset_TrainingBackground_${kind}_Calibrated.root" "training/background/*.root"

    # 2. The BDTs, trained with them (the output keeps the BDT: the signal of the classifications)
    for bdt in $bdts; do
        vetoes=true
        [ "$bdt" = "BDTMM" ] && vetoes=false
        execute "$logs/tmva_Training_$bdt.log" 0 restManager --c "$config/datasets/TMVA.yaml" \
            --i "Dataset_TrainingSignal_${kind}_Calibrated.root" --set vetoes=$vetoes \
            --set signal="Dataset_TrainingSignal_${kind}_Calibrated.root" \
            --set background="Dataset_TrainingBackground_${kind}_Calibrated.root" || highLevelFailed=1
    done
    [ "$dryRun" = "1" ] || cp "$pairsFile" "$stateDir/training_pairs.txt"
fi

# 3. All the events of each run, classified by the BDTs; each background selected at 80 % of its
# calibration (with APPEND=1 only the runs of the pairs added)
for run in "${calibrations[@]}" "${backgrounds[@]}"; do
    sample=$(sampleOf "$run")
    toClassify "$sample" || continue
    failed=0
    for bdt in $bdts; do
        vetoes=true
        [ "$bdt" = "BDTMM" ] && vetoes=false
        execute "$logs/tmva_${sample}_$bdt.log" 0 restManager --c "$config/datasets/TMVA.yaml" \
            --i "Dataset_${sample}_${kind}_Calibrated.root" --set vetoes=$vetoes \
            --set signal="Dataset_TrainingSignal_${kind}_$bdt.root" || failed=1
        [ -n "${calibrationOf[$run]}" ] || continue
        execute "$logs/selection_${sample}_$bdt.log" 0 restManager \
            --c "$config/datasets/Selection.yaml" --i "Dataset_${sample}_${kind}_$bdt.root" \
            --set reference="Dataset_Calibration${calibrationOf[$run]}_${kind}_$bdt.root" || failed=1
    done
    classified "$sample" "$failed"
done

# 4. The background of all the runs after each BDT
doCommand mkdir -p AllBDT
doCommand find AllBDT -maxdepth 1 -type l -delete
for run in "${backgrounds[@]}"; do
    for bdt in $bdts; do
        doCommand ln -sfn "../Dataset_Background${run}_${kind}_${bdt}_Selected.root" AllBDT/
    done
done
changeTo AllBDT
for bdt in $bdts; do
    execute "$logs/plots_All_$bdt.log" 0 restManager --c "$config/datasets/BackgroundPlots.yaml" \
        --set sample="Background*_${kind}_${bdt}_Selected" --set name="All_$bdt" --set vetoes="$plotVetoes"
done
changeTo ..

# 5. The summary
# A complete launch without errors: APPEND=1 can add pairs to it
if [ "$appendRuns" != "1" ] && [ "$highLevelFailed" = "0" ] && [ "$dryRun" != "1" ]; then
    echo "$signature" >"$stateDir/highlevel.signature"
fi
# (the check of the training with the pairs of the last training)
summary=".x $config/datasets/DataChainSummary.C+(\".\", \"$pairsFile\", \"DataChainSummary.pdf\", "
summary+="\"$stateDir/training_pairs.txt\")"
execute "$logs/summary.log" 0 restRoot -l -b -q -e "$summary"
[ "$dryRun" = "1" ] || echo "BDTs, AllBDT/BackgroundPlots_All_*.pdf and DataChainSummary.pdf in" \
    "$outputDir/datasets"
