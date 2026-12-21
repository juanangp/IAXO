#!/bin/bash
# The whole chain of a simulation of IAXO-D1 (docs/Datasets.md, Simulations), from its restG4 file to its
# selected datasets and background plots, in <output dir> (the datasets in <output dir>/datasets):
#   1. the raw signals of the Micromegas (Geant4ToRaw.yaml, its defaults: the response tuned to the data,
#      docs/Response.md; only the raw signals stored) and their tracks (RawToTracks.yaml); with VETOES=1
#      (cosmic rays) also the signals of the vetoes (Geant4ToRawVetoes.yaml, VetoAnalysis.yaml): not used
#      by the selections (the origin of a background is known from its simulation), kept to see whether a
#      veto cut would reject the events selected;
#   2. the dataset of the Micromegas (DataSet.yaml), combined with that of the vetoes (VetoDataSet.yaml,
#      Combine.yaml) with VETOES=1, calibrated with the simulated 55Fe (Calibration.yaml);
#   3. the selections without the vetoes: the BDT of the Micromegas alone trained with the data (TMVA.yaml
#      vetoes=false, the BDT kept in the dataset BDT) at the 80 % of the calibration of the data processed
#      by it (Selection.yaml, reference BDT_REFERENCE), and the log odds with the simulated 55Fe as reference
#      (LogOdds.yaml, LogOddsSelection.yaml);
#   4. the background plots of both selections (BackgroundPlots.yaml, with TIME; with VETOES=1 also after
#      the veto cut) and with VETOES=1 the veto peaks of the events selected (VetoWindows.C,
#      VetoWindowEvents, all the events, those rejected by the veto cut too).
# From the parent folder of the repository (the readouts and the optical responses are relative to it):
#   IAXO/simulations/SimulationChain.sh <output dir> <name> <restG4 file> 2>&1 | tee chain_<name>.log
# <name> without "_" (the sample of the datasets, e.g. Fe55, U238Body, NeutronsHENSA). The simulated 55Fe is
# the calibration of the others: its chain first (name Fe55, calibrated with itself; no selection, no plots).
# Environment variables: BDT (dataset keeping the BDT of the Micromegas alone trained with the data, e.g.
# <data dir>/datasets/Dataset_TrainingSignal_Combined_BDTMM.root of HighLevel.sh) and BDT_REFERENCE (the
# calibration of the data processed by it, e.g. Dataset_Calibration344_Combined_BDTMM.root): without them
# no BDT; CALIBRATION (dataset directory of the simulated 55Fe, <output dir>/datasets by default);
# VETOES=1 (the vetoes too); TIME (time of BackgroundPlots.yaml: exposureTime, the default,
# or "" for no plots); THREADS (64); RAW_OPTIONS, VETO_OPTIONS and ANA_OPTIONS (options of Geant4ToRaw.yaml,
# Geant4ToRawVetoes.yaml and RawToTracks.yaml, e.g. ANA_OPTIONS="--set driftVelocity=30mm/us" as the data);
# KEEP_RAW=1 keeps the RAW files (removed once analysed); STEP=datasets starts at 2 (the ANA and VETO
# files already made).

set -euo pipefail

if [ $# -lt 3 ]; then
    sed -n '2,30p' "$0"
    exit 1
fi

outputDir=$(realpath -m "$1")
name=$2
g4File=$(realpath "$3")
if [[ "$name" == *_* ]]; then
    echo "SimulationChain.sh: the name '$name' cannot contain '_'" >&2
    exit 1
fi

repo=$(cd "$(dirname "$0")/.." && pwd)
threads=${THREADS:-64}
vetoes=${VETOES:-0}
time=${TIME-exposureTime}
step=${STEP:-raw}
calibrationDir=$(realpath -m "${CALIBRATION:-$outputDir/datasets}")
mkdir -p "$outputDir/datasets" "$outputDir/logs"
logs=$outputDir/logs

# The restG4 file linked with the name of the sample: the tags of the input formats (runTag = name)
g4=$outputDir/Run00001_${name}_IAXO.root
ln -sfn "$g4File" "$g4"
raw=$outputDir/R00001_RAW_${name}_IAXO.root
ana=$outputDir/R00001_ANA_${name}_IAXO.root
vetoRaw=$outputDir/R00001_VETORAW_${name}_IAXO.root
veto=$outputDir/R00001_VETO_${name}_IAXO.root

# 1. Raw signals and their analysis
if [ "$step" = "raw" ]; then
    restManager --c "$repo/simulations/Geant4ToRaw.yaml" --i "$g4" --o "$raw" --j "$threads" \
        --set storeAll=false ${RAW_OPTIONS:-} 2>&1 | tee "$logs/raw_$name.log"
    restManager --c "$repo/analysis/RawToTracks.yaml" --i "$raw" --o "$ana" --j "$threads" \
        --set input=simulation ${ANA_OPTIONS:-} 2>&1 | tee "$logs/ana_$name.log"
    [ "${KEEP_RAW:-0}" = 1 ] || rm -f "$raw"
    if [ "$vetoes" = 1 ]; then
        restManager --c "$repo/simulations/Geant4ToRawVetoes.yaml" --i "$g4" --o "$vetoRaw" --j "$threads" \
            ${VETO_OPTIONS:-} 2>&1 | tee "$logs/vetoraw_$name.log"
        restManager --c "$repo/analysis/VetoAnalysis.yaml" --i "$vetoRaw" --o "$veto" --j "$threads" \
            --set input=simulation 2>&1 | tee "$logs/veto_$name.log"
        [ "${KEEP_RAW:-0}" = 1 ] || rm -f "$vetoRaw"
    fi
fi

# 2. Datasets, calibrated with the simulated 55Fe
cd "$outputDir/datasets"
datasets=$repo/analysis/datasets
restManager --c "$datasets/DataSet.yaml" --i "$ana" --o "Dataset_${name}_MM.root" \
    2>&1 | tee "$logs/dataset_$name.log"
kind=MM
if [ "$vetoes" = 1 ]; then
    restManager --c "$datasets/VetoDataSet.yaml" --i "$veto" --o "Dataset_${name}_Veto.root" \
        2>&1 | tee "$logs/vetodataset_$name.log"
    restManager --c "$datasets/Combine.yaml" --i "Dataset_${name}_MM.root" \
        --set vetoDataSet="Dataset_${name}_Veto.root" 2>&1 | tee "$logs/combine_$name.log"
    kind=Combined
fi
calibration=$calibrationDir/Dataset_Fe55_MM.root
[ "$name" = "Fe55" ] && calibration=Dataset_Fe55_MM.root
restManager --c "$datasets/Calibration.yaml" --i "Dataset_${name}_${kind}.root" \
    --set calibration="$calibration" 2>&1 | tee "$logs/calibration_$name.log"

# 3. Selections: the BDT trained with the data, the log odds of the simulated 55Fe
samples=()
if [ -n "${BDT:-}" ] && [ -n "${BDT_REFERENCE:-}" ]; then
    restManager --c "$datasets/TMVA.yaml" --i "Dataset_${name}_${kind}_Calibrated.root" --set vetoes=false \
        --set signal="$(realpath "$BDT")" 2>&1 | tee "$logs/tmva_$name.log"
    restManager --c "$datasets/Selection.yaml" --i "Dataset_${name}_${kind}_BDTMM.root" \
        --set reference="$(realpath "$BDT_REFERENCE")" 2>&1 | tee "$logs/selection_$name.log"
    samples+=("${name}_${kind}_BDTMM_Selected")
else
    echo "SimulationChain.sh: no BDT or BDT_REFERENCE, no selection with the BDT"
fi
logOddsReference=$calibrationDir/Dataset_Fe55_MM_Calibrated.root
logOddsSelection=$calibrationDir/Dataset_Fe55_MM_LogOdds.root
if [ "$name" = "Fe55" ]; then
    logOddsReference=Dataset_Fe55_MM_Calibrated.root
    logOddsSelection=Dataset_Fe55_MM_LogOdds.root
fi
restManager --c "$datasets/LogOdds.yaml" --i "Dataset_${name}_${kind}_Calibrated.root" \
    --set reference="$logOddsReference" 2>&1 | tee "$logs/logodds_$name.log"
restManager --c "$datasets/LogOddsSelection.yaml" --i "Dataset_${name}_${kind}_LogOdds.root" \
    --set reference="$logOddsSelection" 2>&1 | tee "$logs/logoddsselection_$name.log"
samples+=("${name}_${kind}_LogOddsSelected")

# 4. Background plots and veto peaks
[ "$name" = "Fe55" ] && exit 0
plotVetoes=false
[ "$vetoes" = 1 ] && plotVetoes=true
if [ -n "$time" ]; then
    for sample in "${samples[@]}"; do
        restManager --c "$datasets/BackgroundPlots.yaml" --set sample="$sample" --set time="$time" \
            --set vetoes="$plotVetoes" 2>&1 | tee "$logs/plots_$sample.log"
    done
fi
if [ "$vetoes" = 1 ]; then
    # Compiled in a folder of this sample: a library built elsewhere keeps the macro path relative to the
    # folder it was built from, and chains running in parallel do not build the same library
    buildDir=$outputDir/aclic/$name
    mkdir -p "$buildDir"
    for sample in "${samples[@]}"; do
        restRoot -l -b -q -e "gSystem->SetBuildDir(\"$buildDir\", true)" -e ".L $datasets/VetoWindows.C+" \
            -e "VetoWindowEvents(\"Dataset_$sample.root\", -40, 63, -1, false)" \
            2>&1 | tee "$logs/vetowindows_$sample.log"
    done
fi
