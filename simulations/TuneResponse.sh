#!/bin/bash
# Tuning of the response of the Micromegas (Geant4ToRaw.yaml) against a calibration of the data: the
# simulated 55Fe (Calibration.yaml) through Geant4ToRaw.yaml with the options given, RawToTracks.yaml,
# its dataset and its calibration, compared with the dataset of the data by CompareSimData.C (means of the
# observables, Kolmogorov-Smirnov probabilities, figures). One point of a tuning per call, from the parent
# folder of the repository, with the outputs in <tuning dir>/<name>/:
#   IAXO/simulations/TuneResponse.sh <tuning dir> <name> <data dataset> [options of Geant4ToRaw.yaml]
# e.g. the response with the transport table and with the transverse diffusion 10 % larger:
#   IAXO/simulations/TuneResponse.sh tuning Table tuning/Dataset_Run344_MM_Calibrated.root
#   IAXO/simulations/TuneResponse.sh tuning T065 tuning/Dataset_Run344_MM_Calibrated.root \
#       --set transport=fixed --set transDiff=0.065
# <name> without "_" (a sample of the datasets). The data dataset: Dataset_<sample>_MM_Calibrated.root of
# the data processed with RawToTracks.yaml in the same conditions (docs/Response.md).
# Environment variables: G4_INPUT (restG4 file of the 55Fe, Run00001_fe55_calibration_IAXO.root),
# ANA_OPTIONS (options of RawToTracks.yaml, e.g. "--set driftVelocity=30mm/us", as for the data), EVENTS
# (50000: the first restG4 events used, 0 all), THREADS (16). Only the raw signals are stored (storeAll
# false), the RAW file is removed once RawToTracks.yaml has read it (KEEP_RAW=1 keeps it).

set -euo pipefail

if [ $# -lt 3 ]; then
    sed -n '2,19p' "$0"
    exit 1
fi

tuning=$1
name=$2
data=$(realpath "$3")
shift 3
if [[ "$name" == *_* ]]; then
    echo "TuneResponse.sh: the name '$name' cannot contain '_'" >&2
    exit 1
fi

repo=$(cd "$(dirname "$0")/.." && pwd)
g4Input=$(realpath "${G4_INPUT:-Run00001_fe55_calibration_IAXO.root}")
threads=${THREADS:-16}
events=${EVENTS:-50000}
dir=$tuning/$name
mkdir -p "$dir"

raw=$dir/R00001_RAW_${name}_IAXO.root
ana=$dir/R00001_ANA_${name}_IAXO.root

restManager --c "$repo/simulations/Geant4ToRaw.yaml" --i "$g4Input" --o "$raw" --j "$threads" \
    --e "$events" --set storeAll=false "$@" 2>&1 | tee "$dir/raw.log"
restManager --c "$repo/analysis/RawToTracks.yaml" --i "$raw" --o "$ana" --j "$threads" \
    --set input=simulation ${ANA_OPTIONS:-} 2>&1 | tee "$dir/ana.log"
[ "${KEEP_RAW:-0}" = 1 ] || rm -f "$raw"

cd "$dir"
restManager --c "$repo/analysis/datasets/DataSet.yaml" --i "$(basename "$ana")" \
    --o "Dataset_${name}_MM.root" 2>&1 | tee dataset.log
restManager --c "$repo/analysis/datasets/Calibration.yaml" --i "Dataset_${name}_MM.root" \
    --set calibration="Dataset_${name}_MM.root" 2>&1 | tee calibration.log
restRoot -l -b -q -e ".x $repo/analysis/datasets/CompareSimData.C(\"Dataset_${name}_MM_Calibrated.root\", \
\"$data\", \"CompareSimData_${name}.pdf\")" 2>&1 | tee compare.log
