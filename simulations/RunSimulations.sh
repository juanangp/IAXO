#!/bin/bash
# The simulated backgrounds of IAXO-D1 through the whole chain with the response of Geant4ToRaw.yaml
# (SimulationChain.sh), in parallel in the terminal (no batch system), and new cosmic simulations (the
# neutrons of HENSA in the IAXOLab, the gammas of CRY) made first by restG4, then through the same chain.
# Selected without the vetoes (BDT and log odds of the Micromegas alone; the origin of a background is that
# of its simulation); the cosmic rays with the signals of the vetoes, to see whether a veto cut rejects them:
#   1. at once: the restG4 of the new simulations (Cosmics.yaml, in <output dir>): NeutronsHENSA
#      (generator cosmic, HENSA_EVENTS events stored) and GammasCRY (cryParticles=gammas, GAMMAS_EVENTS),
#      stopped at G4_TIME with the events stored; and the chain of the simulated 55Fe (Fe55), the calibration
#      and the log odds reference of the others;
#   2. after the 55Fe, the chains of U238Body, K40Pipe, GammasPosition3, MuonsCRY, NeutronsCRY, from the
#      restG4 files already made (Geant4 unchanged, only the response), all at once;
#   3. the chain of each new simulation when its restG4 ends.
# From the parent folder of the repository, with the REST environment loaded, in a terminal that stays open
# (it lasts days):
#   G4_DIR=simulations/g4 IAXO/simulations/RunSimulations.sh <output dir> 2>&1 | tee run_simulations.log
# Outputs in <output dir> (datasets in <output dir>/datasets, the log of each job in <output dir>/logs/
# <job>.log, the start and the end of each job in run_simulations.log). A failed job stops only itself and
# the jobs waiting for it.
# Environment variables: BDT, BDT_REFERENCE (SimulationChain.sh; without them only the log odds); G4_DIR
# (folder of the restG4 files of 2, the launch folder by default); THREADS (32, of each chain); G4_THREADS
# (96, of each restG4); HENSA_EVENTS (40000: ~1750 h of the IAXOLab, ~2.8 times the 633.5 h of the four
# pairs of data; 2.2 days with 96 threads); HENSA_SPECTRUM (hensa_cosmics_indoor_10gev_sincos2);
# GAMMAS_EVENTS (20000, as the neutrons of CRY: 1367 h); G4_TIME (130h); SAMPLES (the samples of 2 and 3,
# all by default, e.g. SAMPLES="NeutronsHENSA GammasCRY"); DRY_RUN=1 prints the commands.

set -uo pipefail

if [ $# -lt 1 ]; then
    sed -n '2,25p' "$0"
    exit 1
fi

outputDir=$(realpath -m "$1")
repo=$(cd "$(dirname "$0")/.." && pwd)
chain=$repo/simulations/SimulationChain.sh
g4Dir=$(realpath "${G4_DIR:-.}")
threads=${THREADS:-32}
g4Threads=${G4_THREADS:-96}
g4Time=${G4_TIME:-130h}
hensaSpectrum=${HENSA_SPECTRUM:-hensa_cosmics_indoor_10gev_sincos2}
samples=${SAMPLES:-"U238Body K40Pipe GammasPosition3 MuonsCRY NeutronsCRY NeutronsHENSA GammasCRY"}
logs=$outputDir/logs
mkdir -p "$logs"
export BDT=${BDT:-} BDT_REFERENCE=${BDT_REFERENCE:-}
if [ -z "$BDT" ] || [ -z "$BDT_REFERENCE" ]; then
    echo "RunSimulations.sh: without BDT and BDT_REFERENCE only the log odds"
fi

# The restG4 files of 2, the samples with the vetoes, and the new simulations of 3 (options of Cosmics.yaml
# and the name of the restG4 output)
declare -A files=(
    [U238Body]=Run00001_U238_chamberBodyVolume_IAXO.root
    [K40Pipe]=Run00001_K40_detectorPipeVolume_IAXO.root
    [GammasPosition3]=Run00001_gamma_Position3_environmental_IAXO.root
    [MuonsCRY]=Run00001_cryShowers_muons_IAXO.root
    [NeutronsCRY]=Run00001_cryShowers_neutrons_IAXO.root
)
declare -A withVetoes=([MuonsCRY]=1 [NeutronsCRY]=1 [NeutronsHENSA]=1 [GammasCRY]=1)
declare -A g4Options=(
    [NeutronsHENSA]="--set generator=cosmic --set spectrum=$hensaSpectrum -e ${HENSA_EVENTS:-40000}"
    [GammasCRY]="--set cryParticles=gammas -e ${GAMMAS_EVENTS:-20000}"
)
declare -A g4Files=(
    [NeutronsHENSA]=Run00001_${hensaSpectrum}_IAXO.root
    [GammasCRY]=Run00001_cryShowers_gammas_IAXO.root
)
for sample in $samples; do
    if [ -z "${files[$sample]:-}" ] && [ -z "${g4Options[$sample]:-}" ]; then
        echo "RunSimulations.sh: unknown sample $sample" >&2
        exit 1
    fi
done

# A job: its command with its log, the start and the end (status) here; DRY_RUN=1 only prints it
job() {
    local name=$1
    shift
    if [ "${DRY_RUN:-0}" = 1 ]; then
        echo "$name: $*"
        return 0
    fi
    echo "$(date '+%F %T') start $name"
    "$@" > "$logs/$name.log" 2>&1
    local status=$?
    echo "$(date '+%F %T') end $name (status $status)"
    return $status
}

chainJob() {
    local name=$1 file=$2
    job "chain_$name" env VETOES="${withVetoes[$name]:-0}" THREADS="$threads" "$chain" "$outputDir" \
        "$name" "$file"
}

# 1. The restG4 of the new simulations, each followed by its chain once the 55Fe is done (marker file)
fe55Done=$outputDir/logs/.fe55_done
rm -f "$fe55Done"
for sample in $samples; do
    [ -n "${g4Options[$sample]:-}" ] || continue
    (
        g4File=$outputDir/${g4Files[$sample]}
        # shellcheck disable=SC2086
        job "g4_$sample" restG4 "$repo/simulations/Cosmics.yaml" ${g4Options[$sample]} -t "$g4Threads" \
            --time "$g4Time" --output "$g4File" || exit 1
        while [ "${DRY_RUN:-0}" != 1 ] && [ ! -f "$fe55Done" ]; do sleep 60; done
        [ "${DRY_RUN:-0}" = 1 ] || [ "$(cat "$fe55Done")" = 0 ] || exit 1
        chainJob "$sample" "$g4File"
    ) &
done

# The 55Fe, then 2
chainJob Fe55 "$g4Dir/Run00001_fe55_calibration_IAXO.root"
fe55Status=$?
[ "${DRY_RUN:-0}" = 1 ] || echo "$fe55Status" > "$fe55Done"
if [ "$fe55Status" = 0 ]; then
    for sample in $samples; do
        [ -n "${files[$sample]:-}" ] || continue
        chainJob "$sample" "$g4Dir/${files[$sample]}" &
    done
else
    echo "RunSimulations.sh: the 55Fe failed, no chain started"
fi
wait
echo "$(date '+%F %T') all done"
