#!/bin/bash
# Functions shared by the analysis scripts of IAXO-D1 (sourced by DataChain.sh and HighLevel.sh), which set
# dryRun (DRY_RUN=1: the commands written, not launched) and, for runOptions, runOptionsFile (RUN_OPTIONS).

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

# The run, subrun, type and format (input of RawToTracks.yaml) of a file of a DAQ of IAXO-D1 from its name:
#   daqFile <file>: sets fileRun (a number), fileSubrun (3 digits), fileType and fileInput; returns 1 if the
#   name is not that of one of these DAQs:
#   femdaq   Run<run>_<tag>_<description>_<type>_<subrun>.root (FEMDAQ),
#            e.g. Run00346_NominalVeto_Test_Background_001.root, Run00223_OpenLoop_IAXOD1_LowGain_001.root
#   feminos  R<run>_<tag>_<type>_Vm_..._Clock_<clock>.root (feminos-daq, a file per run: subrun 000),
#            e.g. R01088_LSC_Calibration_Vm_325_Vd_850_Pr_1.4_Gain_0x0_Shape_0x2_Clock_0x04.root
#   aqs      R<run>_<tag>_<type>_..._Vm_..._Clock_<clock>-<subrun>.aqs (mclient, MultiFEMINOS),
#            e.g. R01353_Ar2Iso_Background_57Vetos_Vm_320_Vd_95_Pr_1.4_Gain_0x1_Shape_0x2_Clock_0x04-000.aqs
# The fields before _Vm_: <tag>_<type>[_<description>], or the type alone (R00704_LowGain_Vm_...-003.aqs;
# Low_Gain read as LowGain, R01010_Low_Gain_Vm_...-007.aqs).
# A source after the type (an isotope: a capital, maybe a small letter, digits, maybe m for a metastable
# state, e.g. Kr83m) is part of the type, e.g.
# Calibration_Ar37 for R01094_LSC_Calibration_Ar37_Vm_..., so that it is not taken for a 55Fe calibration.
daqFile() {
    local base=${1##*/} rest rest2 fields
    if [[ $base =~ ^Run([0-9]{5})_.+_([^_]+)_([0-9]{3})\.root$ ]]; then
        fileInput=femdaq
        fileRun=$((10#${BASH_REMATCH[1]}))
        fileType=${BASH_REMATCH[2]}
        fileSubrun=${BASH_REMATCH[3]}
        return 0
    fi
    [[ $base =~ ^R([0-9]{5})_(.+)_Vm_(.+)$ ]] || return 1
    fileRun=$((10#${BASH_REMATCH[1]}))
    rest=${BASH_REMATCH[3]}
    rest2=${BASH_REMATCH[2]}
    IFS=_ read -r -a fields <<<"${rest2/Low_Gain/LowGain}"
    fileType=${fields[0]}
    if [ "${#fields[@]}" -gt 1 ]; then
        fileType=${fields[1]}
        [[ ${fields[2]:-} =~ ^[A-Z][a-z]?[0-9]+m?$ ]] && fileType+=_${fields[2]}
    fi
    if [[ $rest =~ -([0-9]{3})\.aqs$ ]]; then
        fileInput=aqs
        fileSubrun=${BASH_REMATCH[1]}
    elif [[ $rest == *.root ]]; then
        fileInput=feminos
        fileSubrun=000
    else
        return 1
    fi
}

# The runs of a data dir from the names of their files (daqFile): scanDataDir <data dir> sets, for each run,
# runType (the type of its first file, e.g. Calibration, Background, LowGain, Calibration_Ar37), runInput
# (its format) and runFiles (its files, one per line), and dataRuns (all the runs, in order). A run written
# at the same time by mclient and feminos-daq (the same events, e.g. the .aqs files of R00795 and a .root of
# the same name): its .aqs files, whose subruns can be excluded, the .root skipped
scanDataDir() {
    local file
    declare -gA runType=() runInput=() runFiles=()
    for file in "$1"/*; do
        [ -f "$file" ] && daqFile "$file" || continue
        if [ -n "${runInput[$fileRun]}" ] && [ "${runInput[$fileRun]}" != "$fileInput" ]; then
            if [ "$fileInput" != "aqs" ]; then
                echo "# ${file##*/} skipped: the run $fileRun has ${runInput[$fileRun]} files (same events)"
                continue
            fi
            echo "# The ${runInput[$fileRun]} files of the run $fileRun skipped: it has .aqs files" \
                "(same events)"
            runFiles[$fileRun]=""
        fi
        runInput[$fileRun]=$fileInput
        runFiles[$fileRun]+=$file$'\n'
        [ -n "${runType[$fileRun]}" ] || runType[$fileRun]=$fileType
    done
    dataRuns=$(printf '%s\n' "${!runType[@]}" | sort -n | tr '\n' ' ')
}

# The runs of a list that are runs of the data dir (scanDataDir before) of a type (a regex): selectRuns
# <list> <regex>; list: runs or ranges first-last separated by spaces, or all (every run of that type). Sets
# runs; a run of a range of another type is skipped, a single run of another type is an error (returns 1
# with a message, as when no run is left)
selectRuns() {
    local list=$1 pattern=$2 item run first last
    runs=""
    if [ "$list" = "all" ]; then
        for run in $dataRuns; do
            [[ ${runType[$run]} =~ $pattern ]] && runs+="$run "
        done
    else
        for item in $list; do
            if [[ $item =~ ^([0-9]+)-([0-9]+)$ ]]; then
                first=$((10#${BASH_REMATCH[1]}))
                last=$((10#${BASH_REMATCH[2]}))
                for ((run = first; run <= last; run++)); do
                    [[ ${runType[$run]:-} =~ $pattern ]] && runs+="$run "
                done
            elif [[ $item =~ ^[0-9]+$ ]]; then
                run=$((10#$item))
                if ! [[ ${runType[$run]:-} =~ $pattern ]]; then
                    echo "The run $run is not of type $pattern (${runType[$run]:-no files in the data dir})"
                    return 1
                fi
                runs+="$run "
            else
                echo "Wrong run '$item': a number, a range first-last or all"
                return 1
            fi
        done
    fi
    if [ -z "$runs" ]; then
        echo "No runs of type $pattern in the data dir among: $list"
        return 1
    fi
}
