# The file of pairs of DataChain.sh and HighLevel.sh: the runs of IAXO-D1 used in the selection of events,
# each background run with the calibration run that is its reference (its energy calibration, the PDFs of its
# log odds and the cut of its selections). It is not in the repository (it depends on the data taken and on
# the runs chosen): e.g. <output dir>/pairs.txt, beside the results. A line per background, # a comment:
#   <calibration> <excluded subruns> <background> <excluded subruns>
# "-" (or nothing at the end of the line) for none; excluded subruns: a list separated by commas, each a
# subrun or a range first-last, e.g. 026-029,031. A calibration can be on several lines (the same excluded
# subruns), or alone without background; a background is on a single line. E.g.
#   # calibration  excluded  background  excluded
#   333            -         334         -
#   340            -         339         -
#   340            -         342         026-029
# Sourced by DataChain.sh and HighLevel.sh (also the state of APPEND=1, below): readPairs <file> fills
#   calibrations: the calibration runs, in the order of the file, each once;
#   backgrounds: the background runs, in the order of the file;
#   calibrationOf[<background>]: its calibration;
#   excluded[<run>]: its excluded subruns ("" for none);
# and returns 1 with a message on a wrong line (a run not a number, a background twice, a calibration with
# different excluded subruns, a run calibration and background).
declare -a calibrations backgrounds
declare -A calibrationOf excluded

readPairs() {
    local file=$1 line=0 calibration calibrationExcluded background backgroundExcluded rest
    if [ ! -f "$file" ]; then
        echo "No file of pairs $file"
        return 1
    fi
    calibrations=()
    backgrounds=()
    while read -r calibration calibrationExcluded background backgroundExcluded rest; do
        line=$((line + 1))
        [ -z "$calibration" ] || [[ $calibration == \#* ]] && continue
        [ "$calibrationExcluded" = "-" ] && calibrationExcluded=""
        [ "$background" = "-" ] && background=""
        [ "$backgroundExcluded" = "-" ] && backgroundExcluded=""
        if [ -n "$rest" ]; then
            echo "$file:$line: more than four columns"
            return 1
        fi
        for run in $calibration $background; do
            if ! [[ $run =~ ^[0-9]+$ ]]; then
                echo "$file:$line: the run '$run' is not a number"
                return 1
            fi
        done
        for subruns in $calibrationExcluded $backgroundExcluded; do
            if ! [[ $subruns =~ ^[0-9]+(-[0-9]+)?(,[0-9]+(-[0-9]+)?)*$ ]]; then
                echo "$file:$line: wrong excluded subruns '$subruns' (e.g. 026-029,031)"
                return 1
            fi
        done
        calibration=$((10#$calibration))
        if [[ " ${calibrations[*]} " == *" $calibration "* ]]; then
            if [ "${excluded[$calibration]}" != "$calibrationExcluded" ]; then
                echo "$file:$line: the calibration $calibration with other excluded subruns than before"
                return 1
            fi
        else
            calibrations+=("$calibration")
            excluded[$calibration]=$calibrationExcluded
        fi
        [ -z "$background" ] && continue
        background=$((10#$background))
        if [ -n "${calibrationOf[$background]}" ]; then
            echo "$file:$line: the background $background is on two lines"
            return 1
        fi
        if [[ " ${calibrations[*]} " == *" $background "* ]]; then
            echo "$file:$line: the run $background is a calibration and a background"
            return 1
        fi
        backgrounds+=("$background")
        calibrationOf[$background]=$calibration
        excluded[$background]=$backgroundExcluded
    done <"$file"
    for background in "${backgrounds[@]}"; do
        if [ -n "${calibrationOf[${calibrationOf[$background]}]}" ]; then
            echo "$file: the run ${calibrationOf[$background]} is a calibration and a background"
            return 1
        fi
    done
    return 0
}

# Whether a subrun (e.g. 026) is in a list of excluded subruns (e.g. 026-029,031): isExcluded <subrun> <list>
isExcluded() {
    local subrun=$((10#$1)) item first last
    local IFS=,
    for item in $2; do
        first=$((10#${item%-*}))
        last=$((10#${item#*-}))
        [ "$subrun" -ge "$first" ] && [ "$subrun" -le "$last" ] && return 0
    done
    return 1
}

# The state of the analysis of the pairs (APPEND=1 of DataChain.sh and HighLevel.sh), in
# <output dir>/datasets/state:
#   signature: md5 of VETOES, the configurations of datasets/ and the libraries of rest-for-physics-toolkit
#     (size and time: a new installation changes it), written by a complete launch of DataChain.sh step 2
#     without errors; highlevel.signature, the same by a complete launch of HighLevel.sh;
#   <sample>: what the datasets of a run were made with (sampleState), written when they are made without
#     errors by DataChain.sh; highlevel_<sample>, the state of <sample> when HighLevel.sh classified it;
#   training_pairs.txt: the file of pairs of the last training of the BDTs (HighLevel.sh).
# The signature of the configurations and the installation: analysisSignature <config dir> <vetoes>
analysisSignature() {
    {
        echo "vetoes $2"
        cat "$1"/datasets/*.yaml
        stat -L -c '%n %s %Y' "${REST_PATH:-$(dirname "$(command -v restManager)")/..}"/lib/*.so 2>/dev/null
    } | md5sum | cut -d' ' -f1
}

# What the datasets of a run depend on in the file of pairs (after readPairs): its excluded subruns, and the
# calibration of a background: sampleState <run>
sampleState() {
    local state="excluded ${excluded[$1]:--}"
    [ -n "${calibrationOf[$1]}" ] && state+=" calibration ${calibrationOf[$1]}"
    echo "$state"
}

# The sample of a run: Background<run> or Calibration<run>
sampleOf() {
    if [ -n "${calibrationOf[$1]}" ]; then echo "Background$1"; else echo "Calibration$1"; fi
}
