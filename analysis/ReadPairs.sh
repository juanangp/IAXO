# The pairs of background and calibration runs of a file as pairs.txt, sourced by DataChain.sh and
# HighLevel.sh: readPairs <file> fills
#   calibrations: the calibration runs, in the order of the file, each once;
#   backgrounds: the background runs, in the order of the file;
#   calibrationOf[<background>]: its calibration;
#   excluded[<run>]: its excluded subruns ("" for none);
# and returns 1 with a message on a wrong line (a run not a number, a background twice, a calibration with
# different excluded subruns).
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
