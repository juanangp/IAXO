# IAXO-D1 in the Canfranc Underground Laboratory (LSC): the Micromegas alone (a single FEM, no vetoes),
# FEMDAQ files Run<run>_<tag>_IAXOD1_LSC_<type>_<subrun>.root, e.g.
# Run00200_OpenLoop_IAXOD1_LSC_Calibration_000.root.
# Sourced by analysis/DataChain.sh and analysis/HighLevel.sh with SETUP=LSC (setupDir: this folder); a
# variable already set in the environment is kept, the options of RAW_TO_TRACKS_OPTIONS after these.
: "${VETOES:=0}"
# The gas, Ar + 1% isobutane; the drift field: 600 V on the cathode and 325 V on the Micromegas over 3 cm,
# (600 - 325) / 3
RAW_TO_TRACKS_OPTIONS="--set femdaqDescription=IAXOD1_LSC --set medium=Ar99_iC4H10_1 \
    --set driftField=91.67V/cm ${RAW_TO_TRACKS_OPTIONS:-}"
# The options per run (e.g. runs with another drift field), format of RUN_OPTIONS in analysis/DataChain.sh:
# runOptions.txt in this folder, if any
[ -f "$setupDir/runOptions.txt" ] && : "${RUN_OPTIONS:=$setupDir/runOptions.txt}"
