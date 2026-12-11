# IAXO-D1 in the IAXOLab: the Micromegas (FEM 0) and the vetoes (FEM 1, from the run 346), FEMDAQ files
# Run<run>_<tag>_Test_<type>_<subrun>.root (femdaqDescription Test, the default of RawToTracks.yaml).
# Sourced by analysis/DataChain.sh and analysis/HighLevel.sh with SETUP=IAXOLab (setupDir: this folder); a
# variable already set in the environment is kept.
: "${VETOES:=1}"
# The options per run (e.g. runs with another drift field), format of RUN_OPTIONS in analysis/DataChain.sh:
# runOptions.txt in this folder, if any
[ -f "$setupDir/runOptions.txt" ] && : "${RUN_OPTIONS:=$setupDir/runOptions.txt}"
