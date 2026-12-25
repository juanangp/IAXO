# IAXO

Simulation and analysis of IAXO-D1, the Micromegas detector of BabyIAXO in the IAXOLab, with
[rest-for-physics-toolkit](https://github.com/rest-for-physics-toolkit/rest-framework), the new version of
REST-for-Physics. It replaces [iaxo/iaxo](https://github.com/iaxo/iaxo) and its submodules (iaxo-geometry,
iaxo-simulations, iaxo-analysis, iaxo-readouts; legacy REST-for-Physics), with the layout of AlphaCAMM and
without submodules: `geometry/`, `readouts/`, `simulations/` and `analysis/`.

| File | Content |
|---|---|
| `geometry/setup.gdml` | The setup: chamber, pipe, electronics, shielding and vetoes, with its variants ([Geometry](docs/Geometry.md)). |
| `geometry/dimensions.xml` | Dimensions of every part and of the world. |
| `geometry/chamber.gdml` | Chamber: copper body, teflon wall, gas, readout and cathode with its window. |
| `geometry/pipe.gdml` | Copper pipe to the telescope, open or closed by a cap. |
| `geometry/electronics.gdml` | Front-end cards and flat cables. |
| `geometry/shielding.gdml` | Lead shielding with its copper box, as a block or in 1 cm layers. |
| `geometry/vetoes.gdml` | Veto system: six sides of three layers of scintillators. |
| `geometry/NaI.gdml` | The 3" x 3" NaI scintillator of the measurement of the environmental gammas, with or without its aluminium housing. |
| `readouts/IAXO.yaml`, `IAXO_D1.dec`, `IAXO_D1_Vetoes.dec` | Readouts of the Micromegas and of the vetoes and their decodings; `readouts/IAXO.root` is generated from them by `readouts/generate.sh` (committed). |
| `simulations/Contamination.yaml` | restG4: radioactive decays in a volume of the setup (materials, radon). |
| `simulations/Cosmics.yaml` | restG4: cosmic rays, the showers of CRY (called by restG4) or the neutrons of HENSA (`simulations/cosmics/`). |
| `simulations/CosmicRates.C` | Rate of the events of the cosmic simulations per second simulated. |
| `simulations/cosmics/SetFluxUnits.C` | The spectra of HENSA (omnidirectional) as fluxes through a horizontal surface with their units, for their exposure. |
| `simulations/Environmental.yaml` | restG4: environmental gammas, neutrons and electrons from a sphere. |
| `simulations/NaI.yaml` | restG4: the NaI scintillator, with the sphere of the environmental gammas or neutrons, or a pencil beam of gammas (its response), for the flux of the gammas of the laboratory. |
| `simulations/gammas/EnvironmentalLines.C` | Gamma lines of K40 and of the chains of U238 and Th232 (`EnvironmentalLines.root`), sources of the templates of the NaI (`NaI.yaml --set spectrum=`). |
| `simulations/gammas/FitEnvironmentalGammas.C` | Flux of the gammas of the laboratory: the spectra of the NaI measured at each position fitted by the templates (lines and continuum in bands) with its resolution and its intrinsic background; `EnvironmentalGammasFit.root`, the spectra of `Environmental.yaml --set spectrum=<position>`. |
| `simulations/Calibration.yaml` | restG4: X-rays from the pipe (55Fe, `simulations/calibration/Fe55.root`, or flat). |
| `simulations/physics.yaml` | Physics lists of the simulations. |
| `simulations/Geant4ToRaw.yaml` | Response of the Micromegas: from the Geant4 events to raw signals, as the data. |
| `simulations/TuneResponse.sh` | A point of the tuning of `Geant4ToRaw.yaml`: the simulated 55Fe through the chain, compared with a calibration of the data (`CompareSimData.C`). |
| `simulations/SimulationChain.sh` | A simulation through the whole chain: raw signals (with the vetoes for cosmic rays), datasets calibrated with the simulated 55Fe, selections by the BDT of the data and by the log odds, background plots. |
| `simulations/RunSimulations.sh` | The simulated backgrounds, the neutrons of HENSA and the gammas of CRY (restG4 first) through `SimulationChain.sh`, in parallel in the terminal. |
| `simulations/Geant4ToRawVetoes.yaml` | Response of the vetoes: raw signals of the vetoes (`--set light=optics`: with the optical response of `VetoOptics.yaml`). |
| `simulations/VetoOptics.yaml` | restG4Optics: optical response of the vetoes (probability that a photon reaches the light guide versus the distance to it), one per length of the scintillators (docs/Response.md), committed in `simulations/optics/VetoOptics.root`. |
| `analysis/RawToTracks.yaml` | Micromegas: raw signals (data of FEMDAQ, feminos-daq, MultiFEMINOS or simulation) to tracks and their analysis. |
| `analysis/VetoAnalysis.yaml` | Vetoes: amplitude and time of each veto signal. |
| `analysis/DataChain.sh` | The nominal runs (Calibration and Background; files of FEMDAQ, feminos-daq or mclient), with vetoes (or without them, `VETOES=0`, e.g. the LSC; options per run, e.g. the drift field, with `RUN_OPTIONS`): RawToTracks and VetoAnalysis of the files of the runs of a file of pairs (every run of the data dir with `ALL_RUNS=1`) in the folder of its run (in parallel, resumable), then the datasets of the runs of the pairs (each background with its calibration and the subruns left out; not in the repository, e.g. `<output dir>/pairs.txt`; `APPEND=1`: only the runs of the pairs added), calibrated with their calibration (with `GAIN_MAP`, the energy corrected first by the gain map of a dataset, e.g. of a 37Ar run), the log odds and the background of each run and of all of them (`datasets/All/BackgroundPlots_All.pdf`). |
| `analysis/HighLevel.sh` | After `DataChain.sh`: the BDTs (with the vetoes, and of the Micromegas alone) trained with all the runs of the file of pairs (`datasets/Training.yaml`), two folds each (`TMVA.yaml` `folds: 2`: the BDT trained with the even eventIDs scores the odd ones and the other way round), all the events of each run classified and selected, the background of all the runs, and the summary (with the check of the training: odd against even eventID); `APPEND=1`: the pairs added classified with the BDTs already trained, not trained again. |
| `setups/IAXOLab/`, `setups/LSC/` | Settings of the data of each setup of IAXO-D1 (`setup.sh`: vetoes, file names, options per run), loaded by the analysis chains (`DataChain.sh`, `HighLevel.sh`, `LowGainChain.sh`, `SourcesChain.sh`) with `SETUP=IAXOLab` or `SETUP=LSC`. |
| `analysis/ReadPairs.sh` | The file of pairs (format) and its reading, sourced by `DataChain.sh` and `HighLevel.sh`. |
| `analysis/Common.sh` | Functions of the analysis scripts: commands with logs and dry run, options per run, the run, subrun, type and format of a data file from its name (`daqFile`), the runs of a data dir. |
| `analysis/lowgain/` | Alphas of the LowGain runs, as AlphaCAMM (`LowGainChain.sh`): `RawToAlphas.yaml` (the signal processing of `RawToTracks.yaml` with the saturated pulses rebuilt, then hits along the pulses, linearized tracks and their line analysis), a dataset and the plots of the alphas of each run (`AlphaPlots.yaml`); no calibration; the summary of the runs (`LowGainSummary.C`, as `DataChainSummary.C` of AlphaCAMM): rates, spectra, origins, Z extent, rate in time. The contamination of the window of the cathode (`WindowContamination.C`): the excess of the alphas in the window against the simulations Pb210Window and Po218Window (Geant4 truth), the activities fitted with the length of the alphas in the readout plane, and the background of 1-10 keV they give in regions of the readout plane against the background data (with the cathode out of the window estimated from its alphas, the rest of the data per cm2 and the activity that leaves it flat). |
| `analysis/sources/` | Runs of the gaseous sources 37Ar and 83mKr (`SourcesChain.sh`, a file of source runs): `RawToTracks.yaml`, each run calibrated with the peak of its source (`Calibration.yaml`: 2.82 keV, 41.5 keV), and the peak position and resolution against the drift field (`SourcesSummary.C`); the gain map of a 37Ar run, out of the chain (`GainMap.yaml`: its events cover the whole readout). |
| `analysis/datasets/DataChainSummary.C` | Summary of the pairs of the file of pairs (`HighLevel.sh`): calibration peak and resolution, gain of each calibration file in time, the BDTs, efficiencies, background rates after the log odds and the BDTs, without and with the veto cut, in r < 1 and 2 cm and 1-7 and 1-10 keV (tables and `DataChainSummary.pdf`). |
| `analysis/datasets/GainMapSummary.C` | Summary of the gain map of a dataset processed by `TRestDataSetGainMap` (`GainMap.yaml`, `sources/GainMap.yaml`): the resolution of the peak before and after the map (fitted on the same events), the relative gain of each segment (the TH2D stored in the dataset) and the spectrum and fit of each segment (`GainMapSummary_<sample>.pdf`, tables). |
| `analysis/datasets/LogOddsCheck.C` | Check of the log odds against the background it leaves: per observable, the range of 99 % of the calibration (a candidate for its `range` in `LogOdds.yaml`), the background left out of it, and the mean log odds in the calibration and in that background. |
| `analysis/datasets/TimeCorrelations.C` | Time correlations of the background: consecutive events closer than 1, 10, 100 ms against those expected at random, and the delays to the previous and next events of the candidates (log odds and veto cut). |
| `analysis/datasets/VetoWindows.C` | Veto peaks out of the window of the veto cut (before and after the trigger) in the candidates (log odds and veto cut) against those expected from the accidentals of their calibrations, and the loss of X-rays of a veto cut extended to each window. |
| `analysis/DAQToRaw.yaml` | Raw signals of the data files (FEMDAQ, feminos-daq, MultiFEMINOS) as REST files, e.g. for the event display. |
| `analysis/DAQViewer.yaml` | Event display of the data files of femclient (restDAQ): the Micromegas and the vetoes. |
| `analysis/VetoAccidentals.yaml` | Vetoes: accidental coincidences, the fraction of events with veto peaks at the trigger and in a control window. |
| `analysis/datasets/` | Datasets of the Micromegas and of the vetoes, their combination, energy calibration (and gain map, for special runs), log odds, BDT, signal selection and background plots. |
| `analysis/datasets/CompareSimData.C` | Comparison of a simulated dataset with one of data (spectrum, observables of the log odds, efficiency of a selection). |

The materials are those of
[rest-common-materials](https://github.com/rest-for-physics-toolkit/rest-common-materials) v1.1 (with the
optical properties of restG4Optics), read by URL (downloaded once and cached in `$REST_HOME/.rest/download`).
The readouts are `readouts/IAXO.root` (committed): `IAXO_D1_Readout`, the Micromegas, 120 + 120 strips,
0.5 mm pitch, rotated 45 degrees; `IAXO_D1_Vetoes`, the vetoes, from `geometry/setup.gdml`. Their sources are
`readouts/IAXO.yaml` and the decodings `IAXO_D1.dec` and `IAXO_D1_Vetoes.dec`; after a change of them or of
the geometry of the vetoes, `IAXO/readouts/generate.sh 2>&1 | tee readouts.log` generates the file again.
The pipelines read it relative to the launch directory (the parent of this repository); launched from
another directory, `--set readoutFile=<path>/IAXO/readouts/IAXO.root` (as `analysis/DataChain.sh` does).

## Analysis of the data

The data of IAXO-D1 are analysed by three chains, each with its own configurations, run by run from the raw
files of the DAQ: FEMDAQ (`Run<run>_<tag>_<description>_<type>_<subrun>.root`), feminos-daq
(`R<run>_<tag>_<type>_Vm_..._Clock_<clock>.root`) or mclient (`R<run>_..._Vm_..._Clock_<clock>-<subrun>.aqs`;
the format, run and subrun of each file are taken from its name, `daqFile` in `analysis/Common.sh`; a run
written at the same time by mclient and feminos-daq is read from its .aqs files). Each chain has a step of
files (in parallel, resumable: a file already processed is skipped) and a step of datasets; the options of
a setup (`SETUP=IAXOLab` or `LSC`, `setups/<setup>/setup.sh`) and of each run (`runOptions.txt`, e.g. the
drift field and the sampling) apply to all of them, and `DRY_RUN=1` writes the commands without launching
them.

| Chain | Runs | Analysis |
|---|---|---|
| `analysis/DataChain.sh`, then `analysis/HighLevel.sh` | Nominal: Calibration (55Fe) and Background, given by a file of pairs (each background with its calibration) | Tracks and vetoes, datasets calibrated with the 55Fe, log odds and BDT, background ([Datasets](docs/Datasets.md)). |
| `analysis/lowgain/LowGainChain.sh` | LowGain (alphas at a low gain of the Micromegas), given as a list (`"794-803 1010"`, or `all`) | Alpha tracks (origin, end, length, angle, direction along the drift, energy in ADC), no calibration; a dataset and `AlphaPlots_LowGain<run>.pdf` per run, `LowGainSummary.pdf` (the summary of the runs, table in `logs/summary.log`). |
| `analysis/sources/SourcesChain.sh` | 37Ar and 83mKr, given with their source by a file of source runs | Tracks, each run calibrated with its own peak (no 55Fe), peak position and resolution against the drift field (`SourcesSummary.pdf`, list of the runs in `SourcesSummary.txt`). |

The runs of each chain are those given, not taken from the type in the file names (`LowGain`, `Low_Gain`,
`Calibration_Ar37`...), which is only checked: DataChain.sh skips the runs that are not Calibration nor
Background. The file of source runs (written by hand, not in the repository, as the pairs) has a line per
run or range with its source, e.g.

```
# run(s)    source
1094-1096   Ar37
1120        Kr83     # drift field scan, the fields in runOptions.txt
```

From the parent folder of the repository, e.g. in the LSC:

```bash
set -o pipefail
SETUP=LSC IAXO/analysis/DataChain.sh <data dir> <output dir> <output dir>/pairs.txt 16 2>&1 | tee chain.log
SETUP=LSC IAXO/analysis/HighLevel.sh <output dir> <output dir>/pairs.txt 2>&1 | tee highlevel.log
SETUP=LSC IAXO/analysis/lowgain/LowGainChain.sh <data dir> <lowgain dir> all 16 2>&1 | tee lowgain.log
SETUP=LSC IAXO/analysis/sources/SourcesChain.sh <data dir> <sources dir> <sources dir>/sources.txt 16 \
    2>&1 | tee sources.log
```

The LowGain and source runs need their drift field (and sampling, if it is not that of the setup) in the
`runOptions.txt` of their setup: the defaults of a setup are those of its nominal runs. The parameters of
the alphas (`intWindow`, `hitThreshold` of `RawToAlphas.yaml`; `fiducialRadius`, `maxEnergy` of
`AlphaPlots.yaml`; `recoDriftVelocity` of `RawToAlphas.yaml`, from the Z extent of the alphas in
`LowGainSummary.C`) and the ranges of the source peaks (`minADC`, `ar37MaxADC`, `kr83MaxADC` of
`sources/Calibration.yaml`) are first values, to tune with the data (`ALPHA_OPTIONS`, `PLOT_OPTIONS`,
`CALIBRATION_OPTIONS`). `RawToAlphas.yaml` copies the signal processing of `RawToTracks.yaml` (an `include`
takes only a whole section): a change of one is made in both.

## Documentation

| Page | Content |
|---|---|
| [Geometry](docs/Geometry.md) | Frame, variants of the setup (parameters), legacy GDML files, volumes of the vetoes. |
| [Simulations](docs/Simulations.md) | restG4 configurations, the legacy simulations and their commands, differences, not migrated. |
| [Detector response and analysis](docs/Response.md) | From the restG4 events to raw signals and tracks; tuned parameters of the Micromegas; readout, data and response of the vetoes. |
| [Datasets](docs/Datasets.md) | Dataset chains of the data (Micromegas and vetoes, BDT) and of the simulations (log odds, exposure, veto efficiency). |
| [Simulation and data](docs/SimulationAndData.md) | Comparison of the simulated 55Fe with the run 229, BDT of the Micromegas alone for the simulations. |

## Quick start

From the parent folder of the repository (the outputs are written in the launch directory; the datasets in
a working folder, e.g. `datasets/`, see [Datasets](docs/Datasets.md)), e.g. the 55Fe calibration:

```bash
restG4 IAXO/simulations/Calibration.yaml --set source=fe55 2>&1 | tee sim.log
restManager --c IAXO/simulations/Geant4ToRaw.yaml --i Run00001_fe55_calibration_IAXO.root 2>&1 | tee raw.log
restManager --c IAXO/analysis/RawToTracks.yaml --i R00001_RAW_fe55_calibration_IAXO.root \
    --set input=simulation 2>&1 | tee ana.log
```

Data: `RawToTracks.yaml` with `--set input=femdaq` (`feminos`, `aqs`) on the raw files of the DAQ. Event
display of the data, while it is taken or afterwards: `restRoot` and
`REST_DAQViewer("IAXO/analysis/DAQViewer.yaml", "Run00012_..._000.root")`; the files of the old FEMDAQ,
feminos-daq or MultiFEMINOS are read after `DAQToRaw.yaml`, and the simulations with their raw files
(`R00001_RAW_...`, `R00001_VETORAW_...`).
