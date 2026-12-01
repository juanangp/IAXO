# Datasets

The configurations are in `analysis/datasets/`. The datasets are generated in a working folder outside
the repository, e.g. `datasets/` beside it, from the analysis outputs: the configurations are given with
their path (`../IAXO/analysis/datasets/...`; their includes, `cuts.yaml`, are found beside them) and the
datasets by their names in the working folder.

## Data

The chain of the data combines the
Micromegas and the vetoes: the datasets of the Micromegas (`DataSet.yaml`, from `RawToTracks.yaml`) and of
the vetoes (`VetoDataSet.yaml`, from `VetoAnalysis.yaml`) of the same runs are combined event by event
(`Combine.yaml`), calibrated (`Calibration.yaml`: calibration on the energy of the main track of the
calibration, applied to both), and a BDT (`TMVA.yaml`) is trained with the observables of the Micromegas
(those of the legacy IAXO analysis) and of the vetoes at the trigger, with the calibration as signal (4-8
keV, fiducial region r < 1 cm) and the background in the whole readout. The selection (`Selection.yaml`)
keeps the background with the score of the 80 % of the calibration, at any position and energy (the cuts
select only the calibration):

```bash
mkdir -p datasets
cd datasets
for s in Calibration Background; do
  restRoot -l -b -q -e 'REST_GenerateDataSet("../IAXO/analysis/datasets/DataSet.yaml", "dataSet",
                       "Dataset_'$s'.root", "<dir>/R*_ANA_*_'$s'.root")'
  restRoot -l -b -q -e 'REST_GenerateDataSet("../IAXO/analysis/datasets/VetoDataSet.yaml", "dataSet",
                       "Dataset_'$s'_Veto.root", "<dir>/R*_VETO_*_'$s'.root")'
  restManager --c ../IAXO/analysis/datasets/Combine.yaml --i Dataset_$s.root \
      --set vetoDataSet=Dataset_${s}_Veto.root
  restManager --c ../IAXO/analysis/datasets/Calibration.yaml --i Dataset_$s-Vetoes.root
done
for s in Calibration Background; do
  restManager --c ../IAXO/analysis/datasets/TMVA.yaml --i Dataset_$s-Vetoes_Calibrated.root
done
restManager --c ../IAXO/analysis/datasets/Selection.yaml --i Dataset_Background-Vetoes_TMVA.root
restManager --c ../IAXO/analysis/datasets/BackgroundPlots.yaml --set sample=Background-Vetoes_Selected
```

The combined dataset is `Dataset_<sample>-Vetoes.root`: each step names its output after the tag
`[sample]` of the name of its input (`Dataset_[sample].root`, a tag without "_"), so the datasets are
combined first. The signal of the BDT is the calibration with its vetoes, so their accidental peaks are
learnt as signal-like. The vetoes are analysed in time (`VetoAnalysis.yaml`: `TRestRawToDetectorSignalProcess`
with the pulses over the noise of each veto, times in us from the trigger, and
`TRestDetectorSignalPeaksFinderProcess`), and their observables (`VetoDataSet.yaml`) do not depend on the
gain of each veto (it differs from veto to veto, and the noise of a veto is not a measure of it): the
number of veto peaks before the trigger (`vetoPeaksBefore28to10us`, `10to1us`: the accidental peaks of the
event, 0.062 per us, and a veto signal followed by a delayed event of the Micromegas, e.g. the decay of a
stopped muon), at the trigger (`vetoPeaksTrigger`, -1 to 3 us, and `vetoSaturatedTrigger` those
saturating the ADC, over 3500 ADC: mostly muons in the vetoes of high gain, 52 % of the events of the run
346 and 0.8 % of the calibration 344) and after it (`vetoPeaksDelayed3to10us`, `10to30us`, `30to60us`: e.g.
neutron captures in the cadmium of the vetoes). `BackgroundPlots.yaml` draws the spectrum of a combined
dataset (0 to 14 keV, bins of 0.5 keV, rate per cm2) in the fiducial regions of the background, the main
track within 1 cm and 2 cm of the centre (3.14 and 12.57 cm2), without and with a simple veto cut
(`cuts.yaml`, any veto peak at the trigger), and gives the counts and the rate in each region in the
windows of the background, 1 to 7 keV and 1 to 10 keV. The calibration by segments of the readout (gain map,
`GainMap.yaml`) is not part of the chain: it is for special runs (e.g. a calibration illuminating the
whole readout).

The vetoes see many accidental peaks, not related to the event (flat in time, from almost every veto; runs
344 and 346: a large peak in 16 % of the windows of 4 us), so a simple veto cut also rejects X-rays: its
signal efficiency is the fraction of a calibration that passes it. `analysis/VetoAccidentals.yaml` gives the
fraction of the events with peaks in the window of the trigger and in a control window, on the output of
`VetoAnalysis.yaml`. The BDT needs no correction: its efficiency (80 %) is that of the calibration with its
vetoes, accidental peaks included.

### Campaigns

`analysis/DataChain.sh` runs this chain on the data with vetoes by campaigns: a calibration and the
background runs taken after it, analysed with that calibration and their own BDTs (the gain changes from a
campaign to another). From any folder, with rest-for-physics-toolkit set up:

```bash
IAXO/analysis/DataChain.sh <data dir> <output dir> [jobs] 2>&1 | tee chain.log
```

1. Each FEMDAQ file of the runs (`Run<run>_..._<subrun>.root`) goes through `RawToTracks.yaml` and
   `VetoAnalysis.yaml`, in the folder of its campaign (`<output dir>/<campaign>`), `jobs` files at a time
   (8 by default, 1-2 GB of memory each). A file already processed (marker `<output>.done`) is skipped, so
   the script can be launched again after a stop.
2. In `<output dir>/datasets`, for each campaign (named after its first calibration run: samples
   `Calibration<run>` and `Background<run>`): the datasets of the Micromegas and of the vetoes, combined and
   calibrated with the calibration of the campaign; the BDT with the vetoes (`Dataset_<sample>-Vetoes_*`)
   and the BDT of the Micromegas alone (`TMVA.yaml --set vetoes=false`, `Dataset_<sample>-Vetoes-MMBDT_*`,
   the vetoes then the simple veto cut, as for the simulations), both trained with the calibration and the
   background of the campaign and selected at 80 % of its calibration; `BackgroundPlots.yaml` before and
   after each BDT. Then the spectra of all the campaigns together and their summary
   (`datasets/DataChainSummary.C`: `logs/summary.log` and `DataChainSummary.pdf`): calibration peak and
   resolution, gain and FWHM of each calibration file in time, efficiency of the three selections (BDT
   with the vetoes, BDT of the Micromegas alone, and that BDT with the veto cut) at the 55Fe peak and at
   the escape peak of argon (~3 keV), background rates in r < 1 and 2 cm and in 1-7 and 1-10 keV, and the
   hitmaps of the main track.

Options by environment variables: `CAMPAIGNS` (the calibration runs and the background runs separated by
":", the runs by ",", e.g. `"345:346"`), `STEP` (`all`, `files` or `datasets`), `RAW_TO_TRACKS_OPTIONS` and
`VETO_OPTIONS` (e.g. `"--set sampling=20ns"`), `DRY_RUN=1` (the commands are written, not launched). The
default campaigns are the runs with vetoes of October and November 2026, each background with the last
good calibration before it (the runs left out and why: the header of the script):

| Calibration | Background |
|---|---|
| 333 | 334 |
| 335 | 336, 338, 339 |
| 340 | 341, 342 |
| 345 | 346 |

The BDT of a campaign is trained with its whole background, so its selection on that background is
optimistic; a background run out of the campaign is classified with the trained BDT
(`Dataset_Calibration<run>-Vetoes_TMVA.root` as `signal` of `TMVA.yaml`, as above). The readout of the
vetoes is that of the run 346: the DAQ channels of earlier runs are checked by the DaqID warnings of
`VetoAnalysis.yaml`.

## Simulations

The simulations are not analysed in the same way: reproducing the vetoes of the data (accidentals, gains,
noise of each veto) is not attempted. The simulations of 55Fe, environmental gammas and contaminations give
the background of the detector without muons, analysed with the BDT of the Micromegas alone trained with the
data (`TMVA.yaml --set vetoes=false`: the 55Fe of the run 229 as signal, the background of the run 228; see
[Simulation and data](SimulationAndData.md)) on their calibrated datasets
(`Dataset_<sample>_Calibrated.root`), selected at the 80 % of the run 229 (`Selection.yaml`); the log odds
of the Micromegas (`LogOdds.yaml`, `LogOddsSelection.yaml`, with the simulated 55Fe as reference) is kept
for comparison,
and those of muons and neutrons the efficiency of the vetoes for the events like X-rays: together, a
background model.

The chain of the simulations, with the same configurations as the data and parameters: the simulated 55Fe
is the calibration (`--set calibration=...` of `Calibration.yaml`, `--set reference=...` of the log odds;
its gain is that of the simulation, not of the data), and the samples are named without "_" (e.g. Fe55,
U238Body, MuonsCRY). Without vetoes (55Fe, contaminations, environmental gammas), e.g. the 55Fe and the U238
of the chamber body, from the parent folder of the repository (the datasets in `datasets/`):

```bash
restManager --c IAXO/simulations/Geant4ToRaw.yaml --i Run00001_fe55_calibration_IAXO.root
restManager --c IAXO/analysis/RawToTracks.yaml --i R00001_RAW_fe55_calibration_IAXO.root \
    --set input=simulation
restManager --c IAXO/simulations/Geant4ToRaw.yaml --i Run00001_U238_chamberBodyVolume_IAXO.root
restManager --c IAXO/analysis/RawToTracks.yaml --i R00001_RAW_U238_chamberBodyVolume_IAXO.root \
    --set input=simulation
mkdir -p datasets
cd datasets
restRoot -l -b -q -e 'REST_GenerateDataSet("../IAXO/analysis/datasets/DataSet.yaml", "dataSet",
                     "Dataset_Fe55.root", "../R00001_ANA_fe55_calibration_IAXO.root")'
restRoot -l -b -q -e 'REST_GenerateDataSet("../IAXO/analysis/datasets/DataSet.yaml", "dataSet",
                     "Dataset_U238Body.root", "../R00001_ANA_U238_chamberBodyVolume_IAXO.root")'
restManager --c ../IAXO/analysis/datasets/Calibration.yaml --i Dataset_Fe55.root \
    --set calibration=Dataset_Fe55.root
restManager --c ../IAXO/analysis/datasets/Calibration.yaml --i Dataset_U238Body.root \
    --set calibration=Dataset_Fe55.root
restManager --c ../IAXO/analysis/datasets/TMVA.yaml --i Dataset_Run229_Calibrated.root --set vetoes=false \
    --set signal=Dataset_Run229_Calibrated.root --set background=Dataset_Run228_Calibrated.root
restManager --c ../IAXO/analysis/datasets/TMVA.yaml --i Dataset_U238Body_Calibrated.root --set vetoes=false \
    --set signal=Dataset_Run229_TMVA.root
restManager --c ../IAXO/analysis/datasets/Selection.yaml --i Dataset_U238Body_TMVA.root \
    --set reference=Dataset_Run229_TMVA.root
restManager --c ../IAXO/analysis/datasets/BackgroundPlots.yaml --set sample=U238Body_Selected \
    --set time=exposureTime --set vetoes=false
```

The BDT is trained once (`Dataset_Run229_TMVA.root` keeps it) and classifies every simulation; the
datasets of the runs 229 and 228 (`Dataset_Run229_Calibrated.root`, `Dataset_Run228_Calibrated.root`) are
those of [Simulation and data](SimulationAndData.md). With the log odds instead, the simulated 55Fe is the
reference (`LogOdds.yaml --set reference=Dataset_Fe55_Calibrated.root` on Fe55 and on the sample, then
`LogOddsSelection.yaml --set reference=Dataset_Fe55_LogOdds.root`); its log odds must be computed with the
same `LogOdds.yaml` as the sample (a reference of other ranges selects nothing).

The selected events of a contamination over its decays simulated (`nEvents` of its `TRestGeant4Metadata`)
are its background per decay, scaled by the activity of the volume in the background model; with the
activity in the simulation (`Contamination.yaml --set activity="2 mBq"`, the specific activity times the
mass of the volume), its exposure is the decays over the activity and `BackgroundPlots.yaml --set
time=exposureTime` gives its rate directly. The exposure of the cosmic rays needs the units of the content
of their spectra (the title of the z axis, e.g. "Counts / s / cm2"); `simulations/cosmics/SetFluxUnits.C`
sets it in the histograms of the legacy files without one. With vetoes
(cosmic rays, `Cosmics.yaml`, e.g. the muons of CRY), the Micromegas and the vetoes of the same restG4 file
are processed apart and combined, calibrated and selected by the BDT of the Micromegas alone as the
simulations without vetoes,
and `BackgroundPlots.yaml` gives the rate with the exposure of the simulation (`exposureTime`, the real time
it represents, written by restG4 and kept by the chain) without and with the veto cut: the efficiency of the
vetoes for the events like X-rays:

```bash
restManager --c IAXO/simulations/Geant4ToRaw.yaml --i Run00001_cryShowers_muons_IAXO.root
restManager --c IAXO/analysis/RawToTracks.yaml --i R00001_RAW_cryShowers_muons_IAXO.root \
    --set input=simulation
restManager --c IAXO/simulations/Geant4ToRawVetoes.yaml --i Run00001_cryShowers_muons_IAXO.root
restManager --c IAXO/analysis/VetoAnalysis.yaml --i R00001_VETORAW_cryShowers_muons_IAXO.root \
    --set input=simulation
mkdir -p datasets
cd datasets
restRoot -l -b -q -e 'REST_GenerateDataSet("../IAXO/analysis/datasets/DataSet.yaml", "dataSet",
                     "Dataset_MuonsCRY.root", "../R00001_ANA_cryShowers_muons_IAXO.root")'
restRoot -l -b -q -e 'REST_GenerateDataSet("../IAXO/analysis/datasets/VetoDataSet.yaml", "dataSet",
                     "Dataset_MuonsCRY_Veto.root", "../R00001_VETO_cryShowers_muons_IAXO.root")'
restManager --c ../IAXO/analysis/datasets/Combine.yaml --i Dataset_MuonsCRY.root \
    --set vetoDataSet=Dataset_MuonsCRY_Veto.root
restManager --c ../IAXO/analysis/datasets/Calibration.yaml --i Dataset_MuonsCRY-Vetoes.root \
    --set calibration=Dataset_Fe55.root
restManager --c ../IAXO/analysis/datasets/TMVA.yaml --i Dataset_MuonsCRY-Vetoes_Calibrated.root \
    --set vetoes=false --set signal=Dataset_Run229_TMVA.root
restManager --c ../IAXO/analysis/datasets/Selection.yaml --i Dataset_MuonsCRY-Vetoes_TMVA.root \
    --set reference=Dataset_Run229_TMVA.root
restManager --c ../IAXO/analysis/datasets/BackgroundPlots.yaml --set sample=MuonsCRY-Vetoes_Selected \
    --set time=exposureTime
```

A simulation without vetoes in `BackgroundPlots.yaml`: `--set vetoes=false`.

## Not migrated

Not migrated from the legacy analysis: the energy calibration of the veto bases
(`channelIDToADCtoEnergyFactor`), the macros of cuts of iaxo-analysis (`optimizeCuts*`, `cutsCombined*`,
`neutronCuts2.C`: the dataset chain replaces them) and the analysis of CAST.
