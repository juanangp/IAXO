# Datasets

The configurations are in `analysis/datasets/`. The datasets are generated in a working folder outside
the repository, e.g. `datasets/` beside it, from the analysis outputs: the configurations are given with
their path (`../IAXO/analysis/datasets/...`; their includes, `cuts.yaml`, are found beside them) and the
datasets by their names in the working folder.

## Names

A dataset is named `Dataset_<sample>_<kind>[_<step>...].root`: the sample without "_" (e.g. `Calibration`,
`Background346-A`, `Fe55`, `U238Body`, `MuonsCRY`), its kind, and the steps of the chain it went through,
each one adding its own (the tags `[sample]` and `[kind]` of their `inputFormat` carry them to the output):

| Kind or step | Configuration | Name |
|---|---|---|
| Micromegas | `DataSet.yaml` (`REST_GenerateDataSet`) | `Dataset_<sample>_MM.root` |
| Vetoes | `VetoDataSet.yaml` (`REST_GenerateDataSet`) | `Dataset_<sample>_Veto.root` |
| Micromegas and vetoes | `Combine.yaml` | `Dataset_<sample>_Combined.root` |
| Calibrated | `Calibration.yaml` | `Dataset_<sample>_<kind>_Calibrated.root` |
| BDT of the Micromegas and the vetoes | `TMVA.yaml` | `Dataset_<sample>_<kind>_BDT.root` |
| BDT of the Micromegas alone | `TMVA.yaml --set vetoes=false` | `Dataset_<sample>_<kind>_BDTMM.root` |
| Selected by a BDT | `Selection.yaml` | `Dataset_<sample>_<kind>_BDT_Selected.root`, `..._BDTMM_Selected.root` |
| Log odds and its selection | `LogOdds.yaml`, `LogOddsSelection.yaml` | `Dataset_<sample>_<kind>_LogOdds.root`, `..._LogOddsSelected.root` |

E.g. `Dataset_Background_Combined_BDT_Selected.root` (data with vetoes) or
`Dataset_U238Body_MM_BDTMM_Selected.root` (a simulation without vetoes).

## Data

The chain of the data combines the Micromegas and the vetoes: the datasets of the Micromegas
(`DataSet.yaml`, from `RawToTracks.yaml`) and of the vetoes (`VetoDataSet.yaml`, from `VetoAnalysis.yaml`) of
the same runs are combined event by event (`Combine.yaml`) and calibrated (`Calibration.yaml`: on
the energy of the main track of the calibration of the Micromegas; the 55Fe peak fitted on its low energy
side, the escape peak of argon in a wider window). A BDT (`TMVA.yaml`) is trained with the observables of
the Micromegas (those of the legacy IAXO analysis) and of the vetoes, with the
calibration as signal (the 55Fe peak, 4-8 keV, and the escape peak of argon, 2.5-3.5 keV, fiducial region
r < 1 cm) and the background in 1-10 keV in the whole readout (at any energy, mostly tracks of muons, it
selected as the log odds and rejected the X-rays out of the 55Fe peak). Not the
time since the previous event (`TRestDataSetTardis`): it depends on the rate of the run (milliseconds in a
55Fe calibration, seconds in a background run), the BDT learns that difference and the X-rays of a
background run (the signal searched) look like background in it; with it the background selected was far
too low. The selection (`Selection.yaml`) keeps
the background with the score of the 80 % of the calibration, at any position and energy (the cuts select
only the calibration). By hand, for a calibration and a background:

```bash
mkdir -p datasets
cd datasets
for s in Calibration Background; do
  restRoot -l -b -q -e 'REST_GenerateDataSet("../IAXO/analysis/datasets/DataSet.yaml", "dataSet",
                       "Dataset_'$s'_MM.root", "<dir>/R*_ANA_*_'$s'.root")'
  restRoot -l -b -q -e 'REST_GenerateDataSet("../IAXO/analysis/datasets/VetoDataSet.yaml", "dataSet",
                       "Dataset_'$s'_Veto.root", "<dir>/R*_VETO_*_'$s'.root")'
  restManager --c ../IAXO/analysis/datasets/Combine.yaml --i Dataset_${s}_MM.root \
      --set vetoDataSet=Dataset_${s}_Veto.root
  restManager --c ../IAXO/analysis/datasets/Calibration.yaml --i Dataset_${s}_Combined.root \
      --set calibration=Dataset_Calibration_MM.root
done
restManager --c ../IAXO/analysis/datasets/TMVA.yaml --i Dataset_Calibration_Combined_Calibrated.root
restManager --c ../IAXO/analysis/datasets/TMVA.yaml --i Dataset_Background_Combined_Calibrated.root \
    --set signal=Dataset_Calibration_Combined_BDT.root
restManager --c ../IAXO/analysis/datasets/Selection.yaml --i Dataset_Background_Combined_BDT.root
restManager --c ../IAXO/analysis/datasets/BackgroundPlots.yaml --set sample=Background_Combined_BDT_Selected
```

Here the BDT classifies the background it was trained with, so its selection is optimistic: the analysis of
the data (`DataChain.sh`, below) trains a BDT per campaign and classifies the background of each campaign
with the BDTs of the other campaigns.

The signal of the BDT is the calibration with its vetoes, so their accidental peaks are learnt as
signal-like. The vetoes are analysed in time (`VetoAnalysis.yaml`: `TRestRawToDetectorSignalProcess` with
the pulses over the noise of each veto, times in us from the trigger, and
`TRestDetectorSignalPeaksFinderProcess`), and the BDT uses three of their observables (`VetoDataSet.yaml`):
the number of veto peaks at the trigger (`vetoPeaksTrigger`, -1 to 3 us), of their pairs within 0.5 us
(`vetoCoincidentTrigger`) and of those over 1400 ADC
(`vetoLargeTrigger`, the pulse of a muon; the accidental peaks have a median of 243 ADC). The BDT has the
ranges of the log odds as sanity cuts (`ranges` in `TMVA.yaml`): an entry with an observable out of them
gets no score and is never selected. The numbers of veto peaks before the trigger
(`vetoPeaksBefore28to10us`, `10to1us`) and after it (`vetoPeaksDelayed3to10us`, `10to30us`, `30to60us`) are
in the datasets but not in the BDT: they count mostly accidental peaks, whose rate differs from run to run,
with no separation between X-rays and background, and the BDT learnt the conditions of the runs (the
background of a campaign selected by its own BDT had half the counts of the BDTs of the other campaigns);
the delayed groups of vetoes in the background are mostly afterpulses of the photomultipliers after a muon
at the trigger, events already rejected. `BackgroundPlots.yaml` draws the spectrum of a combined
dataset (0 to 14 keV, bins of 0.5 keV, rate per cm2) in the fiducial regions of the background, the main
track within 1 cm and 2 cm of the centre (3.14 and 12.57 cm2), without and with the veto cut (below), and
gives the counts and the rate in each region in the windows of the background, 1 to 7 keV and 1 to 10 keV.
The calibration by segments of the readout (gain map, `GainMap.yaml`) is not part of the chain: it is for
special runs (e.g. a calibration illuminating the whole readout).

### The veto cut

The veto cut (`cuts.yaml: vetoes`, in `BackgroundPlots.yaml` and in the summary of `DataChain.sh`) rejects
an event if the vetoes have, in the window of the trigger, from -1 to 3 us after the trigger of the
Micromegas, two peaks within 0.5 us (`vetoCoincidentTrigger`), or one over 1400 ADC from its baseline
(the prompt signals of the muons in the vetoes are at 0.6 to 2.6 us, in the run 346 and in the
simulations). A veto peak is a peak of a pulse of a veto signal over the noise of that veto
(`VetoAnalysis.yaml`): the points over 3 sigmas of the baseline of the signal, a pulse of at least 3 of
them with its maximum over 5 sigmas, then its peaks over 20 ADC, one per pulse (5 us apart). So:

- two peaks within 0.5 us (of any vetoes: a muon crossing the shielding goes through several at once, the
  crosstalk between vetoes is 0 to 0.4 us late), or one over 1400 ADC (a muon seen by a single veto),
  reject the event. Until 2026-12-02 two peaks anywhere in the window rejected it, also two accidental
  peaks (~2.5 % of the X-rays; within 0.5 us ~0.6 %); 34 of the 35 events of 1 to 10 keV rejected by two
  peaks or more below 1400 ADC have a pair within 0.5 us. A single smaller peak passes: mostly an
  accidental peak (with one peak rejecting, about 20 % of the X-rays were lost; ~10 % of the accidental
  peaks are over 1400 ADC). Until 2026-12-02 the single peak had to saturate the ADC (3500 ADC): 10 of the
  98 events of 1 to 10 keV in r < 2 cm selected by the BDT of the Micromegas in the four campaigns passed
  with a single peak of 1400 to 3500 ADC, 7 of them at 7 to 10 keV (copper fluorescence of a muon). It is
  not a threshold on the sum of the vetoes, nor on a veto being "on" during the event;
- the peaks are detected relative to the noise of each veto (the gains of the vetoes differ, a muon gives
  from ~300 to ~3300 ADC); 1400 ADC only marks the large single pulses;
- the peaks out of the window, before the trigger or delayed (e.g. neutron captures), are not used: in the
  events passing the cut there is no excess of groups of vetoes before or after the trigger (a wider window
  or a sliding window of groups of vetoes rejected a few more events at the cost of more accidentals);
- the events without veto peaks pass, also those without veto data.

The vetoes see many accidental peaks, not related to the event (flat in time, from almost every veto; runs
344 and 346: a large peak in 16 % of the windows of 4 us), so the veto cut also rejects X-rays: its signal
efficiency is the fraction of a calibration that passes it (given by the summary of `DataChain.sh`).
`analysis/VetoAccidentals.yaml` gives the fraction of the events with peaks in the window of the trigger and
in a control window, on the output of `VetoAnalysis.yaml`. The BDT needs no correction: its efficiency (80
%) is that of the calibration with its vetoes, accidental peaks included.

### DataChain.sh

`analysis/DataChain.sh` analyses the data with vetoes, from any folder (rest-for-physics-toolkit set up),
given the runs (numbers, ranges first-last or pairs background@calibration, separated by spaces) and the
number of files analysed at a time:

```bash
IAXO/analysis/DataChain.sh <data dir> <output dir> "333-334 336 338-342 344 346" 16 2>&1 | tee chain.log
DRY_RUN=1 IAXO/analysis/DataChain.sh <data dir> <output dir> "333-334 336 338-342 344 346" \
    2>&1 | tee dryrun.log  # the commands, not launched
```

The type of each run (calibration or background) is that of its file names. Each background run is
analysed with the last calibration run before it among the runs given (a campaign, named after its
calibration run): a run left out of the list is not analysed nor used as calibration. E.g. the list above
leaves out the calibrations 335 (its gain changed during the run: two peaks in its spectrum), 337 (a single
file), 343 (no background between it and 344) and 345 (another mesh voltage, 320 V), and gives:

| Campaign (calibration) | Background |
|---|---|
| 333 | 334, 336, 338, 339 |
| 340 | 341, 342 |
| 344 | 346 |

A background written `<background>@<calibration>` goes with that calibration instead, also with a later one
(e.g. a background without a calibration before it: `"339@340 342"` analyses 339 and 342 with the
calibration 340); both runs are analysed.

The script writes the campaigns before starting, and the summary has them in its first table.

1. Each FEMDAQ file of the runs (`Run<run>_..._<subrun>.root`) goes through `RawToTracks.yaml` and
   `VetoAnalysis.yaml`, in the folder of its run (`<output dir>/<run>`), `jobs` files at a time (8 by
   default, 1-2 GB of memory each). A file already processed (marker `<output>.done`) is skipped, so the
   script can be launched again after a stop, or with other runs, without analysing a file twice.
2. In `<output dir>/datasets`, for each campaign `<N>` (its calibration run), each dataset named after its
   own runs: the calibration after `<N>`, the background after its runs `<B>` (joined by `+`, e.g.
   `339+342`):
   - the calibration: `Dataset_Calibration<N>_MM`, `_Veto`, `_Combined` and `_Combined_Calibrated`;
   - the whole background of the campaign the same way (its files linked in `<output dir>/campaigns/<N>`):
     `Dataset_Background<B>_MM` ... `_Combined_Calibrated`;
   - two BDTs, of the Micromegas and the vetoes (`BDT`) and of the Micromegas alone (`BDTMM`, the vetoes
     then only the veto cut, as for the simulations), trained with the calibration of the campaign as
     signal and its whole background (`Dataset_Calibration<N>-By<N>_Combined_BDT.root`...);
   - the log odds of the Micromegas (`LogOdds.yaml`), with the PDFs of the calibration only (no training
     with the background, so the whole background is classified), of the calibration and of the
     background, selected at 80 % of the calibration (`LogOddsSelection.yaml`:
     `Dataset_Background<B>_Combined_LogOddsSelected.root`): a reference independent of the background
     for the BDTs;
   - `BackgroundPlots.yaml` on the whole background before the selections and after the log odds
     (`BackgroundPlots_Background<B>_Combined_Calibrated.pdf`, `..._LogOddsSelected.pdf`).

   Then the background of each campaign is classified by its own BDTs and selected at 80 % of its
   calibration (`Dataset_Background<B>-By<N>_Combined_BDT_Selected.root`...). Those BDTs were trained with
   that background, so the selection is optimistic: the BDT learns the few signal-like events it then
   counts.

   With `CROSS_BDT=1`, each campaign M is also classified by the BDTs trained by every other campaign N:
   its calibration (`Dataset_Calibration<M>-By<N>_Combined_BDT.root`...) and its background
   (`Dataset_Background<B>-By<N>_...`), selected at 80 % of its own calibration classified by the same BDT.
   The result of a campaign is then the mean of the BDTs of the other campaigns (no background event is
   classified by a BDT trained with it, and each BDT is trained with a whole background), its own BDTs only
   in the matrices of the summary, to compare; the matrices also show how much the result depends on the
   campaign of the training (gain, noise, vetoes). It takes N x N classifications of the calibrations and
   the backgrounds (much longer).

   Then the summary of the campaigns (`datasets/DataChainSummary.C`: `logs/summary.log` and
   `DataChainSummary.pdf`): the runs of each campaign, calibration peak and resolution, gain and FWHM of
   each calibration file in time, the cuts and the ROC integral of the BDTs, their observables sorted by
   their importance in the BDT, with their separation between signal and background (the mean over the
   campaigns: which observables are the best ones), efficiency of the five selections (BDT with the
   vetoes, BDT of the Micromegas alone, that BDT with the veto cut, and the log odds without and with the
   veto cut) at the 55Fe peak and at the escape peak of argon (~3 keV), background rates in r < 1 and 2 cm
   and in 1-7 and 1-10 keV, with `CROSS_BDT=1` the matrices of the BDTs (the background of each campaign
   left by the BDT of each campaign, in 1-7 keV) and the hitmaps of the main track. It can be made again
   alone, in the folder
   of the datasets, of some
   campaigns (`<calibration>/<background runs>`, as the summary names them in its tables and figures):
   `restRoot -l -b -q -e '.x <IAXO>/analysis/datasets/DataChainSummary.C+(".", "333/334 340/339+342")'`.

The spread of the gain of the files of a
calibration (`Gain RMS` of the summary and its page of the gain in time) shows a calibration with a gain
change, to be left out of the list. Options by environment variables: `STEP` (`all`, `files`
or `datasets`), `CROSS_BDT=1` (above), `RAW_TO_TRACKS_OPTIONS` and `VETO_OPTIONS` (e.g.
`"--set sampling=20ns"`), `DRY_RUN=1`. The
readout of the vetoes is that of the run 346: the DAQ channels of earlier runs are checked by the DaqID
warnings of `VetoAnalysis.yaml`.

## Simulations

The simulations are not analysed in the same way: reproducing the vetoes of the data (accidentals, gains,
noise of each veto) is not attempted. The simulations of 55Fe, environmental gammas and contaminations give
the background of the detector without muons, analysed with the BDT of the Micromegas alone trained with the
data (`TMVA.yaml --set vetoes=false`: the 55Fe of the run 229 as signal, the background of the run 228; see
[Simulation and data](SimulationAndData.md)) on their calibrated datasets
(`Dataset_<sample>_MM_Calibrated.root`), selected at the 80 % of the run 229 (`Selection.yaml`); the log
odds of the Micromegas (`LogOdds.yaml`, `LogOddsSelection.yaml`, with the simulated 55Fe as reference) is
kept for comparison, and those of muons and neutrons the efficiency of the vetoes for the events like
X-rays: together, a background model.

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
                     "Dataset_Fe55_MM.root", "../R00001_ANA_fe55_calibration_IAXO.root")'
restRoot -l -b -q -e 'REST_GenerateDataSet("../IAXO/analysis/datasets/DataSet.yaml", "dataSet",
                     "Dataset_U238Body_MM.root", "../R00001_ANA_U238_chamberBodyVolume_IAXO.root")'
restManager --c ../IAXO/analysis/datasets/Calibration.yaml --i Dataset_Fe55_MM.root \
    --set calibration=Dataset_Fe55_MM.root
restManager --c ../IAXO/analysis/datasets/Calibration.yaml --i Dataset_U238Body_MM.root \
    --set calibration=Dataset_Fe55_MM.root
restManager --c ../IAXO/analysis/datasets/TMVA.yaml --i Dataset_Run229_MM_Calibrated.root \
    --set vetoes=false \
    --set signal=Dataset_Run229_MM_Calibrated.root --set background=Dataset_Run228_MM_Calibrated.root
restManager --c ../IAXO/analysis/datasets/TMVA.yaml --i Dataset_U238Body_MM_Calibrated.root \
    --set vetoes=false --set signal=Dataset_Run229_MM_BDTMM.root
restManager --c ../IAXO/analysis/datasets/Selection.yaml --i Dataset_U238Body_MM_BDTMM.root \
    --set reference=Dataset_Run229_MM_BDTMM.root
restManager --c ../IAXO/analysis/datasets/BackgroundPlots.yaml --set sample=U238Body_MM_BDTMM_Selected \
    --set time=exposureTime --set vetoes=false
```

The BDT is trained once (`Dataset_Run229_MM_BDTMM.root` keeps it) and classifies every simulation; the
datasets of the runs 229 and 228 (`Dataset_Run229_MM_Calibrated.root`, `Dataset_Run228_MM_Calibrated.root`)
are those of [Simulation and data](SimulationAndData.md). With the log odds instead, the simulated 55Fe is
the reference (`LogOdds.yaml --set reference=Dataset_Fe55_MM_Calibrated.root` on Fe55 and on the sample,
then `LogOddsSelection.yaml --set reference=Dataset_Fe55_MM_LogOdds.root`); its log odds must be computed
with the same `LogOdds.yaml` as the sample (a reference of other ranges selects nothing).

The selected events of a contamination over its decays simulated (`nEvents` of its `TRestGeant4Metadata`)
are its background per decay, scaled by the activity of the volume in the background model; with the
activity in the simulation (`Contamination.yaml --set activity="2 mBq"`, the specific activity times the
mass of the volume), its exposure is the decays over the activity and `BackgroundPlots.yaml --set
time=exposureTime` gives its rate directly. The exposure of the cosmic rays needs the units of the content
of their spectra (the title of the z axis, e.g. "Counts / s / cm2"); `simulations/cosmics/SetFluxUnits.C`
sets it in the histograms of the legacy files without one. With vetoes (cosmic rays, `Cosmics.yaml`, e.g.
the muons of CRY), the Micromegas and the vetoes of the same restG4 file are processed apart and combined,
calibrated and selected by the BDT of the Micromegas alone as the simulations without vetoes, and
`BackgroundPlots.yaml` gives the rate with the exposure of the simulation (`exposureTime`, the real time it
represents, written by restG4 and kept by the chain) without and with the veto cut: the efficiency of the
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
                     "Dataset_MuonsCRY_MM.root", "../R00001_ANA_cryShowers_muons_IAXO.root")'
restRoot -l -b -q -e 'REST_GenerateDataSet("../IAXO/analysis/datasets/VetoDataSet.yaml", "dataSet",
                     "Dataset_MuonsCRY_Veto.root", "../R00001_VETO_cryShowers_muons_IAXO.root")'
restManager --c ../IAXO/analysis/datasets/Combine.yaml --i Dataset_MuonsCRY_MM.root \
    --set vetoDataSet=Dataset_MuonsCRY_Veto.root
restManager --c ../IAXO/analysis/datasets/Calibration.yaml --i Dataset_MuonsCRY_Combined.root \
    --set calibration=Dataset_Fe55_MM.root
restManager --c ../IAXO/analysis/datasets/TMVA.yaml --i Dataset_MuonsCRY_Combined_Calibrated.root \
    --set vetoes=false --set signal=Dataset_Run229_MM_BDTMM.root
restManager --c ../IAXO/analysis/datasets/Selection.yaml --i Dataset_MuonsCRY_Combined_BDTMM.root \
    --set reference=Dataset_Run229_MM_BDTMM.root
restManager --c ../IAXO/analysis/datasets/BackgroundPlots.yaml \
    --set sample=MuonsCRY_Combined_BDTMM_Selected --set time=exposureTime
```

A simulation without vetoes in `BackgroundPlots.yaml`: `--set vetoes=false`.

## Not migrated

Not migrated from the legacy analysis: the energy calibration of the veto bases
(`channelIDToADCtoEnergyFactor`), the macros of cuts of iaxo-analysis (`optimizeCuts*`, `cutsCombined*`,
`neutronCuts2.C`: the dataset chain replaces them) and the analysis of CAST.
