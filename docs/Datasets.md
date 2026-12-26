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
| Micromegas | `DataSet.yaml` | `Dataset_<sample>_MM.root` |
| Vetoes | `VetoDataSet.yaml` | `Dataset_<sample>_Veto.root` |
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
  restManager --c ../IAXO/analysis/datasets/DataSet.yaml --i "<dir>/R*_ANA_*_${s}.root" \
      --o Dataset_${s}_MM.root
  restManager --c ../IAXO/analysis/datasets/VetoDataSet.yaml --i "<dir>/R*_VETO_*_${s}.root" \
      --o Dataset_${s}_Veto.root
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

Here the BDT classifies the background it was trained with, so its selection may be optimistic: the
analysis of the data (`HighLevel.sh`, below) trains two BDTs with all the runs (`folds: 2`): the one
trained with the events of even eventID scores the odd ones and the other way round, so no event is scored
by a BDT that saw it.

The signal of the BDT is the calibration with its vetoes, so their accidental peaks are learnt as
signal-like. The vetoes are analysed in time (`VetoAnalysis.yaml`: `TRestRawToDetectorSignalProcess` with
the pulses over the noise of each veto, times in us from the trigger, and
`TRestDetectorSignalPeaksFinderProcess`), and the BDT uses three of their observables (Observables
of the BDT, below). `BackgroundPlots.yaml` draws the spectrum of a combined
dataset (0 to 14 keV, bins of 0.5 keV, rate per cm2) in the fiducial regions of the background, the main
track within 1 cm and 2 cm of the centre (3.14 and 12.57 cm2), without and with the veto cut (below), and
gives the counts and the rate in each region in the windows of the background, 1 to 7 keV and 1 to 10 keV.
The calibration by segments of the readout (gain map, `GainMap.yaml`) is not part of the chain: it is for
special runs (e.g. a calibration illuminating the whole readout): `analysis/sources/GainMap.yaml` makes it
with a 37Ar run (the 2.82 keV line, the argon in the whole drift volume).

The gain of each strip (`ChannelGain.yaml`, TRestDataSetChannelGain) is fitted on the 55Fe peak of a
calibrated calibration dataset (the amplitudes of the strips, kept by `DataSet.yaml`): the corrected X and
Y strips of each event collect the same charge; the dead strips (DAQ 4443, 4476, 4602) are not fitted and
the events near them not used. The data are not corrected for them (the energy is corrected only by
position, with the gain map): they are given to the simulation,
`simulations/Geant4ToRaw.yaml --set channelGains=Dataset_Calibration_MM_ChannelGain.root`, so the
simulated events have the gain differences of the strips of the data. In the run 344 the Y strips above
Y = 2 mm collect ~7 % less charge than the X strips, and the dead strips explain most of the rest of the X/Y
balance (EnergyBalance 0.059); its 2486 events give gains with a statistical error of ~0.09, mostly noise:
more calibration events are needed before using them.

The time shifts of the AGET chips are measured on the raw events of a calibration: `RawToTracks.yaml`
stores the time of each chip in each event (`chipTimeShift_BlockTimes`, TRestRawSignalTimeShiftProcess);
the X and the Y strips of an event see the same charge at the same time, so the times of an X chip and a
Y chip differ by their offsets. Processing a run with
`RawToTracks.yaml --set timeShifts=<the ANA file of the calibration>` fits the offsets on that file, rounds
them to whole samples and shifts the signals of every event: the calibration again and the background of
its period, then the datasets and the calibration. In the run 344 the chips 1 (X < 0) and 2 (Y < 0) sample
one clock cycle (40 ns) before the chips 0 and 3 (measured offsets -0.95, -1.05 and -0.03 samples): the Z of
the XZ and YZ tracks differed by ~1.25 mm in two quadrants, MaxTrackSigmaZ 0.67 mm (0.51 mm with the shifts,
simulation 0.36 mm).

### Observables of the BDT

`TMVA.yaml` trains the BDT on 9 observables with the vetoes (output `_BDT`), and on the 6 of the Micromegas
alone with `vetoes=false` (output `_BDTMM`, also for the simulations).

Micromegas (`trackAnalysis` of `RawToTracks.yaml`, `TRestTrackAnalysisProcess`): the X strips give XZ hits
and the Y strips YZ hits, with Z = v_drift t (`timeProjection`); the hits are grouped in tracks and
`MaxTrack_<P>` is the most energetic track of the projection P. The widths are standard deviations weighted
by the energy, about the energy-weighted mean: sigma_X = sqrt(sum E_i (x_i - <x>)^2 / sum E_i)
(`TRestHits::GetSigmaX`).

| Observable (prefix `trackAnalysis_`) | Meaning | Range |
|---|---|---|
| `MaxTrack_XZ_SigmaX` | X width of the main XZ track (mm) | [0, 10) |
| `MaxTrack_YZ_SigmaY` | Y width of the main YZ track (mm) | [0, 10) |
| `MaxTrack_XZ_SigmaZ` | Longitudinal (Z, drift) width of the main XZ track (mm) | [0, 3) |
| `MaxTrack_YZ_SigmaZ` | Longitudinal width of the main YZ track (mm) | [0, 3) |
| `EnergyBalance_XZ_YZ` | (E_XZ - E_YZ) / (E_XZ + E_YZ) of the two main tracks | [-1, 1) |
| `SigmaBalance_XZ_YZ` | (sigma_X - sigma_Y) / (sigma_X + sigma_Y) of the main XZ, YZ tracks | [-0.6, 0.6) |

Both balances are 0 when the denominator is 0. The ranges are those of `LogOdds.yaml`, sanity cuts
(`ranges` in `TMVA.yaml`): an entry with an observable out of them is left out of the training and gets a
NaN score (never selected).

Vetoes (`VetoDataSet.yaml`): `VetoAnalysis.yaml` keeps the channels of the vetoes (4612-4907), corrects
their baseline, converts the pulses over the noise of each veto into signals (`vetoToSignal`,
`TRestRawToDetectorSignalProcess`, sampling 200 ns, times in us from the trigger) and finds their peaks
(`vetoPeaks`, `TRestDetectorSignalPeaksFinderProcess`: threshold 20 ADC, one peak per pulse with a minimum
distance of 5 us; `vetoPeaks_PeaksTime`, `vetoPeaks_PeaksAmplitude`).

| Observable | Definition |
|---|---|
| `vetoPeaksTrigger` | Peaks with -1 <= t < 3 us, the trigger window (prompt veto peaks at 0.6-2.6 us) |
| `vetoCoincidentTrigger` | Pairs of those peaks within 0.5 us (a muon crossing several vetoes, a shower) |
| `vetoLargeTrigger` | Those peaks over 1400 ADC, a muon (medians: 1751 ADC at the trigger, 243 accidental) |

Left out on purpose:

- the energy ratio of the main track (`MaxTrackEnergyRatio`): a hard cut (below 4 %, `cuts.yaml:energyRatio`)
  instead of an observable, which the BDT used as a split at 0;
- `MaxTrackSigmaZ` (2026-12-10): nearly the XZ and YZ SigmaZ again;
- the veto peaks before the trigger (`vetoPeaksBefore28to10us`, `10to1us`) and after it
  (`vetoPeaksDelayed3to10us`, `10to30us`, `30to60us`), kept in the datasets for studies: they count mostly
  accidental peaks, whose rate differs from run to run, with no separation between X-rays and background
  (0.001-0.006), and the BDT learnt the conditions of the runs (the background of a campaign selected by its
  own BDT had half the counts of the BDTs of the other campaigns); the delayed groups of vetoes in the
  background are mostly afterpulses of the photomultipliers after a muon at the trigger, events already
  rejected;
- the time since the previous event (`TRestDataSetTardis`): it depends on the rate of each run (above).

The training uses two folds (even and odd eventID), 300 trees of depth 3, a minimum node size of 5 % and
bagged boosting (`options` in `TMVA.yaml`). The importance and the separation of each observable are stored
in the output dataset (`variableImportance`, `variableSeparation`; `REST_ViewTMVA` draws them) and in the
summary of `DataChain.sh`.

### The veto cut

The veto cut (`cuts.yaml: vetoes`, in `BackgroundPlots.yaml` and in the summary of `HighLevel.sh`) rejects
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
  or a sliding window of groups of vetoes rejected a few more events at the cost of more accidentals; with
  all the pairs, below). The neutron cut (`cuts.yaml: neutrons`, 2026-12-18) adds the pairs within 0.5 us
  from 3 to 30 us, the captures of the simulated neutrons, as a check ([Simulations](#simulations));
- the events without veto peaks pass, also those without veto data.

The veto peaks out of the window (`analysis/datasets/VetoWindows.C`, in the folder of the datasets): the
candidates of each background (log odds and veto cut, 1-10 keV) with veto peaks in a window before (-28 to
-10 us, -10 to -1 us) or after the trigger (3 to 10, 10 to 30, 30 to 60 us), by three criteria (a peak, two
within 0.5 us, a peak over 1400 ADC), against those expected from the accidentals of their calibration (its
X-rays with such peaks, also the loss of X-rays of a veto cut extended to that window). With the pairs
317/318, 333/334, 340/339, 340/342 and 344/346 (2026-12-03; 82 candidates in r < 2 cm, 164 in the readout)
the peaks are accidental: in r < 2 cm all the windows and criteria agree with the expected numbers (e.g. a
peak from -28 to -10 us: 53 observed, 52.8 expected), the highest a peak over 1400 ADC from 30 to 60 us (16
for 10.1, P = 0.05); in the readout three of the 30 tests have P of 0.02 to 0.04 (two within 0.5 us from -10
to -1 us, 11 for 5.5; from 10 to 30 us, 19 for 12.0, 9 of them in the background 346), as many as expected
by chance. No window extended improves the figure of merit (e.g. a peak over 1400 ADC from 30 to 60 us in r
< 2 cm: 0.88 of the X-rays for 66/82 of the background, 0.98 times ε/√B). The 9 events of 346 (listed by
`VetoWindowEvents`) are at the border of the readout (8 at r = 23-32 mm) with small pairs (43-1400 ADC) of
different sides or of neighbouring layers, and a few vetoes repeated (Bottom L1 V4, Top L2 V1 and V3): the
pattern of the simulated cosmic neutrons that pass the veto cut (below), but as many as the accidentals
would give. Some candidates have a muon-like peak a few us before the window (e.g. 7.7
keV, r < 2 cm, 2253 ADC at -3.4 us), as a stopped muon decaying could give, but no more than the accidental
large peaks (10 for 6.5 in the readout from -10 to -1 us, P = 0.12). The signals of the neutrons in the
vetoes come from simulations of neutrons with the vetoes (below, with `VetoWindowEvents` on their combined
datasets). With the quenching of the vetoes (2026-12-18), many more simulated neutrons pass the veto cut,
with delayed pairs: from 10 to 30 us, about 100 in the readout and 30 in r < 2 cm. The data do not show them
(below).

The vetoes see many accidental peaks, not related to the event (flat in time, from almost every veto; runs
344 and 346: a large peak in 16 % of the windows of 4 us), so the veto cut also rejects X-rays: its signal
efficiency is the fraction of a calibration that passes it (given by the summary of `HighLevel.sh`).
`analysis/VetoAccidentals.yaml` gives the fraction of the events with peaks in the window of the trigger and
in a control window, on the output of `VetoAnalysis.yaml`. The BDT needs no correction: its efficiency (80
%) is that of the calibration with its vetoes, accidental peaks included.

### DataChain.sh and HighLevel.sh

The data with vetoes are analysed in three levels, from any folder (rest-for-physics-toolkit set up):

1. every run of the data dir, whether it is used in the selection or not (`DataChain.sh`);
2. the datasets of the runs of the selection, each background with the calibration that is its reference,
   and the log odds (`DataChain.sh`);
3. the high level analysis, where calibrations and backgrounds are crossed: the BDT trained with all the
   runs, and the summary (`HighLevel.sh`).

```bash
IAXO/analysis/DataChain.sh <data dir> <output dir> <output dir>/pairs.txt 16 2>&1 | tee chain.log
IAXO/analysis/HighLevel.sh <output dir> <output dir>/pairs.txt 2>&1 | tee highlevel.log
DRY_RUN=1 IAXO/analysis/DataChain.sh <data dir> <output dir> <output dir>/pairs.txt \
    2>&1 | tee dryrun.log  # the commands, not launched
```

The runs of the selection are those of a file of pairs, not in the repository (it depends on the data taken
and on the runs chosen; e.g. `<output dir>/pairs.txt`, beside the results; its format in
`analysis/ReadPairs.sh`), a line per background:

```
# calibration  excluded  background  excluded
340            -         339         -
340            -         342         026-029
```

each background with its calibration (its energy calibration, the PDFs of its log odds and the cut of its
selections) and the subruns left out of each one (`-` for none; a list separated by commas of subruns or
ranges first-last). A calibration can be on several lines (with the same excluded subruns) or alone without
background; a background is on a single line, and needs a calibration. The type of each run (calibration
or background) is checked against its file names. The scripts write the pairs before starting.

1. `DataChain.sh`, step 1: each file of the runs of the pairs, without their excluded subruns (with
   `ALL_RUNS=1`, of every run of the data dir of type Calibration or Background), goes through
   `RawToTracks.yaml` and `VetoAnalysis.yaml` with the `input` of its DAQ, in the folder of its run
   (`<output dir>/<run>`), `jobs` files at a time (8 by default, 1-2 GB of memory each). The DAQ, run, subrun
   and type come from the file names (`daqFile` in `analysis/Common.sh`): FEMDAQ
   (`Run<run>_<tag>_<description>_<type>_<subrun>.root`), feminos-daq
   (`R<run>_<tag>_<type>_Vm_..._Clock_<clock>.root`, a file per run) or mclient
   (`R<run>_<tag>_<type>_..._Clock_<clock>-<subrun>.aqs`); the special runs (`LowGain`, or a source after
   the type, e.g. `R01094_LSC_Calibration_Ar37_...`) are not nominal runs and are skipped. A file already
   processed (marker `<output>.done` for FEMDAQ, `<file>_ANA.done` and `_VETO.done` otherwise) is skipped, so
   the script can be launched again after a stop or when new runs are taken, without analysing a file twice.
2. `DataChain.sh`, step 2, in `<output dir>/datasets`, each run of the pairs once, named after its run
   (`<sample>`: `Calibration<N>` or `Background<B>`), with its files not excluded (linked in
   `datasets/files/<sample>`):
   - `Dataset_<sample>_MM`, `_Veto`, `_Combined` and `_Combined_Calibrated` (a calibration with itself, a
     background with its calibration);
   - the log odds of the Micromegas (`LogOdds.yaml`), with the PDFs of the calibration (no training with
     the background, so each pair is analysed alone and all the events are classified), a background
     selected at 80 % of its calibration (`LogOddsSelection.yaml`:
     `Dataset_Background<B>_Combined_LogOddsSelected.root`). Since 2026-12-03 the PDFs have automatic
     bins (Freedman–Diaconis, from the calibration) and each term is −log of the density, so the result does
     not depend on a number of bins; the numbers of hits of the projections were replaced by their
     longitudinal widths (`trackAnalysis_MaxTrack_XZ_SigmaZ`, `_YZ_SigmaZ`, also in the BDT), and the energy
     ratio is no longer a term but a cut of the selection (`cuts.yaml:energyRatio`, the energy ratio
     below 4 %, so that a noise cluster does not reject an X-ray: ~96 % of the X-rays),
     included in the 80 %; the same cut, instead of an observable, for the BDTs since 2026-12-04 (their
     training and `Selection.yaml`);
   - `BackgroundPlots.yaml` on each background before the selections and after the log odds
     (`BackgroundPlots_Background<B>_Combined_Calibrated.pdf`, `..._LogOddsSelected.pdf`);
   - the background of all the backgrounds of the pairs together after the log odds: their
     `..._LogOddsSelected.root` linked in `datasets/All` and summed by `BackgroundPlots.yaml`
     (`All/BackgroundPlots_All.pdf`: counts and rates in r < 1 and 2 cm, 1-7 and 1-10 keV, without and
     with the veto cut, and the spectra).
3. `HighLevel.sh`, with the same output dir and file of pairs, after `DataChain.sh`:
   - the samples of the training (`Training.yaml`), merged from the calibrated datasets of all the runs of
     the pairs: the events of the calibrations (55Fe and escape peaks, r < 1 cm) as signal,
     `Dataset_TrainingSignal_Combined_Calibrated.root`, and of the backgrounds (1-10 keV) as background,
     `Dataset_TrainingBackground_Combined_Calibrated.root`;
   - two BDTs trained with them, of the Micromegas and the vetoes (`BDT`) and of the Micromegas alone
     (`BDTMM`, the vetoes then only the veto cut, as for the simulations), each one two folds of eventID
     (`TMVA.yaml`, `folds: 2`): the BDT trained with the events of even eventID scores those of odd eventID
     and the other way round. The eventID of a run has no relation with the event: odd and even are two
     random halves, and every event of the samples is used for the training; kept in
     `Dataset_TrainingSignal_Combined_BDT.root` and `_BDTMM.root`;
   - all the events of each run classified by the BDTs (`Dataset_<sample>_Combined_BDT.root`,
     `_BDTMM.root`); each background selected at 80 % of its calibration
     (`Dataset_Background<B>_Combined_BDT_Selected.root`...);
   - the background of all the backgrounds after each BDT (`AllBDT/BackgroundPlots_All_BDT.pdf` and
     `_BDTMM.pdf`), over the time of the runs;
   - the summary (`datasets/DataChainSummary.C`: `logs/summary.log` and `DataChainSummary.pdf`): the pairs,
     calibration peak and resolution, gain and FWHM of each calibration file in time, the cuts, the ROC
     integral of the BDTs and their observables sorted by their importance, with their separation between
     signal and background, efficiency of the five selections (BDT with the vetoes, BDT of the Micromegas
     alone, that BDT with the veto cut, and the log odds without and with the veto cut) at the 55Fe peak
     and at the escape peak of argon (~3 keV), the check of the training (efficiency at the 55Fe peak and
     background in the events of odd eventID, scored by the BDT trained with the even ones, and of even
     eventID, scored by the BDT trained with the odd ones: the same within their errors if both BDTs are
     equivalent), background rates in r < 1 and 2 cm
     and in 1-7 and 1-10 keV, the final numbers (efficiencies and background of all the pairs with each
     selection, and without a selection, alone and with the veto cut; first page of the PDF), the
     background spectra of all the pairs, and the hitmaps of the main track (logarithmic scale; the bin with
     the most events in the log, e.g. a noisy spot). It can be made again alone, in the folder of the
     datasets:

     ```bash
     restRoot -l -b -q -e \
         '.x <IAXO>/analysis/datasets/DataChainSummary.C+(".", "../pairs.txt")' \
         2>&1 | tee ../logs/summary.log
     ```

A change of the file of pairs needs step 2 again (`STEP=datasets`), then `HighLevel.sh`. To add pairs
without processing again those already processed, `APPEND=1` for both scripts:

```bash
APPEND=1 IAXO/analysis/DataChain.sh <data dir> <output dir> <output dir>/pairs.txt 16 2>&1 | tee chain.log
APPEND=1 IAXO/analysis/HighLevel.sh <output dir> <output dir>/pairs.txt 2>&1 | tee highlevel.log
```

- `DataChain.sh` (step 1 skips the files already processed anyway) makes the datasets of the runs of the
  pairs added only: a new calibration, a new background, or a background with another calibration;
- `HighLevel.sh` does not train the BDTs again: it classifies and selects those runs with the BDTs of the
  last complete launch, then the background of all the runs and the summary. In the check of the training
  (odd against even eventID) only the runs of that training count; the pairs whose background was added
  later are marked `*` (never seen by the BDTs: a test independent of the training);
- both stop, asking for a complete launch, if the configurations of `datasets/` or the installation of
  rest-for-physics-toolkit changed since the last complete launch, or (`DataChain.sh`) if the excluded
  subruns of a run already processed changed: the runs would be analysed with different versions.

A complete launch (without `APPEND`) processes every pair and trains the BDTs with all of them, so that the
pairs added enter the training. The state is in `datasets/state` (`ReadPairs.sh`): the signature of the
configurations and the installation of the last complete launch, what each run was made and classified
with, and the file of pairs of the training (`training_pairs.txt`). The spread of the
gain of the files of a calibration (`Gain RMS` of the summary and its page of the gain in time) shows a
calibration with a gain change, to be left out of the file. Options of `DataChain.sh` by environment
variables: `STEP` (`all`, `files` or `datasets`), `RAW_TO_TRACKS_OPTIONS` and `VETO_OPTIONS` (e.g.
`"--set sampling=20ns"`), `DRY_RUN=1` (also of `HighLevel.sh`). The readout of the vetoes is that of the run
346: the DAQ channels of earlier runs are checked by the DaqID warnings of `VetoAnalysis.yaml`.

### Without vetoes (IAXO-D1 at the LSC)

The runs of IAXO-D1 in the Canfranc Underground Laboratory (LSC) have no vetoes (a single FEM): the same
scripts with `VETOES=0` (both of them) analyse the Micromegas alone, without `VetoAnalysis.yaml`: the
datasets `Dataset_<sample>_MM.root` calibrated directly (`Dataset_<sample>_MM_Calibrated.root`,
`_MM_LogOdds`, `_MM_LogOddsSelected`...), only the BDT of the Micromegas (`BDTMM`) and no veto cut
(`BackgroundPlots.yaml vetoes=false`); the summary finds the `_MM_` datasets and shows the BDT of the
Micromegas and the log odds. Their file names have one more field
(`Run00200_OpenLoop_IAXOD1_LSC_Calibration_000.root`: `femdaqDescription=IAXOD1_LSC` of the input format).
The first bin of their FEMDAQ files is ~1650 ADC in every channel (baseline ~250): `commonNoiseReduction`
of `RawToTracks.yaml` searches the real signal, which excludes a channel from the estimate of the common
noise, only in the bins 10-500 (`signalRange`, the same for all the data); with the whole signal every
channel had real signal and the noise was never subtracted (Run00200: 55Fe peak of ~50 % FWHM instead of
~25 %). That bin, common to all the channels, is corrected as well.
The gas is the same (Ar + 2 % isobutane, 1.4 bar); the drift field enters the drift velocity, hence the
observables along z (e.g. `trackAnalysis_MaxTrackSigmaZ`): 600 V on the cathode and 325 V on the
Micromegas, 91.67 V/cm (`setups/LSC/setup.sh`). Runs with another field are given by a file of options
(`RUN_OPTIONS`, a line per run or range of runs, the first one of the run used), e.g.:

```text
# runs     options of RawToTracks.yaml (values with units without spaces)
156-190    --set driftField=100V/cm
```

The options per run of each setup are written by hand and committed in `setups/<setup>/runOptions.txt`.

The settings of each setup of IAXO-D1 are in `setups/<setup>/setup.sh`, loaded by both scripts with
`SETUP=LSC` or `SETUP=IAXOLab`: for the LSC `VETOES=0`, the file names, and for both the options per run
of `setups/<setup>/runOptions.txt` if it exists (a variable set in the environment is kept). In an output
dir of its own, with its own file of pairs, never mixed with the runs of the IAXOLab:

```bash
set -o pipefail
SETUP=LSC IAXO/analysis/DataChain.sh /storage/iaxo/iaxo-lsc/rawData2 lsc lsc/pairs.txt 16 \
    2>&1 | tee lsc_chain.log
SETUP=LSC IAXO/analysis/HighLevel.sh lsc lsc/pairs.txt 2>&1 | tee lsc_highlevel.log
```

A file already processed is not processed again when its options change (remove its `.done` marker).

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
restManager --c ../IAXO/analysis/datasets/DataSet.yaml --i "../R00001_ANA_fe55_calibration_IAXO.root" \
    --o Dataset_Fe55_MM.root
restManager --c ../IAXO/analysis/datasets/DataSet.yaml --i "../R00001_ANA_U238_chamberBodyVolume_IAXO.root" \
    --o Dataset_U238Body_MM.root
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

`simulations/SimulationChain.sh` runs this chain for one simulation, selected without the vetoes (the BDT
and the log odds of the Micromegas alone; the origin of the background is that of the simulation); for the
cosmic rays (`VETOES=1`) also with the signals of the vetoes, not used by the selections: the background
plots after the veto cut and the veto peaks of the events selected (`VetoWindowEvents`) show whether a veto
cut would reject them. `simulations/RunSimulations.sh` runs all the simulated backgrounds in parallel
(in a terminal that stays open: it lasts days): the 55Fe first, then the contaminations, the
environmental gammas, the muons and neutrons of CRY from their restG4 files, and the neutrons of HENSA and
the gammas of CRY simulated by restG4 before their chain (`HENSA_EVENTS`, 40000 by default: ~1750 h of the
IAXOLab; `GAMMAS_EVENTS`, 20000). The BDT is the one of the Micromegas alone trained with the data by
`HighLevel.sh`, its calibration the reference of the selection:

```bash
G4_DIR=simulations/g4 BDT=<data dir>/datasets/Dataset_TrainingSignal_Combined_BDTMM.root \
BDT_REFERENCE=<data dir>/datasets/Dataset_Calibration344_Combined_BDTMM.root \
    IAXO/simulations/RunSimulations.sh simulations-final 2>&1 | tee run_simulations.log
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
of their spectra (the title of the z axis, e.g. "Counts / s / cm2", through a horizontal surface as the
spectra of CRY); `simulations/cosmics/SetFluxUnits.C` converted the legacy files of HENSA (omnidirectional
fluxes read as horizontal: exposures 1.5 times too short before 2026-12-16). With vetoes (cosmic rays,
`Cosmics.yaml`, e.g. the muons of CRY), the Micromegas and the vetoes of the same restG4 file are processed
apart and combined, calibrated and selected by the BDT of the Micromegas alone as the simulations without
vetoes, and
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
restManager --c ../IAXO/analysis/datasets/DataSet.yaml --i "../R00001_ANA_cryShowers_muons_IAXO.root" \
    --o Dataset_MuonsCRY_MM.root
restManager --c ../IAXO/analysis/datasets/VetoDataSet.yaml --i "../R00001_VETO_cryShowers_muons_IAXO.root" \
    --o Dataset_MuonsCRY_Veto.root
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

The signals of the neutrons in the vetoes (the veto peaks before and after the trigger of the background,
[The veto cut](#the-veto-cut)): the cosmic neutrons measured by HENSA in the IAXOLab (`Cosmics.yaml`,
generator cosmic), through the same chain with the log odds of the simulated 55Fe (as the data), then
`VetoWindowEvents` (`VetoWindows.C`) lists the X-ray-like events (1-10 keV), also those rejected by the veto
cut (`false`), with all their veto peaks (in the window of the signals of the vetoes, -40 to 63 us: the
captures later than it are not seen, as in the data):

```bash
restG4 IAXO/simulations/Cosmics.yaml --set generator=cosmic \
    --set spectrum=hensa_cosmics_indoor_10gev_sincos2 -e 20000 -t 16 2>&1 | tee neutrons_g4.log
restManager --c IAXO/simulations/Geant4ToRaw.yaml --i Run00001_hensa_cosmics_indoor_10gev_sincos2_IAXO.root \
    2>&1 | tee neutrons_raw.log
restManager --c IAXO/analysis/RawToTracks.yaml \
    --i R00001_RAW_hensa_cosmics_indoor_10gev_sincos2_IAXO.root --set input=simulation \
    2>&1 | tee neutrons_ana.log
restManager --c IAXO/simulations/Geant4ToRawVetoes.yaml \
    --i Run00001_hensa_cosmics_indoor_10gev_sincos2_IAXO.root 2>&1 | tee neutrons_vetoraw.log
restManager --c IAXO/analysis/VetoAnalysis.yaml \
    --i R00001_VETORAW_hensa_cosmics_indoor_10gev_sincos2_IAXO.root --set input=simulation \
    2>&1 | tee neutrons_veto.log
cd datasets
restManager --c ../IAXO/analysis/datasets/DataSet.yaml \
    --i "../R00001_ANA_hensa_cosmics_indoor_10gev_sincos2_IAXO.root" --o Dataset_NeutronsHENSA_MM.root
restManager --c ../IAXO/analysis/datasets/VetoDataSet.yaml \
    --i "../R00001_VETO_hensa_cosmics_indoor_10gev_sincos2_IAXO.root" --o Dataset_NeutronsHENSA_Veto.root
restManager --c ../IAXO/analysis/datasets/Combine.yaml --i Dataset_NeutronsHENSA_MM.root \
    --set vetoDataSet=Dataset_NeutronsHENSA_Veto.root
restManager --c ../IAXO/analysis/datasets/Calibration.yaml --i Dataset_NeutronsHENSA_Combined.root \
    --set calibration=Dataset_Fe55_MM.root
restManager --c ../IAXO/analysis/datasets/LogOdds.yaml --i Dataset_NeutronsHENSA_Combined_Calibrated.root \
    --set reference=Dataset_Fe55_MM_Calibrated.root
restManager --c ../IAXO/analysis/datasets/LogOddsSelection.yaml \
    --i Dataset_NeutronsHENSA_Combined_LogOdds.root --set reference=Dataset_Fe55_MM_LogOdds.root
restRoot -l -b -q -e '.L ../IAXO/analysis/datasets/VetoWindows.C+' \
    -e 'VetoWindowEvents("Dataset_NeutronsHENSA_Combined_LogOddsSelected.root", -40, 63, -1, false)' \
    2>&1 | tee neutrons_vetowindows.log
```

The events without energy in the vetoes are not in the output of `Geant4ToRawVetoes.yaml`: in the combined
dataset they have no veto data (`vetoCombine_matched` 0), counted apart by `VetoWindowEvents`.

The neutrons of CRY (`Cosmics.yaml --set cryParticles=neutrons`, files `*_cryShowers_neutrons_*`, sample
NeutronsCRY, the same chain): 20000 events saved, an exposure of 1367 h (the flux of CRY at sea level,
without the building). Those of HENSA (sample NeutronsHENSA): 40000 events, 1748 h of the IAXOLab
(`SimulationChain.sh` with `TIME=1748`: the restG4 file of 2026-12-14 keeps the exposure of the spectrum
before `SetFluxUnits.C`). Both scaled to the 1012.6 h of background of the data (317/318, 333/334,
340/339+342, 344/346, 348/349, 350/351, 352/353, 354/355). The X-ray-like events (log odds, 1-10 keV) and
those passing the veto cut, and the data with it (simulations of 2026-12-26, with the quenching of the gas
and of the vetoes, the centred strips of rest-for-physics-toolkit 3.3.0 and the response retuned to the
run 344 on 2026-12-26, [Response](Response.md); data reprocessed with them):

| Region | CRY (in 1012.6 h) | CRY, veto cut | HENSA (in 1012.6 h) | HENSA, veto cut | Data, veto cut |
|---|---|---|---|---|---|
| Readout | 936 (693) | 266 (197) | 1889 (1094) | 583 (338) | 319 |
| r < 2 cm | 226 (167) | 68 (50) | 534 (309) | 162 (94) | 159 |

The centred strips and the retuned response change the simulated counts by a few percent (2026-12-18:
HENSA, veto cut, 565 in the readout and 163 in r < 2 cm, CRY 240 and 60; 2026-12-20, before the retune:
HENSA 566 and 160, CRY 258 and 64). The details below are of the simulations of 2026-12-18.

- The quenching: until 2026-12-18 `TRestGeant4QuenchingProcess` of rest-for-physics-toolkit did not quench
  the volumes inside the assembly of IAXO-D1, the gas (Lindhard) and the scintillators (Birks, 0.126
  mm/MeV). With it, more nuclear recoils of the gas fall in 1-10 keV (26 to 43 % more X-ray-like events),
  and the proton recoils give smaller veto peaks: a median of 3 to 4 veto peaks in the window of the trigger
  (12 before), 25 to 29 % of the X-ray-like events with one over 1400 ADC (52 % before). The veto cut
  rejects 68 to 74 % of them, against about 95 % without the quenching (97.6 % in the simulation of CRY of
  2026-12-06: 8 of 335 passing in the readout, none in r < 2 cm).
- The events passing the veto cut: half without veto peaks in the window of the trigger, the others with
  peaks of a median of 130 to 160 ADC and not in pairs (a neutron scattering on a proton of a single veto,
  its light quenched). They are spread over the readout (median r of 25 to 28 mm), and 83 to 87 % of them
  have two or more delayed peaks from 3 to 60 us. The delayed peaks decrease with a time constant of about
  40 us (thermalization and capture in the cadmium layers of the vetoes; the window of 63 us misses the
  later captures).
- No veto peak before -4 us: nothing correlated before the trigger, as in the data (the windows before it
  agree with the accidentals).
- **Disagreement with the data, to be understood before using these simulations in a background model:**
  - The neutrons of HENSA passing the veto cut would be more than the whole background in the readout (338
    for 319), and 94 of the 159 events in r < 2 cm.
  - The data are more central: half of their events in the readout are in r < 2 cm, against 28 % of those
    of HENSA and 26 % of those of CRY. Out of r < 2 cm the neutrons of HENSA alone exceed the data (244 for
    160).
  - Their delayed pairs within 0.5 us are not seen in the data. In the 633.5 h of the pairs 317/318 to
    344/346, from 10 to 30 us they would give 104 in the readout and 31 in r < 2 cm (those of CRY: 62 and
    14). The data have 19 in the readout for 12.0 accidentals, and r < 2 cm agrees with the accidentals
    ([The veto cut](#the-veto-cut)).
  - Either the simulated flux of neutrons reaching the Micromegas or the response of the vetoes to them is
    too large.
- Monte Carlo truth of the 240 neutrons of CRY passing the veto cut (1-10 keV, readout; restG4 file joined
  by eventID; the visible energy with the Birks quenching of the chain, which reproduces its
  `g4Ana_vetoes_Energy`; about 0.19 to 0.29 ADC per keVee along the scintillators, so 20 ADC is 70 to 110
  keVee and 1400 ADC 5 to 7 MeVee):
  - 167 (70 %) cannot be rejected by the veto cut: no two read vetoes over ~150 keVee within 0.5 us at the
    trigger, none over ~5 MeVee. 67 of them leave less than 150 keVee in the read vetoes, and 100 a single
    veto, 64 with 0.15 to 1 MeVee and 36 with 1 to 5 MeVee. In 27 of them, more than 150 keVee went to the
    vetoes without readout (the eight not mounted, which stay in the geometry, and V32).
  - The neutron reaching the gas was made in the lead in 82 of them, in the copper box in 21, in the chamber
    in 25. In 35 it is the primary itself. 96 of them have 0.1 to 1 MeV (evaporation neutrons), and 161 of
    the 167 come from a primary over 10 MeV (95 of 0.1 to 1 GeV): a neutron of high energy crosses the
    vetoes without a signal and breaks a nucleus of the lead, whose neutrons reach the Micromegas. A veto cut
    cannot see them; a moderator between the lead and the chamber would.
  - 38 (16 %) have a prompt signal in a read veto that the veto cut would reject, lost by the peak finder
    (`vetoPeaks` of `VetoAnalysis.yaml`: one peak per pulse, `distance: 5 us`, against the secondary peaks
    of the muon pulses). A later pulse in the same veto, within 5 us (the gammas of a capture, a late
    recoil), wins: e.g. the event 134485093, 1.43 MeVee of recoil protons in Top L1 N3 at -0.1 us and a
    gamma at 4.0 us, a single peak at 5.2 us.
  - 35 (15 %) would be rejected by the rough thresholds above but have no later peak: the attenuation along
    the scintillator or the threshold of 20 ADC.
- Other veto cuts, on the neutrons of HENSA passing the veto cut in r < 2 cm (163) and on the events of the
  calibration 344 (the fraction passing, 0.959 with the veto cut, lost by the accidentals):

  | Veto cut | HENSA passing | Calibration 344 passing |
  |---|---|---|
  | A peak over 300 ADC instead of 1400 | 151 | 0.890 |
  | Any peak at the trigger | 89 | 0.770 |
  | Also a pair within 0.5 us from 3 to 30 us | 52 | 0.864 |
  | Also a pair within 0.5 us from 3 to 60 us | 41 | 0.770 |
  | Also any peak from 3 to 30 us | 36 | 0.187 |

  The pair from 3 to 30 us is the neutron cut (`cuts.yaml: neutrons`, column `vetoCoincidentDelayed` of
  `VetoDataSet.yaml`), applied with the veto cut in the third row of `BackgroundPlots.yaml` (1-10 keV) and
  in its spectra. It is a check, not the default: as long as the data show no excess of delayed pairs, it
  only loses X-rays (10 %). The datasets made before 2026-12-18 have no `vetoCoincidentDelayed`: their
  veto datasets and the following ones are made again (`STEP=datasets` of `DataChain.sh` and
  `SimulationChain.sh`).

The 39Ar of the gas (samples Ar39 and Ar39NotAbove, 2026-12-21): the beta decay (Q = 565 keV) of the
39Ar of the atmospheric argon, 0.955 +- 0.008 Bq/kg of argon (measured at the LSC; 1.01 +- 0.08 Bq/kg the
classical value; made by the cosmic rays in the atmosphere, the activation of the gas at the surface adds
about 1 %), in the whole gas of the chamber as the legacy background model (234.9 cm3; 2.2766 kg/m3, a mass
fraction of argon of 0.9711). With the gas split, the prism above the readout the active volume
(`Geant4ToRaw.yaml`), in two samples added as rates: the gas above the readout (`gasVolumeAboveReadout`,
107.3 cm3, 0.227 mBq, 100000 decays, an exposure of 4.41e8 s) and the rest of the gas
(`gasVolumeNotAboveReadout`, 127.6 cm3, 0.269 mBq; only the decays with energy in the prism are saved,
100033 of 331542, an exposure of 1.23e9 s: all the decays over the activity), through `SimulationChain.sh`
without vetoes (with `BDT` and `BDT_REFERENCE` for the BDT):

```bash
restG4 IAXO/simulations/Contamination.yaml --set isotope=Ar39 --set volume=gasVolumeAboveReadout \
    --set activity="0.227 mBq" -e 100000 -t 32 -o Run00001_Ar39_gasVolumeAboveReadout_IAXO.root \
    2>&1 | tee ar39_g4.log
IAXO/simulations/SimulationChain.sh simulations Ar39 Run00001_Ar39_gasVolumeAboveReadout_IAXO.root \
    2>&1 | tee chain_ar39.log
restG4 IAXO/simulations/Contamination.yaml --set isotope=Ar39 --set volume=gasVolumeNotAboveReadout \
    --set activity="0.269 mBq" -e 100000 -t 32 -o Run00001_Ar39_gasVolumeNotAboveReadout_IAXO.root \
    2>&1 | tee ar39notabove_g4.log
IAXO/simulations/SimulationChain.sh simulations Ar39NotAbove \
    Run00001_Ar39_gasVolumeNotAboveReadout_IAXO.root 2>&1 | tee chain_ar39notabove.log
```

Most of the events in 1 to 10 keV are tracks of the electrons crossing the gas (in the gas above the
readout, half of the decays: 48167 of the 90542 events of the dataset); the selections keep 3.7 % (log odds)
and 4.3 % (BDT) of them, 1.8 % of the decays: the fraction of the beta spectrum of 39Ar between 1 and 10 keV
(with the shape of a unique first forbidden decay), electrons stopped in the gas, like X-rays, which no
selection rejects. Their spectrum rises up to 4 keV and is flat above. Those of the rest of the gas are
tracks cut by the edge of the prism: all at r > 25 mm, 22 % more events in the readout, none in r < 2 cm.
In 1-10 keV, scaled to the 1012.6 h of the data (the gas above the readout + the rest of the gas; the
restG4 files were made at 0.240 and 0.285 mBq, the classical 1.01 Bq/kg, and are scaled to the activities
above; the response retuned on 2026-12-26):

| Region | 39Ar, log odds | 39Ar, BDT | 39Ar, not selected | Data, log odds and veto cut |
|---|---|---|---|---|
| Readout | 14.8 + 3.3 = 18.0 | 17.2 + 3.4 = 20.5 | 524 | 319 |
| r < 2 cm | 3.4 + 0.01 = 3.4 | 4.3 + 0.02 = 4.3 | 130 | 159 |
| r < 1 cm | 0.87 + 0.003 = 0.87 | 1.10 + 0.003 = 1.10 | 30 | 55 |

About 1e-8 c/keV/cm2/s in r < 2 cm (8.3e-9 with the log odds, 1.0e-8 with the BDT; 1.5e-8 and 1.7e-8 in the
readout), 2 to 3 % of the background of the data in r < 2 cm (6 % in the readout): the 39Ar of atmospheric
argon is not one of its main components (out of r < 2 cm the data have 11 times as many events: 160 for
14.6). Without a topological selection it would be: 524 events in the readout, more than the data.

The contamination of the window of the cathode (samples Pb210Window and Po218Window, 2026-12-21), the
hypothesis of the central excess of the data (in r < 2 cm, 73 +- 14 events of 1-10 keV over the density out
of it, log odds and veto cut): the aluminium of the aluminised mylar window (`cathodeWindowAluminiumVolume`,
40 nm on the gas side, r < 15 mm, 7.07 cm2, all of it above the readout), at a reference activity of 1 mBq
(the rates scale with it), 200000 events with energy in the gas each:

- Pb210Window: 210Pb with 210Bi and 210Po in equilibrium (96967 decays, an exposure of 9.70e7 s);
- Po218Window: the 222Rn progeny collected by the cathode, from 218Po to 210Pb (`stopIsotope`: 214Pb,
  214Bi, 214Po; 79448 decays, an exposure of 7.94e7 s).

```bash
restG4 IAXO/simulations/Contamination.yaml --set isotope=Pb210 --set volume=cathodeWindowAluminiumVolume \
    --set activity="1 mBq" -e 200000 -t 32 -o Run00001_Pb210_cathodeWindowAluminiumVolume_IAXO.root \
    2>&1 | tee g4_pb210_window.log
IAXO/simulations/SimulationChain.sh simulations Pb210Window \
    Run00001_Pb210_cathodeWindowAluminiumVolume_IAXO.root 2>&1 | tee chain_pb210window.log
restG4 IAXO/simulations/Contamination.yaml --set isotope=Po218 --set volume=cathodeWindowAluminiumVolume \
    --set stopIsotope=Pb210 --set activity="1 mBq" -e 200000 -t 32 \
    -o Run00001_Po218_cathodeWindowAluminiumVolume_IAXO.root 2>&1 | tee g4_po218_window.log
IAXO/simulations/SimulationChain.sh simulations Po218Window \
    Run00001_Po218_cathodeWindowAluminiumVolume_IAXO.root 2>&1 | tee chain_po218window.log
```

In 1-10 keV, per mBq, scaled to the 1012.6 h of the data, in regions of the main track within 25 mm (no edge
effects; almost all the events within 15 mm of the window; the response retuned on 2026-12-26, which
selects 3 to 9 % more of them with the log odds than before, 179.4, 223.9 and 404.7 for 210Pb):

| Region | 210Pb, log odds | 210Pb, BDT | Rn progeny, log odds | Rn progeny, BDT | Data (log odds, veto cut) |
|---|---|---|---|---|---|
| r < 10 mm (3.14 cm2) | 196.8 | 188.8 | 36.9 | 35.5 | 55 (17.5 +- 2.4 per cm2) |
| 10-25 mm (16.49 cm2) | 238.7 | 224.5 | 41.3 | 37.9 | 159 (9.64 +- 0.76 per cm2) |
| Readout (36 cm2) | 436.9 | 415.2 | 78.6 | 73.8 | 319 |

The activity of the window from its alphas: the LowGain runs of the IAXOLab 237, 238, 239 and 271 (330.9 h,
2026-09-24 to 2026-10-16; `analysis/lowgain/LowGainChain.sh` with `recoDriftVelocity=23mm/us`, the noisy
events cut by the X/Y energy balance of the main track) against the alphas of the simulations from the
Geant4 truth, and the background in the regions against the data
(`analysis/lowgain/WindowContamination.C`, on titan with the datasets of the LowGain runs copied to
`lowgain/` and the background datasets selected by the log odds, `datasets/All` of `DataChain.sh`, to
`background/`; the regions as radii in mm):

```bash
restRoot -l -b -q -e '.x IAXO/analysis/lowgain/WindowContamination.C+("lowgain", "237 238 239 271",
    "simulations-retuned", "background", "0 10 25")' 2>&1 | tee window_contamination.log
```

- The alphas: the downward alphas with the origin in the window (r < 15 mm) and out of it (15-25 mm, the
  Teflon and copper of the cathode), the excess of the window over the density out of it. Over 1 MeV (in
  the data 160000 ADC: the alphas of 210Po from the window, 4.8 MeV in the gas, at about 800000 ADC) and
  with a length in the readout plane (Lxy, independent of the drift velocity) of at least 5 mm. The data:
  129 in the window, 24 out of it, an excess of 0.349 +- 0.035 alphas per hour. The simulations emit into
  the gas 1.79 alphas per hour and mBq (210Pb: 210Po, 5.3 MeV, half of the decays) and 3.56 (222Rn
  progeny: 218Po, 6.0 MeV, and 214Po, 7.7 MeV); with the cuts 1.76 and 3.51 in the window.
- Excluded: the short tracks of the data below 1 MeV (about 0.7 MeV, Lxy < 5 mm, the false Z extent of the
  pulses, about 11 mm), 2.5 times denser in the window than out of it: not alphas of these simulations (the
  bulged mylar or tracks badly reconstructed). Over 1 MeV the tracks with Lxy < 5 mm have no excess.
- The composition: a Poisson likelihood fit of the Lxy of the alphas in the window and out of it (a free
  background per bin): the alphas of 210Po stop in the gas (Lxy up to about 30 mm), those of 214Po cross the
  drift (up to about 45 mm).
- The cathode out of the window (not simulated), as 210Pb on its surface: the 24 alphas out of the window
  (0.0058 per hour and cm2, those of the gas included) times the background per alpha of the window (0.245
  events of 1-10 keV per alpha of 210Pb, log odds), in 15-25 mm (the electrons drift straight to the
  readout).

The activities, the background of the window predicted in 1012.6 h (log odds) and the rest of the data per
cm2 (data - window - cathode), in the regions (mm; the response retuned on 2026-12-26, the alphas unchanged):

| Fit | 210Pb (mBq) | Rn (mBq) | -2 Delta ln L | Window, < 10 | Window, 10-25 | Rest, < 10 | Rest, 10-25 |
|---|---|---|---|---|---|---|---|
| Both | 0.123 +- 0.026 | 0.032 +- 0.012 | 0 | 25.4 +- 4.8 | 30.7 +- 5.8 | 9.42 +- 2.8 | 6.69 +- 0.87 |
| Only 210Pb | 0.173 +- 0.019 | - | 7.9 | 34 +- 3.8 | 41.3 +- 4.6 | 6.67 +- 2.7 | 6.05 +- 0.84 |
| Only 222Rn progeny | - | 0.088 +- 0.010 | 21.1 | 3.3 +- 0.4 | 3.6 +- 0.4 | 16.5 +- 2.4 | 8.33 +- 0.80 |
| No window | | | | | | 17.5 +- 2.4 | 8.55 +- 0.80 |

The cathode out of the window gives 18.0 +- 3.7 events in 10-25 mm. The activity of 210Pb alone that leaves
the rest flat (the same density in both regions, from the background alone): 0.186 +- 0.052 mBq, with a
rest of 5.9 +- 1.3 per cm2, as that of the alphas (0.173 +- 0.019); the radon progeny would need 0.97 +-
0.27 mBq, 11 times that of its alphas.

The radon progeny alone is excluded, by the alphas and by the background. With the window of the alphas the
rest is flat (0.9 sigma with both, 0.2 sigma with 210Pb alone): the window explains the central excess of the
background, almost all of it from 210Pb (constant, 22 years; the radon progeny follows the radon of the gas,
and the background is of another period). The cathode (window and the rest of it) gives about a third of the
background within 25 mm (74 to 93 of 214 events); the flat rest, about 6 to 7 per cm2 (56 to 65 %, 39Ar
included: about 3 %), is not identified. Not included: the efficiency of the reconstruction of the alphas (the
cut of the noise, the direction), so the activities and the background predicted from them are lower limits,
and a bulk contamination of the Teflon and copper (its betas reach the gas, not its alphas). The Lxy of the
data is about 5 mm shorter than the truth (the start of the track, of a low ionization, below the threshold of
the hits): the preference for the mixture (7.9) comes from the tail of 30-50 mm and depends on it, not the
limit of 210Pb alone. The data have a peak at 8 keV (copper fluorescence; 7.5-8.5 keV: 18 events in r < 10 mm,
38 in 10-25 mm, 70 in the readout), denser in the centre, that the simulations of the window do not give
(about 3 in r < 10 mm; the fluorescence is simulated, the de-excitation ignores the cuts); the environmental
gammas give 30 to 40 % of it (below).

The contaminations and the environmental gammas (2026-12-26: restG4 of rest-for-physics-toolkit 3.4.1 with
Geant4 11.5, the step limit of every charged particle, the response retuned): the U238 of the chamber body
at 1 mBq (803895 decays), the K40 of the pipe at 2 mBq (4.2e7 decays) and the gammas of the laboratory at
Position3 (`Environmental.yaml --set spectrum=Position3 --set flux=2.99`, 4e8 gammas, an exposure of 1.70e7
s). In 1-10 keV, scaled to the 1012.6 h of the data:

| Region | U238 body, log odds | U238 body, BDT | K40 pipe, log odds | Gammas, log odds | Gammas, BDT | Data, log odds and veto cut |
|---|---|---|---|---|---|---|
| r < 1 cm | 0.009 | 0.009 | 0.0002 | 9.8 | 11.6 | 55 |
| r < 2 cm | 0.03 | 0.03 | 0.0007 | 29.8 | 34.9 | 159 |
| Readout | 0.12 | 0.14 | 0.002 | 103 | 115 | 319 |

The environmental gammas are a third of the background of the data in the readout and a fifth in r < 2 cm:
7.2e-8 c/keV/cm2/s in r < 2 cm with the log odds, 8.5e-8 with the BDT (8.8e-8 and 9.7e-8 in the readout; the
data 3.9e-7 and 2.7e-7), almost flat (3.1 per cm2 in r < 10 mm, 2.3 in 10-25 mm): a third to a half of the
flat rest of the cathode above (6 to 7 per cm2). They come through the opening of the shielding: the shaft of
the lead (200 x 200 mm) and the copper box are open towards the pipe (+z), as in the IAXOLab, and 99 % of the
events saved enter the cube of 160 mm through that face, falling almost straight on the chamber with the
energies of the lines of the laboratory (40K, 208Tl...). In the events selected (log odds, 1-10 keV; readout /
r < 2 cm) the energy in the gas is: the fluorescence of copper (8.0 and 8.9 keV) absorbed in the gas, 38 % /
57 % (from the copper disk of the cathode, the copper of the readout, the backplate and the pipe); a Compton
electron made in the gas, 34 % / 35 % (gammas of 0.1-1 MeV, irreducible by a topological selection); an
electron entering from the walls (Teflon, copper), 24 % / 1 % (at the edge of the readout); primary electrons
through the window of the cathode, 1.4 % / 5 %. In 7.5-8.5 keV they give 4.9 in r < 10 mm, 12 in 10-25 mm and
28 in the readout (the data 18, 38 and 70, also denser in the centre): 30 to 40 % of the copper peak of the
data. The centre is the least certain: 20 of the 46 events in r < 10 mm are a single X-ray of 8 keV of the
pipe crossing the window, replayed by the biasing. In the region of interest of 1-7 keV (log odds; the BDT
gives the same): 3.3e-8 c/keV/cm2/s in r < 2 cm (9.2 events, 15 % of the 63 of the data), 3.7e-8 in r < 1 cm
(11 %) and 5.9e-8 in the readout (47 events, 28 % of 169). There the copper fluorescence is only 6 % (its
escape peak at 5 keV; the 8 keV peak is out of it): the Compton electrons in the gas are 46 % in the readout
and 72 % in r < 2 cm, the electrons of the walls 42 % (at the edge). Changing the copper would only reduce the
8 keV peak; the Compton electrons need fewer gammas on the chamber. They enter the cube of 160 mm through the
gap between the pipe and the shaft (r > 54 mm from the axis, 47 % of the events of 1-7 keV), the wall and the
flange of the pipe (31 %) and its bore, open towards the magnet (19 %; 18 of the 43 events in r < 2 cm). Their
uncertainty is at least 12 %: the biasing replays each gamma reaching a cube, and of the 29038 events saved
those sharing the energy of their primary in the last stage (the same gamma, not interacting between the
cubes) give about 73 independent histories. With 2e7 gammas (about 10 histories, a single gamma of 2.1 MeV
gave 296 of 1000 events) three simulations gave 0.6 to 1.4e-3 events in the gas per second
(rest-for-physics-toolkit 3.0.0 to 3.4.1, Geant4 11.0.3 and 11.5), against 1.7e-3 with 4e8: a small simulation
misses the rare gammas of many events and underestimates the background. The contaminations of the chamber
body and the pipe are negligible at these activities. The muons of CRY (1948 s): 5 X-ray-like events in the
readout, all rejected by the veto cut (too short a simulation to bound what passes it).

Not simulated: the building over the laboratory for CRY (the spectrum of HENSA, measured in the IAXOLab,
includes it), and the accidental peaks of the vetoes, their gains and inefficiencies.

## Not migrated

Not migrated from the legacy analysis: the energy calibration of the veto bases
(`channelIDToADCtoEnergyFactor`), the macros of cuts of iaxo-analysis (`optimizeCuts*`, `cutsCombined*`,
`neutronCuts2.C`: the dataset chain replaces them) and the analysis of CAST.
