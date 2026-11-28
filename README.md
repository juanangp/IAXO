# IAXO

Simulation and analysis of IAXO-D1, the Micromegas detector of BabyIAXO in the IAXOLab, with
[rest-for-physics-toolkit](https://github.com/rest-for-physics-toolkit/rest-framework), the new version of
REST-for-Physics. It replaces [iaxo/iaxo](https://github.com/iaxo/iaxo) and its submodules (iaxo-geometry,
iaxo-simulations, iaxo-analysis, iaxo-readouts; legacy REST-for-Physics), with the layout of AlphaCAMM and
without submodules: `geometry/`, `simulations/` and `analysis/`. The Micromegas readout is in
rest-common-readouts.

| File | Content |
|---|---|
| `geometry/setup.gdml` | The setup: chamber, pipe, electronics, shielding and vetoes, with its variants (see Geometry). |
| `geometry/dimensions.xml` | Dimensions of every part and of the world. |
| `geometry/chamber.gdml` | Chamber: copper body, teflon wall, gas, readout and cathode with its window. |
| `geometry/pipe.gdml` | Copper pipe to the telescope, open or closed by a cap. |
| `geometry/electronics.gdml` | Front-end cards and flat cables. |
| `geometry/shielding.gdml` | Lead shielding with its copper box, as a block or in 1 cm layers. |
| `geometry/vetoes.gdml` | Veto system: six sides of three layers of scintillators. |
| `simulations/Contamination.yaml` | restG4: radioactive decays in a volume of the setup (materials, radon). |
| `simulations/Cosmics.yaml` | restG4: cosmic rays, the showers of CRY (called by restG4) or the neutrons of HENSA (`simulations/cosmics/`). |
| `simulations/CosmicRates.C` | Rate of the events of the cosmic simulations per second simulated. |
| `simulations/cosmics/SetFluxUnits.C` | Units of the content of the spectra of HENSA (title of their z axis), for their exposure. |
| `simulations/Environmental.yaml` | restG4: environmental gammas, neutrons and electrons from a sphere. |
| `simulations/Calibration.yaml` | restG4: X-rays from the pipe (55Fe, `simulations/calibration/Fe55.root`, or flat). |
| `simulations/physics.yaml` | Physics lists of the simulations. |
| `simulations/Geant4ToRaw.yaml` | Response of the Micromegas: from the Geant4 events to raw signals, as the data. |
| `simulations/Geant4ToRawVetoes.yaml` | Response of the vetoes: raw signals of the vetoes. |
| `analysis/RawToTracks.yaml` | Micromegas: raw signals (data of FEMDAQ, feminos-daq, MultiFEMINOS or simulation) to tracks and their analysis. |
| `analysis/VetoAnalysis.yaml` | Vetoes: amplitude and time of each veto signal. |
| `analysis/VetoAccidentals.yaml` | Vetoes: accidental coincidences, the fraction of events with veto peaks at the trigger and in a control window. |
| `analysis/readouts/` | Readout of the vetoes (`Vetoes.yaml`, from the geometry) and its DAQ channels (`vetoes.dec`). |
| `analysis/datasets/` | Datasets of the Micromegas and of the vetoes, their combination, energy calibration (and gain map, for special runs), log odds, BDT, signal selection and background plots. |
| `analysis/datasets/CompareSimData.C` | Comparison of a simulated dataset with one of data (spectrum, observables of the log odds, efficiency of a selection). |

The materials are those of
[rest-common-materials](https://github.com/rest-for-physics-toolkit/rest-common-materials) v1.0 and the
Micromegas readout (`IAXO.root`, readout `IAXO_D1_Readout`: 120 + 120 strips, 0.5 mm pitch, rotated 45
degrees) that of [rest-common-readouts](https://github.com/rest-for-physics-toolkit/rest-common-readouts)
v1.0, read by URL (downloaded once and cached in `$REST_HOME/.rest/download`).

## Geometry

The origin is the centre of the drift volume (30 mm): the readout plane at z = -15 mm, the cathode at
z = +15 mm and the pipe towards +z, the axis of the telescope; +y is up. The gas above the 60 x 60 mm
readout, `gasVolumeAboveReadout`, is the active volume of the simulations; the rest of the gas is
`gasVolumeNotAboveReadout`.

`setup.gdml` places one of several versions of some parts, chosen by parameters of the restG4
configuration (each simulation file has them in its `parameters`, with its defaults; `--set name=value` in
the command line):

| Parameter | Values |
|---|---|
| `gas` | `Argon2%Isobutane1.4bar`, or another gas of rest-common-materials, e.g. `Argon1%Isobutane1.4bar`, `XenonNeon2.3%Isobutane1.05bar` |
| `chamberAssembly` | `Chamber` (the gas split above the readout), `ChamberGasNotSplit` (the gas as one volume, `gasVolume`, e.g. to generate decays in the whole gas) |
| `pipeAssembly` | `DetectorPipe` (open towards the telescope), `DetectorPipeClosed` (a copper cap after the telescope flange) |
| `electronicsAssembly` | `ElectronicsBox`, `None` |
| `shieldingAssembly` | `Shielding` (the lead as a block, volume `shieldingVolume`), `ShieldingLayers` (the lead in 20 layers of 1 cm, `shieldingVolumeLayer1` the innermost, to find where the background comes from), `ShieldingLayersNoCopperBox`, `None` |
| `vetoAssembly` | `VetoSystem`, `None` |

`None` is a cube of air of 1 mm: the part is not in the setup. The constants of `dimensions.xml` (and of
the other files) can be changed the same way when they are in the `parameters`, e.g. the world
(`worldSizeX`, `worldSizeY`, `worldSizeZ`), enlarged by `Environmental.yaml`.

They are the dimensions of the IAXO-D1 files of iaxo-geometry (written by its generator, now removed): the
setup and its variants have the same volumes, materials and positions as `Default.gdml`,
`DefaultClosedPipe.gdml`, `ShieldingLayers.gdml`, `ShieldingLayersNoCopperBox.gdml`, `NoVetoes.gdml`,
`NoVetoesGasNotSplit.gdml`, `ChamberAndPipe.gdml` and `DefaultXenon.gdml` (checked volume by volume).
BabyIAXO and IAXO-D1 were two sets of files of the same detector: IAXO-D1, the setup as built, is the one
kept. The legacy files of the variants are these parameters:

| Legacy GDML | Parameters |
|---|---|
| `Default.gdml` | (none) |
| `DefaultClosedPipe.gdml` | `pipeAssembly=DetectorPipeClosed` |
| `DefaultXenon.gdml` | `gas=XenonNeon2.3%Isobutane1.05bar` |
| `NoVetoes.gdml` | `vetoAssembly=None` |
| `NoVetoesGasNotSplit.gdml` | `vetoAssembly=None chamberAssembly=ChamberGasNotSplit` |
| `ShieldingLayers.gdml` | `shieldingAssembly=ShieldingLayers vetoAssembly=None` |
| `ChamberAndPipe.gdml` | `shieldingAssembly=None vetoAssembly=None` |
| BabyIAXO `ChamberAndPipeArgon1pct.gdml` | `shieldingAssembly=None vetoAssembly=None gas=Argon1%Isobutane1.4bar` |

Each electronics card and flat cable is its own volume (`electronicsCard<n>Volume`, `flatCable<n>Volume`,
n = 1 to 4), so that its contamination can be simulated. The vetoes (BC408, `scintillatorVolume-1500mm` and
`scintillatorVolume-800mm`) have cadmium neutron capture layers (`captureLayerVolume-*`) and a light guide
at one end (`scintillatorLightGuideVolume-*`; the PMT is not in the geometry). Their physical volumes are
named `vetoSystem<Side>/vetoLayer<Side><layer>/veto<n>/scintillator`, with the side (Top, Bottom, Right,
Left, Back, Front), the layer (1 to 3, from the shielding outwards) and the position in the layer (n) of
the channels of the vetoes in the data.

To see the geometry (with its entities and parameters resolved, as restG4 reads it), in `restRoot`:

```cpp
#include "TRestGDMLParser.h"
TRestGDMLParser::Import("IAXO/geometry/setup.gdml")->GetTopVolume()->Draw("ogl");
```

## Simulations

Four restG4 configurations, one per kind of source, with parameters (`--set name=value`) instead of a file
per case. The comments at the top of each file list their values. `-e` is the number of events stored
(with energy in the sensitive volumes), `-n` the number of events simulated. The outputs are written in
the launch directory, e.g. the parent of the repository:

```bash
restG4 IAXO/simulations/Contamination.yaml --set isotope=K40 --set volume=detectorPipeVolume -e 20000 \
    2>&1 | tee sim.log                                       # Run00001_K40_detectorPipeVolume_IAXO.root
```

For many jobs (e.g. every isotope in every volume of the background model) in HTCondor or Slurm,
`restSubmit` of rest-for-physics-toolkit.

| Legacy simulation (montecarlo/background) | Command (`restG4 IAXO/simulations/...`) |
|---|---|
| `contamination/copper` (`REST_ISOTOPE`, `REST_VOLUME`) | `Contamination.yaml --set isotope=U238 --set volume=chamberBodyVolume` (volumes: `chamberBackplateVolume`, `chamberBodyVolume`, `copperReadoutVolume`, `cathodeCopperDiskFinal`, `detectorPipeVolume`, `copperBoxVolume`) |
| `contamination/kapton`, `mylar`, `teflon` | `Contamination.yaml --set volume=kaptonReadoutVolume` (`cathodeWindowMylarVolume`, `chamberTeflonWallVolume`, `cathodeTeflonDiskVolume`) |
| `contamination/electronics` | `Contamination.yaml --set volume=electronicsCard1Volume` (cards 1 to 4; the detailed electronics of the legacy file is not in the geometry) |
| `contamination/gas` | `Contamination.yaml --set isotope=Ar39 --set volume=gasVolume --set chamberAssembly=ChamberGasNotSplit` |
| `contamination/shielding/Pb210` | `Contamination.yaml --set isotope=Pb210 --set volume=shieldingVolumeLayer1 --set shieldingAssembly=ShieldingLayers` |
| `contamination/shielding/U238_neutrons` | `Contamination.yaml --set isotope=fissionNeutronsU238 --set volume=shieldingVolume --set pipeAssembly=DetectorPipeClosed --set vetoAssembly=VetoSystem` |
| `radon/gas_simulation` | `Contamination.yaml --set isotope=Rn222 --set fullChain=false --set volume=gasVolume --set chamberAssembly=ChamberGasNotSplit` |
| `radon/cathode_Po218_simulation` | `Contamination.yaml --set isotope=Po218 --set stopIsotope=Pb210 --set volume=cathodeWindowAluminiumVolume --set chamberAssembly=ChamberGasNotSplit` |
| `radon/cathode_Pb210_simulation` | `Contamination.yaml --set isotope=Pb210 --set volume=cathodeWindowAluminiumVolume --set chamberAssembly=ChamberGasNotSplit` |
| `radon/vessel_Pb210_simulation` | `Contamination.yaml --set isotope=Pb210 --set volume=chamberWallSurface --set chamberAssembly=ChamberGasNotSplit` |
| `cosmics/cry/<particles>` | `Cosmics.yaml` (the showers of CRY, all their particles), `--set cryParticles=muons` for one kind (`neutrons`, `protons`, `gammas`, `electrons`, `pions`, `kaons`) |
| `cosmics/cry/muons/simulation_no_tpc` | `Cosmics.yaml --set cryParticles=muons --set sensitive=vetoes` |
| `cosmics/hensa/neutrons/simulation_<place>_<range>` | `Cosmics.yaml --set generator=cosmic --set spectrum=hensa_cosmics_<place>_<range>_sincos2` |
| `cosmics/hensa/neutrons/simulation_cryangle_<place>_<range>` | `Cosmics.yaml --set generator=cosmic --set spectrum=hensa_cosmics_<place>_<range>_cryangle` |
| `environmental/sphere/gammas`, `neutrons` | `Environmental.yaml --set particle=gamma` (`neutron`); `_vetoes`: `--set sensitive=all` |
| `environmental/sphere/electrons` | `Environmental.yaml --set particle=electron --set shieldingAssembly=None --set vetoAssembly=None --set pipeAssembly=DetectorPipe` |
| `xray-cuts/simulation_calibration_fe55`, `simulation_uniform` | `Calibration.yaml --set source=fe55` (`uniform`); Ar 1%: `--set gas=Argon1%Isobutane1.4bar` |

The legacy files are the reference of the parameters: geometry, active volumes (the gas above the
readout with steps of 50 um, the lead with 5 mm), physics lists (`physics.yaml`: G4NeutronTrackingCut
only in the simulations without neutrons) and sources. Differences:

- A volume source is a single volume: the decays in the whole gas need `chamberAssembly=ChamberGasNotSplit`.
- The legacy vessel Pb210 had the radius and the length of the cylinder swapped (30 and 51 mm, partly
  outside the chamber): here the inner surface of the teflon wall (radius 50 mm, length 30 mm).
- The environmental spheres of 5 m were outside the world of the legacy geometry: `Environmental.yaml`
  enlarges the world to 10.2 m.
- The environmental gammas are simulated with volume biasing (restG4 `biasingVolumes`: five nested virtual
  cubes through the lead around the chamber, total factor 1e5, `-n` instead of `-e`): without it none of
  5e7 gammas reaches the gas. The output events have the weight 1e-5 (the dataset chain counts events: the
  rates are scaled by hand).
- CRY is called by restG4 (built with CRY) during the simulation (`Cosmics.yaml`, generator cry): all the
  particles of a shower in an event, only those crossing the world simulated; its exposure is the time
  simulated by CRY. The spectra of CRY of the legacy (`cosmics/cry.root`, one particle per event) are not
  used. `simulations/CosmicRates.C` gives the rate of the events of each simulation per second of its
  exposure, the real time it represents.

Not migrated: the cosmic rays from formulas (`cosmics/gammas`, `muons`, `neutrons`: the formulas Cosmic and
SinCos2 are not in rest-for-physics-toolkit; CRY and the spectra of HENSA replace them), the geantino checks
of HENSA, the gammas of the telescope (`contamination/telescope`, BabyIAXO telescope pipe not kept), the
walls of concrete (`environmental/walls`, their input spectra `<isotope>_CONCRETE_1000mm.root` are not in
the repository), the studies of a scintillator alone (`environmental/sphere/scintillator`, own geometry),
`liquidO` (IAXO-LiquidO geometry) and `montecarlo/detector` (generic response of a gas cell, restG4
example 14) and `signal` (axion signal, axionlib).

## Detector response and analysis

The simulations go through the response of the detector to raw signals, then through the same analysis as
the data. The Micromegas and the vetoes are processed in separate runs from the same files (restG4 output,
or the data with both), and their datasets are combined by event:

```bash
restManager --c IAXO/simulations/Geant4ToRaw.yaml --i Run00001_cryShowers_all_IAXO.root \
    2>&1 | tee raw.log                                       # R00001_RAW_cryShowers_all_IAXO.root
restManager --c IAXO/analysis/RawToTracks.yaml --i R00001_RAW_cryShowers_all_IAXO.root \
    --set input=simulation 2>&1 | tee ana.log                # R00001_ANA_cryShowers_all_IAXO.root
restManager --c IAXO/simulations/Geant4ToRawVetoes.yaml --i Run00001_cryShowers_all_IAXO.root \
    --set vetoReadout=IAXO/analysis/readouts/IAXO_Vetoes.root 2>&1 | tee vetoraw.log
restManager --c IAXO/analysis/VetoAnalysis.yaml --i R00001_VETORAW_cryShowers_all_IAXO.root \
    --set input=simulation 2>&1 | tee veto.log               # R00001_VETO_cryShowers_all_IAXO.root
```

Data: `RawToTracks.yaml` with `--set input=femdaq` (the old FEMDAQ, e.g. the runs 228 and 229 with
`--set sampling=20ns`), `feminos` (feminos-daq) or `aqs` (MultiFEMINOS); `VetoAnalysis.yaml` with the same
inputs (FEMDAQ files with the vetoes from the run 346: FEM 0 the strips at 40 ns, `sca wckdiv 0x4`, FEM 1
the vetoes at 200 ns, `0x14`). The conditions of the response and of the reconstruction are parameters
with the values of the legacy background model (Ar + 2% iC4H10 at 1.4 bar, drift field 131.67 V/cm,
sampling 40 ns for the Micromegas and 200 ns for the vetoes): `--set medium=Ar99_iC4H10_1
--set driftField=155V/cm` for the gas with 1% of isobutane.

Tuned parameters of the Micromegas response (`simulations/Geant4ToRaw.yaml`), with the simulated 55Fe
calibration (`Calibration.yaml`) against the 300 events of the run 229 of the pipeline tests of
rest-for-physics-toolkit (a first tuning, to be done again with the whole run):

| Parameter | Value | Tuned with (simulation / data) |
|---|---|---|
| `gain` | 1050 ADC/keV | 55Fe peak of `trackAnalysis_MaxTrackEnergy` (5893 / 5786), largest pulse (827 / 825 ADC) |
| `resolutionReference` (`hitsSmearing`) | 21% FWHM | resolution of that peak (data 23% FWHM; 17% with 15%) |
| `noise` | 4.7 ADC | baseline sigma after the common noise reduction (data 4.3 ADC; 4.55 with 5) |

Pending: the same tuning with the whole run 229 (8 files, 69727 events), also of the number of strips per
event (14 / 16: diffusion, thresholds). The widths of the 55Fe events (transverse and longitudinal) and the
X/Y charge asymmetry from electric field simulations of the drift volume and of the Micromegas cell
(drift and amplification responses of restGarfield, as AlphaCAMM), not yet made. The gain of the vetoes (per photoelectron) and their light and PMT
values, placeholders to be adjusted to the data.

The readout of the vetoes (a channel per scintillator, read at its light guide) is generated from the
geometry, once and again when the geometry of the vetoes changes (it is not committed):

```bash
cd IAXO/analysis/readouts
restRoot -l -b -q -e 'gSystem->Exit(REST_Detector_GenerateGDMLReadout("Vetoes.yaml", "IAXO_Vetoes.root",
                     "veto_decoding"))'
```

Its physical channels are `<side offset> + 10 * <layer> + <n>` (offsets: Top 0, Bottom 100, Right 200,
Left 300, Back 400, Front 500), and `vetoes.dec` gives their DAQ channels, those of the legacy
iaxo-readouts (`GenerateReadoutsWithVetoSystem.C`; eight vetoes without a known channel, VXXX, have the
placeholders 4900 to 4907).

The vetoes in the data (first 2000 events of `Run00346_NominalVeto_Test_Background_001.root`, a background
run of the FEMDAQ with 52 veto channels, all of them in `vetoes.dec`; the eight VXXX are not read): the
veto signals coincident with the trigger peak at the sample ~205 (the strips at ~240); with 300 ADC, 88% of
the events have at least one (mostly 3 to 7). Channels to check:

| DAQ channel | Veto | Behaviour |
|---|---|---|
| 4760 | Back L3 N1 V32 | no pulses (off or disconnected) |
| 4748, 4756 | Bottom L3 N1 V13, Front L2 N1 V8 | almost no pulses (13 and 6 at the trigger, others ~200) |
| 4660, 4849 | Back L2 N1 V33, Left L2 N2 V60 | noisy: over 300 ADC out of the trigger in 60% of the events |
| 4697, 4816 | Back L3 N2 V18, Front L3 N1 V34 | noisy (25-30% of the events) |

The gains of the vetoes differ: in the whole file the median amplitude of the signals at the trigger goes
from ~250 ADC (V21 Top L2 N2, V53, V27, V44, V54) to ~3300 ADC (V12, V22, V20, V2), many reaching the 12 bits
of the ADC. A threshold in ADC would miss the muons of the vetoes of low gain (300 ADC: half of those of
V21), and equalizing the gains would lose the range of the others, so the veto pulses have a threshold
relative to the noise of each veto (`VetoAnalysis.yaml`: zero suppression of
`TRestRawToDetectorSignalProcess`, 3 sigmas of the baseline of each signal, then
`TRestDetectorSignalPeaksFinderProcess`). The simulation (`Geant4ToRawVetoes.yaml`) has a
single gain (4 ADC per photoelectron) and a white noise of 5 ADC; the fraction of the light reaching the
PMT, `collectionEfficiency` 0.037 (losses at the walls and in the light guide; ~700 photoelectrons for a
muon crossing a veto, ~18000 without them), is fitted to the largest veto peak at the trigger of each event
of the run 346 (001): 75 % saturated in the data and in the simulated CRY muons (all of them before). The
data have more events with a small largest peak (5 % quantile 1300 ADC, simulation 2800): the vetoes of
low gain. Compared with the simulated cosmic muons, the vetoes with a signal at the trigger per side and
per event agree (Top 2.0 / 2.1, Bottom 1.9 / 1.8, Right 0.4 / 0.5, Left 0.4 / 0.3, Back 0.6 / 0.7, Front
0.05 / 0.05, data / simulation); they do not change with the fit of collectionEfficiency (the muon
signals stay well above the threshold).

Datasets (configurations in `analysis/datasets/`). The datasets are generated in a working folder outside
the repository, e.g. `datasets/` beside it, from the analysis outputs: the configurations are given with
their path (`../IAXO/analysis/datasets/...`; their includes, `cuts.yaml`, are found beside them) and the
datasets by their names in the working folder. The chain of the data combines the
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
dataset (0 to 14 keV, bins of 0.5 keV, rate in the whole readout of 36 cm2) without and with a simple veto
cut (`cuts.yaml`, any veto peak at the trigger) and gives the counts and the rate in the window of the
background, 1 to 7 keV. The calibration by segments of the readout (gain map,
`GainMap.yaml`) is not part of the chain: it is for special runs (e.g. a calibration illuminating the
whole readout).

The vetoes see many accidental peaks, not related to the event (flat in time, from almost every veto; runs
344 and 346: a large peak in 16 % of the windows of 4 us), so a simple veto cut also rejects X-rays: its
signal efficiency is the fraction of a calibration that passes it. `../VetoAccidentals.yaml` gives the
fraction of the events with peaks in the window of the trigger and in a control window, on the output of
`VetoAnalysis.yaml`. The BDT needs no correction: its efficiency (80 %) is that of the calibration with its
vetoes, accidental peaks included.

The simulations are not analysed in the same way: reproducing the vetoes of the data (accidentals, gains,
noise of each veto) is not attempted. The simulations of 55Fe, environmental gammas and contaminations give
the background of the detector without muons, analysed with the log odds of the Micromegas (`LogOdds.yaml`,
`LogOddsSelection.yaml`, on the calibrated datasets of the Micromegas, `Dataset_<sample>_Calibrated.root`)
or its BDT trained with the data (`TMVA.yaml --set vetoes=false`, see Simulation and data),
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
restManager --c ../IAXO/analysis/datasets/LogOdds.yaml --i Dataset_Fe55_Calibrated.root \
    --set reference=Dataset_Fe55_Calibrated.root
restManager --c ../IAXO/analysis/datasets/LogOdds.yaml --i Dataset_U238Body_Calibrated.root \
    --set reference=Dataset_Fe55_Calibrated.root
restManager --c ../IAXO/analysis/datasets/LogOddsSelection.yaml --i Dataset_U238Body_LogOdds.root \
    --set reference=Dataset_Fe55_LogOdds.root
```

The selected events of a contamination over its decays simulated (`nEvents` of its `TRestGeant4Metadata`)
are its background per decay, scaled by the activity of the volume in the background model; with the
activity in the simulation (`Contamination.yaml --set activity="2 mBq"`, the specific activity times the
mass of the volume), its exposure is the decays over the activity and `BackgroundPlots.yaml --set
time=exposureTime` gives its rate directly. The exposure of the cosmic rays needs the units of the content
of their spectra (the title of the z axis, e.g. "Counts / s / cm2"); `simulations/cosmics/SetFluxUnits.C`
sets it in the histograms of the legacy files without one. With vetoes
(cosmic rays, `Cosmics.yaml`, e.g. the muons of CRY), the Micromegas and the vetoes of the same restG4 file
are processed apart and combined, calibrated and selected by the log odds as the simulations without vetoes,
and `BackgroundPlots.yaml` gives the rate with the exposure of the simulation (`exposureTime`, the real time
it represents, written by restG4 and kept by the chain) without and with the veto cut: the efficiency of the
vetoes for the events like X-rays:

```bash
restManager --c IAXO/simulations/Geant4ToRaw.yaml --i Run00001_cryShowers_muons_IAXO.root
restManager --c IAXO/analysis/RawToTracks.yaml --i R00001_RAW_cryShowers_muons_IAXO.root \
    --set input=simulation
restManager --c IAXO/simulations/Geant4ToRawVetoes.yaml --i Run00001_cryShowers_muons_IAXO.root \
    --set vetoReadout=IAXO/analysis/readouts/IAXO_Vetoes.root
restManager --c IAXO/analysis/VetoAnalysis.yaml --i R00001_VETORAW_cryShowers_muons_IAXO.root \
    --set input=simulation --set vetoReadout=IAXO/analysis/readouts/IAXO_Vetoes.root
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
restManager --c ../IAXO/analysis/datasets/LogOdds.yaml --i Dataset_MuonsCRY-Vetoes_Calibrated.root \
    --set reference=Dataset_Fe55_Calibrated.root
restManager --c ../IAXO/analysis/datasets/LogOddsSelection.yaml --i Dataset_MuonsCRY-Vetoes_LogOdds.root \
    --set reference=Dataset_Fe55_LogOdds.root
restManager --c ../IAXO/analysis/datasets/BackgroundPlots.yaml --set sample=MuonsCRY-Vetoes_LogOddsSelected \
    --set time=exposureTime
```

A simulation without vetoes in `BackgroundPlots.yaml`: `--set vetoes=false`.

Simulation and data: `analysis/datasets/CompareSimData.C` compares a simulated dataset with one of data,
both calibrated: the spectrum in the fiducial region and the 8 observables of the log odds in the energy
window of the calibration (shapes, means, Kolmogorov-Smirnov probability), and the efficiency of the log
odds of the data on both. E.g. the simulated 55Fe against the run 229 (dataset of the pipeline tests of
rest-for-physics-toolkit, rest-common-data v1.2), the reference of the response of the Micromegas, from
the working folder of the datasets (each sample named without "_": the run 229 as Run229, the 55Fe with
the log odds of the data as Fe55RefData):

```bash
cd datasets
ln -s <rest-common-data>/Dataset_IAXO_D1_Run00229_Calibration.root Dataset_Run229.root
restManager --c ../IAXO/analysis/datasets/Calibration.yaml --i Dataset_Run229.root \
    --set calibration=Dataset_Run229.root
restManager --c ../IAXO/analysis/datasets/LogOdds.yaml --i Dataset_Run229_Calibrated.root \
    --set reference=Dataset_Run229_Calibrated.root
restManager --c ../IAXO/analysis/datasets/LogOddsSelection.yaml --i Dataset_Run229_LogOdds.root \
    --set reference=Dataset_Run229_LogOdds.root
cp Dataset_Fe55_Calibrated.root Dataset_Fe55RefData_Calibrated.root
restManager --c ../IAXO/analysis/datasets/LogOdds.yaml --i Dataset_Fe55RefData_Calibrated.root \
    --set reference=Dataset_Run229_Calibrated.root
restManager --c ../IAXO/analysis/datasets/LogOddsSelection.yaml --i Dataset_Fe55RefData_LogOdds.root \
    --set reference=Dataset_Run229_LogOdds.root
restRoot -l -b -q -e '.x ../IAXO/analysis/datasets/CompareSimData.C("Dataset_Fe55_Calibrated.root",
    "Dataset_Run229_Calibrated.root", "CompareSimData_Fe55.pdf", "Dataset_Fe55RefData_LogOddsSelected.root",
    "Dataset_Run229_LogOddsSelected.root")'
```

The BDT of the Micromegas alone (`TMVA.yaml --set vetoes=false`, its 8 observables) classifies the
simulations without muons as the data: trained with the data (the run 229 as signal, the background of the
run 228 of the pipeline tests as background), the dataset of the training keeps it and is the reference
(`--set signal=`) of the other datasets, and the selection (`Selection.yaml`) keeps 80 % of the run 229:

```bash
ln -s <rest-common-data>/Dataset_IAXO_D1_Run00228_Background.root Dataset_Run228.root
restManager --c ../IAXO/analysis/datasets/Calibration.yaml --i Dataset_Run228.root \
    --set calibration=Dataset_Run229.root
restManager --c ../IAXO/analysis/datasets/TMVA.yaml --i Dataset_Run229_Calibrated.root --set vetoes=false \
    --set signal=Dataset_Run229_Calibrated.root --set background=Dataset_Run228_Calibrated.root
restManager --c ../IAXO/analysis/datasets/TMVA.yaml --i Dataset_U238Body_Calibrated.root --set vetoes=false \
    --set signal=Dataset_Run229_TMVA.root
restManager --c ../IAXO/analysis/datasets/Selection.yaml --i Dataset_U238Body_TMVA.root \
    --set reference=Dataset_Run229_TMVA.root
```

Not migrated from the legacy analysis: the energy calibration of the veto bases
(`channelIDToADCtoEnergyFactor`), the macros of cuts of iaxo-analysis (`optimizeCuts*`, `cutsCombined*`,
`neutronCuts2.C`: the dataset chain replaces them) and the analysis of CAST.
