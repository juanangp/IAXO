# Detector response and analysis

The simulations go through the response of the detector to raw signals, then through the same analysis as
the data. The Micromegas and the vetoes are processed in separate runs from the same files (restG4 output,
or the data with both), and their datasets are combined by event:

```bash
restManager --c IAXO/simulations/Geant4ToRaw.yaml --i Run00001_cryShowers_all_IAXO.root \
    2>&1 | tee raw.log                                       # R00001_RAW_cryShowers_all_IAXO.root
restManager --c IAXO/analysis/RawToTracks.yaml --i R00001_RAW_cryShowers_all_IAXO.root \
    --set input=simulation 2>&1 | tee ana.log                # R00001_ANA_cryShowers_all_IAXO.root
restManager --c IAXO/simulations/Geant4ToRawVetoes.yaml --i Run00001_cryShowers_all_IAXO.root \
    2>&1 | tee vetoraw.log                                   # R00001_VETORAW_cryShowers_all_IAXO.root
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

## Micromegas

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
(drift and amplification responses of restGarfield, as AlphaCAMM), not yet made (the comparison with the
data: [Simulation and data](SimulationAndData.md)).

## Vetoes

The readout of the vetoes (a channel per scintillator, read at its light guide) is `IAXO_D1_Vetoes` of
`IAXO.root` of [rest-common-readouts](https://github.com/rest-for-physics-toolkit/rest-common-readouts)
(v1.2), generated there from `geometry/setup.gdml` of this repository at a fixed commit (read by URL): a
change of the geometry of the vetoes needs a new release of rest-common-readouts with the new commit. Its
physical channels are `<side offset> + 10 * <layer> + <n>` (offsets: Top 0, Bottom 100, Right 200, Left
300, Back 400, Front 500), and its decoding (`IAXO/IAXO_D1_Vetoes.dec` there) gives their DAQ channels,
those of the legacy iaxo-readouts (`GenerateReadoutsWithVetoSystem.C`). Eight vetoes of the geometry are
not mounted in the IAXOLab (Top L2 N4, Top L3 N4, Front L1 to L3 N2 and N3; VXXX, without a channel, in the
legacy map): they stay in the geometry but their lines of the decoding are commented out, so they give no
signal in the simulations; as V32 (Back L3 N1, DAQ channel 4760), mounted but without any pulse in the run
346 (disconnected or off).

The vetoes in the data (first 2000 events of `Run00346_NominalVeto_Test_Background_001.root`, a background
run of the FEMDAQ with 52 veto channels, all of them in the decoding): the
veto signals coincident with the trigger peak at the sample ~205 (the strips at ~240); with 300 ADC, 88% of
the events have at least one (mostly 3 to 7). Channels to check (the whole run 346, 001 and 002, for the
Back vetoes: V32 no peak at all; V33 and V18 0.08 to 0.12 peaks per event before the trigger, -28 to -1 us,
the other Back vetoes ~0.01):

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
of the run 346 (001): 75 % saturated in the data, 74 % in the simulated CRY muons (all of them before). The
data have more events with a small largest peak (5 % quantile 1300 ADC, simulation 2800): the vetoes of
low gain. The vetoes with a signal at the trigger per side, per event of the run 346 (001, all its events)
and of the CRY muons (data / simulation): Top 1.92 / 1.99, Bottom 2.09 / 1.99, Right 0.30 / 0.23, Left
0.33 / 0.28, Back 0.36 / 0.52, Front 0.03 / 0.02 (the muon signals stay well above the threshold: the same
with all the light at the PMT; without the vetoes not mounted, Top 2.23 and Front 0.05 before).

### Optical response of the vetoes

Instead of `collectionEfficiency` and an exponential attenuation, the light reaching the light guide can be
the optical response of the vetoes computed by `restG4Optics` (optical physics of Geant4) in the geometry of
restG4: the optical properties of BC408 and of the lucite of rest-common-materials (v1.1) and the optical
surface of the wrapping (`geometry/vetoes.gdml`: polished scintillator, air gap and a diffuse reflector of
reflectivity `vetoWrappingReflectivity`, an entity of `setup.gdml`). It is computed once, a response per
length of the scintillators, and committed (`simulations/optics/VetoOptics.root`, the default
`opticsResponse` of `Geant4ToRawVetoes.yaml`); `restG4Optics` computes it again after a change of the
geometry or of the optical properties (`--set overwrite=true`). It is used with `--set light=optics`:

```bash
restG4Optics IAXO/simulations/VetoOptics.yaml --set overwrite=true --threads 8 2>&1 | tee vetoOptics1500.log
restG4Optics IAXO/simulations/VetoOptics.yaml --set veto=800mm --set overwrite=true --threads 8 \
    2>&1 | tee vetoOptics800.log
restManager --c IAXO/simulations/Geant4ToRawVetoes.yaml --i Run00001_cryShowers_muons_IAXO.root \
    --set light=optics 2>&1 | tee vetoraw.log
```

The 800 mm vetoes (layers Top3, Bottom1, Back and Front) take `veto800mm` (`channelResponses` of
`lightCollection`), the others `veto1500mm`; the distance is to the origin of the light guide, as in the
readout. The response ends at the light guide: its transmission to the PMT and the quantum efficiency are
`opticsEfficiency`, the parameter fitted to the run 346 in this case (as `collectionEfficiency` in the
other): 0.019. With the CRY muons (1002 events) the photoelectrons per event have the same distribution as
in the fitted case (mean 3795 and median 4016 with `collectionEfficiency`, 2083 and 2173 with
`opticsEfficiency` 0.01, the same quantiles relative to the median); the largest veto peak at the trigger
(`vetoPeaks`, -1 to 3 us) is over 3500 ADC in 73.2 % of the events in the fitted case and 67.3 % with
0.018, so 0.019 (x 1.037, the amplitude exceeded by 73.2 % of them scaled to 3500 ADC): 74.4 % (75 % in
the data). `vetoWrappingReflectivity` (`restG4Optics ... --set vetoWrappingReflectivity=0.9`) changes the
dependence on the distance; the curves used are stored in the metadata of `lightCollection` (`responses`).
