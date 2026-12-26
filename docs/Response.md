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
with the values of the runs of the IAXOLab (Ar + 2% iC4H10 at 1.4 bar, drift 800 V and mesh 325 V over
3 cm: 158.33 V/cm, sampling 40 ns for the Micromegas and 200 ns for the vetoes; the legacy background model
had 131.67 V/cm, the same drift velocity within 0.2 % in the transport table): `--set medium=Ar99_iC4H10_1
--set driftField=155V/cm` for the gas with 1% of isobutane. `--set driftVelocity=` of `RawToTracks.yaml`
gives an effective drift velocity instead of that of the medium (e.g. tuned with the data).

## Micromegas

Tuned parameters of the Micromegas response (`simulations/Geant4ToRaw.yaml`), with the simulated 55Fe
calibration (`Calibration.yaml`) against the run 344 (transport, gain; `simulations/TuneResponse.sh`, the
selection of `analysis/datasets/CompareSimData.C`, the data with `chipTimeShift`):

| Parameter | Value | Tuned with (simulation / data) |
|---|---|---|
| `transport` | `fixed` | the diffusion of the transport table (`transport: table`) gives narrower events |
| `driftVelocity` | 32.73 mm/us | transport table at 158.33 V/cm (not tuned) |
| `shapingType`, `shapingTime` | `shaper`, 1150 ns | mean raw pulse of the strips (fit 1156 / 1151 ns; `shaperSin` 1014 ns, the AGET setting, is narrower with a shorter tail) |
| `noise`, `noiseShapingTime`, `whiteNoise` | 5.84 ADC, 18 samples, 2.01 ADC | noise of the strips, samples 20-140 with the mean removed: rms 5.54 / 5.53 ADC, autocorrelation 0.88 / 0.89 (1 sample), 0.67 / 0.66 (8), 0.25 / 0.26 (16); 6.4 and 2.2 before the noise was rounded instead of truncated (rest-for-physics-toolkit 3.3.0: 9.6 % more noise), scaled by 0.912 to the same noise (`rawAna_BaselineSigmaAvg` 4.25 ADC; scan 0.89 / 0.912 / 0.935) |
| `transDiff`, `transSpread` | 0.065 sqrt(cm), 0.29 mm | `SigmaX`/`SigmaY` of the tracks (0.796 / 0.798 mm, 0.793 / 0.791 mm) and their tails, strips per track (6.70 / 6.73, 6.30 / 6.20); table 0.0589 |
| `longDiff`, `longSpread` | 0.073 sqrt(cm), 0 | `SigmaZ` of the XZ/YZ tracks (0.441 / 0.437 mm, 0.441 / 0.446 mm: XZ fits 0.070, YZ 0.076; scan 0.064 / 0.070 / 0.076); table 0.0353 |
| `gain` | 1020 ADC/keV | 55Fe peak of `trackAnalysis_MaxTrackEnergy` (5.74 / 5.76 keV) |
| `resolution` (`hitsSmearing`) | 18% FWHM | FWHM of the calibrated 55Fe peak, gaussian fit (24.2% / 24.2%, 2026-12-11; 24.7 % / 24.7 % fitted from -1.5 to +2 sigmas, 2026-12-26), and of the escape peak (44% / 46%) |

The pulse and the noise are measured on the raw signals of the run 344 (the mean pulse of the strips aligned
to the peak of the strip of maximum amplitude; the baseline before the pulses) and fix the widths along
the drift: the times of the strips come from fits of the top of their pulses, shifted by the noise (more
for a wider pulse), and the thresholds of the zero suppression, relative to the noise of the baseline,
set the number of strips at the edges of the events. With the former pulse (`shaperSin` 1014 ns, symmetric)
and noise (8.5 ADC shaped over 20 samples, 25 % more than the data), the diffusion compensated them
(longDiff 0.078 plus a spread of 0.25 mm, 2.2 times the table) and the narrowest events were too narrow
along the drift. The log odds of the data (`LogOdds.yaml` with the run 344 as reference, 80 % of its 55Fe)
on the simulated 55Fe:

| Response | Log odds efficiency, 4-8 keV, r < 1 cm | 2.5-3.5 keV |
|---|---|---|
| Data (run 344) | 0.810 +- 0.005 | 0.40 +- 0.04 |
| Diffusion alone (0.0725, 0.088), former pulse and noise | 0.755 | 0.30 |
| Diffusion and spreads (0.070 + 0.26 mm, 0.078 + 0.25 mm), former pulse and noise | 0.786 +- 0.002 | 0.34 +- 0.015 |
| Default (pulse and noise of the data), 2026-12-11 | 0.818 +- 0.002 | 0.37 +- 0.014 |
| Default with the noise rounded and `longDiff` 0.073, 2026-12-26 (data 0.800 +- 0.005, 0.26 +- 0.03) | 0.803 +- 0.002 | 0.25 +- 0.01 |

Differences left:

- The strips at the edges of an event peak earlier in the data than the strip of maximum charge (by
  0.15-0.33 mm along z at 1-4 strips; the less charge relative to it, the earlier, hardly depending on
  their amplitude), so the charge of the tracks is skewed to early times (`MaxTrackSkewZ` 0.58, simulation
  0.01). Not a time walk nor the pulse shape (simulated, no shift): maybe the signal induced on the
  neighbouring strips by the avalanche, not simulated. It may be the rest of the low tail of `SigmaZ`
  (quantile 1 % 0.092 / 0.116 mm XZ, 0.084 / 0.100 YZ).
- `MaxTrackSigmaZ` is 6 % lower (0.475 / 0.506 mm): it combines the Z of the XZ and YZ projections, and in
  the data a relative Z offset of ~0.13 mm remains between them in two quadrants after the shifts of whole
  samples of `chipTimeShift`.
- `EnergyBalance` (X/Y charge, 0.037 / 0.059) does not depend on the diffusion: the rest are gains of the
  strips (Y > 2 mm ~7 % lower), which can be given to the simulation (`channelGains`, the gains of
  `analysis/datasets/ChannelGain.yaml`; not by default, the 2486 events of the run 344 give gains with an
  error of ~0.09, mostly noise).

Pending: the X/Y charge asymmetry, and the widths from electric field simulations of the drift volume and
of the Micromegas cell (drift and amplification responses of restGarfield, as AlphaCAMM) instead of the
effective diffusion (the comparison with the data: [Simulation and data](SimulationAndData.md)).

## Vetoes

The readout of the vetoes (a channel per scintillator, read at its light guide) is `IAXO_D1_Vetoes` of
`readouts/IAXO.root`, generated from `geometry/setup.gdml` by `readouts/generate.sh` (again after a change
of the geometry of the vetoes). Its physical channels are `<side offset> + 10 * <layer> + <n>` (offsets: Top
0, Bottom 100, Right 200, Left 300, Back 400, Front 500), and its decoding (`readouts/IAXO_D1_Vetoes.dec`)
gives their DAQ channels,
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
