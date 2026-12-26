# Simulation and data

The response of the Micromegas (`simulations/Geant4ToRaw.yaml`, [Detector response](Response.md)) is
compared with a 55Fe calibration of the data: the simulated 55Fe through the same analysis
(`analysis/RawToTracks.yaml`, `DataSet.yaml`, `Calibration.yaml`) against the run 344 (IAXOLab,
`Run00344_NominalVeto_Test_Calibration_001.root`), its time shifts of the AGET chips corrected
(`chipTimeShift`, [Datasets](Datasets.md)). `analysis/datasets/CompareSimData.C` gives, in the energy window
of the calibration and the fiducial region (4-8 keV, main track within 1 cm of the centre), the calibrated
spectrum and the observables of the log odds (shapes, means, Kolmogorov-Smirnov probability), and the
efficiency of the selections of the data on both.

## Steps

From the parent folder of the repository, with the outputs in `tuning/` (each sample named without "_":
the run 344 with the shifts as Run344Shift):

```bash
# The run 344: processed once to measure the time shifts of the chips, then with them
restManager --c IAXO/analysis/RawToTracks.yaml --i <data>/Run00344_NominalVeto_Test_Calibration_001.root \
    --o tuning/R00344_001_ANA_Tuning.root 2>&1 | tee tuning/ana344.log
restManager --c IAXO/analysis/RawToTracks.yaml --i <data>/Run00344_NominalVeto_Test_Calibration_001.root \
    --o tuning/R00344_001_ANA_TuningShift.root --set timeShifts=tuning/R00344_001_ANA_Tuning.root \
    2>&1 | tee tuning/ana344shift.log
cd tuning
restManager --c ../IAXO/analysis/datasets/DataSet.yaml --i R00344_001_ANA_TuningShift.root \
    --o Dataset_Run344Shift_MM.root 2>&1 | tee dataset344shift.log
restManager --c ../IAXO/analysis/datasets/Calibration.yaml --i Dataset_Run344Shift_MM.root \
    --set calibration=Dataset_Run344Shift_MM.root 2>&1 | tee calibration344shift.log
cd ..
# The simulated 55Fe with the default response (restG4 file Run00001_fe55_calibration_IAXO.root of
# simulations/Calibration.yaml, its first 50000 events): Geant4ToRaw.yaml, RawToTracks.yaml, the dataset,
# its calibration and CompareSimData.C (tuning/Final/CompareSimData_Final.pdf)
IAXO/simulations/TuneResponse.sh tuning Final tuning/Dataset_Run344Shift_MM_Calibrated.root \
    2>&1 | tee tuning/Final.log
# The log odds of the data (80 % of the run 344) on both
cd tuning && cp Final/Dataset_Final_MM_Calibrated.root .
for sample in Run344Shift Final; do
    restManager --c ../IAXO/analysis/datasets/LogOdds.yaml --i Dataset_${sample}_MM_Calibrated.root \
        --set reference=Dataset_Run344Shift_MM_Calibrated.root 2>&1 | tee logodds_$sample.log
    restManager --c ../IAXO/analysis/datasets/LogOddsSelection.yaml --i Dataset_${sample}_MM_LogOdds.root \
        --set reference=Dataset_Run344Shift_MM_LogOdds.root 2>&1 | tee selection_$sample.log
done
restRoot -l -b -q -e '.x ../IAXO/analysis/datasets/CompareSimData.C("Dataset_Final_MM_Calibrated.root",
    "Dataset_Run344Shift_MM_Calibrated.root", "CompareSimData_Final.pdf",
    "Dataset_Final_MM_LogOddsSelected.root", "Dataset_Run344Shift_MM_LogOddsSelected.root")'
```

`TuneResponse.sh` with options of `Geant4ToRaw.yaml` (e.g. `--set transDiff=0.06`) gives another point of
the tuning in `tuning/<name>/`.

## Comparison (2026-12-26)

The default response against the run 344 with the shifts, both with the strips centred
(rest-for-physics-toolkit 3.4): 44342 simulated events and 5527 of the data in 4-8 keV and r < 1 cm. Means
and Kolmogorov-Smirnov probability:

| Observable | Run 344 | Simulation | KS |
|---|---|---|---|
| Calibrated energy (keV) | 5.743 | 5.763 | 6e-4 |
| FWHM of the 55Fe peak (gaussian, -1.5 to +2 sigmas) | 24.7 % | 24.7 % | |
| `MaxTrack_XZ_SigmaX` (mm) | 0.798 | 0.796 | 0.60 |
| `MaxTrack_YZ_SigmaY` (mm) | 0.791 | 0.793 | 0.03 |
| `MaxTrack_XZ_SigmaZ` (mm; quantiles 1 %, 50 %, 90 %) | 0.437 (0.116, 0.423, 0.649) | 0.441 (0.092, 0.426, 0.669) | 0.013 |
| `MaxTrack_YZ_SigmaZ` (mm; quantiles 1 %, 50 %, 90 %) | 0.446 (0.100, 0.430, 0.680) | 0.441 (0.084, 0.425, 0.677) | 0.59 |
| `SigmaBalance_XZ_YZ` | 0.007 | 0.003 | 7e-9 |
| `EnergyBalance_XZ_YZ` | 0.058 | 0.035 | 0 |
| `MaxTrackSigmaZ` (mm, not in the selections) | 0.506 | 0.475 | 3e-20 |
| Strips of the main XZ / YZ track | 6.73 / 6.20 | 6.70 / 6.30 | |
| Length of the main XZ / YZ track (mm) | 6.77 / 6.40 | 6.71 / 6.41 | |
| `MaxTrackSkewZ` | 0.57 | 0.02 | |
| Noise of the strips (`rawAna_BaselineSigmaAvg`, samples 20-140) | 4.41 ADC | 4.25 ADC | |

The log odds of the data (`LogOdds.yaml` with the run 344 as reference, the 80 % of its 55Fe with the
lowest total log odds) selects the same fraction of the simulated 55Fe (with the energy ratio of the main
track below 4 %; the data out of the reference region with the range of log odds of the selection):

| Sample | 4-8 keV, r < 1 cm | 2.5-3.5 keV (escape), r < 1 cm | 4-8 keV, whole readout |
|---|---|---|---|
| Run 344 | 0.800 +- 0.005 | 0.26 +- 0.03 | 0.756 +- 0.005 |
| Simulation | 0.803 +- 0.002 | 0.25 +- 0.01 | 0.785 +- 0.002 |

Since the comparison of 2026-12-11 (0.818 against 0.810 with the response then): the simulated noise is
rounded instead of truncated toward zero (9.6 % more noise with the same amplitudes: fewer strips, shorter
and narrower tracks, a worse resolution), so `noise` and `whiteNoise` were scaled by 0.912 (5.84 and 2.01
ADC, the noise of the tuning again), and `longDiff` 0.058 to 0.073 (`SigmaZ` 2 % lower than then with the
same noise). The points of the scans in `tuning-centred/` (N089, N0912, N0935; L064, L070, L076; Retuned).

The simulated events have the transverse widths, the longitudinal widths (from the 10 % quantile up), the
number of strips and the energy spectrum of the data. The differences left (Response.md):

- The strips at the edges of an event peak earlier in the data than the strip of maximum charge (0.15-0.33
  mm along z at 1-4 strips from it; the less charge relative to it, the earlier), so the charge of the
  tracks is skewed to early times (`MaxTrackSkewZ`); not simulated (maybe the signal induced on the
  neighbouring strips by the avalanche). It may be the rest of the low tail of the longitudinal widths
  (quantile 1 %).
- `EnergyBalance`: the X strips collect more charge in the data than in the simulation (the dead strips are
  simulated, `deadChannels`); the rest are the gains of the strips (Y > 2 mm ~7 % lower), which can be
  given to the simulation (`channelGains`) once measured with more calibration events.
- `MaxTrackSigmaZ` combines the Z of the XZ and YZ projections: in the data a relative offset of ~0.13 mm
  remains in two quadrants after the shifts of whole samples.

The response was tuned on this run: the sweeps, with the raw pulse and the noise of the data that fix the
longitudinal widths, are in [Detector response](Response.md). The first comparison (2026-11-28, the run 229
of the pipeline tests and the first response) gave narrower events, above all along the drift (log odds
efficiency 0.827 on the simulated 55Fe, BDT of the Micromegas 0.861).

## The BDT of the Micromegas on the simulations

The BDT of the Micromegas alone (`TMVA.yaml --set vetoes=false`, its 6 observables) classifies the
simulations without muons as the data: trained with the data (a calibration as signal, a background run as
background), the dataset of the training keeps it and is the reference (`--set signal=`) of the other
datasets, and the selection (`Selection.yaml`) keeps 80 % of the calibration. E.g. with the run 229 and the
background run 228 of the pipeline tests of rest-for-physics-toolkit (rest-common-data v1.2), from the
working folder of the datasets:

```bash
ln -s <rest-common-data>/Dataset_IAXO_D1_Run00229_Calibration.root Dataset_Run229_MM.root
ln -s <rest-common-data>/Dataset_IAXO_D1_Run00228_Background.root Dataset_Run228_MM.root
restManager --c ../IAXO/analysis/datasets/Calibration.yaml --i Dataset_Run229_MM.root \
    --set calibration=Dataset_Run229_MM.root
restManager --c ../IAXO/analysis/datasets/Calibration.yaml --i Dataset_Run228_MM.root \
    --set calibration=Dataset_Run229_MM.root
restManager --c ../IAXO/analysis/datasets/TMVA.yaml --i Dataset_Run229_MM_Calibrated.root \
    --set vetoes=false \
    --set signal=Dataset_Run229_MM_Calibrated.root --set background=Dataset_Run228_MM_Calibrated.root
restManager --c ../IAXO/analysis/datasets/TMVA.yaml --i Dataset_U238Body_MM_Calibrated.root \
    --set vetoes=false --set signal=Dataset_Run229_MM_BDTMM.root
restManager --c ../IAXO/analysis/datasets/Selection.yaml --i Dataset_U238Body_MM_BDTMM.root \
    --set reference=Dataset_Run229_MM_BDTMM.root
```

Trained this way (2026-11-28, before the folds of `TMVA.yaml`), the BDT had a ROC integral of 0.996 and left
27 events of its own training background in 4-8 keV and r < 1 cm. Its efficiency on the simulated 55Fe
with the default response is to be measured again, and the simulated backgrounds simulated again with it.
