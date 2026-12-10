# Simulation and data

`analysis/datasets/CompareSimData.C` compares a simulated dataset with one of data,
both calibrated: the spectrum in the fiducial region and 7 observables of the main track (the 5 of the log
odds, the sigma balance and MaxTrackSigmaZ) in the energy window of the calibration (shapes, means,
Kolmogorov-Smirnov probability), and the efficiency of the log
odds of the data on both. E.g. the simulated 55Fe against the run 229 (dataset of the pipeline tests of
rest-for-physics-toolkit, rest-common-data v1.2), the reference of the response of the Micromegas, from
the working folder of the datasets (each sample named without "_": the run 229 as Run229, the 55Fe with
the log odds of the data as Fe55RefData):

```bash
cd datasets
ln -s <rest-common-data>/Dataset_IAXO_D1_Run00229_Calibration.root Dataset_Run229_MM.root
restManager --c ../IAXO/analysis/datasets/Calibration.yaml --i Dataset_Run229_MM.root \
    --set calibration=Dataset_Run229_MM.root
restManager --c ../IAXO/analysis/datasets/LogOdds.yaml --i Dataset_Run229_MM_Calibrated.root \
    --set reference=Dataset_Run229_MM_Calibrated.root
restManager --c ../IAXO/analysis/datasets/LogOddsSelection.yaml --i Dataset_Run229_MM_LogOdds.root \
    --set reference=Dataset_Run229_MM_LogOdds.root
cp Dataset_Fe55_MM_Calibrated.root Dataset_Fe55RefData_MM_Calibrated.root
restManager --c ../IAXO/analysis/datasets/LogOdds.yaml --i Dataset_Fe55RefData_MM_Calibrated.root \
    --set reference=Dataset_Run229_MM_Calibrated.root
restManager --c ../IAXO/analysis/datasets/LogOddsSelection.yaml --i Dataset_Fe55RefData_MM_LogOdds.root \
    --set reference=Dataset_Run229_MM_LogOdds.root
restRoot -l -b -q -e '.x ../IAXO/analysis/datasets/CompareSimData.C("Dataset_Fe55_MM_Calibrated.root",
    "Dataset_Run229_MM_Calibrated.root", "CompareSimData_Fe55.pdf",
    "Dataset_Fe55RefData_MM_LogOddsSelected.root", "Dataset_Run229_MM_LogOddsSelected.root")'
```

First comparison (2026-11-28, the response of `simulations/Geant4ToRaw.yaml` of the first tuning, see
[Detector response](Response.md)): the simulated 55Fe (929 events in 4-8 keV and r < 1 cm) against the run
229 (47143 events), means of the observables:

| Observable | Simulation | Run 229 |
|---|---|---|
| Transverse width, X and Y (sigma) | 0.73 mm | 0.81 mm |
| Longitudinal width (SigmaZ2) | 0.023 mm2 | 0.040 mm2 |
| Energy balance of the X and Y strips | 0.000 | +0.056 (X strips ~12 % more charge) |
| Strips hit, X / Y | 6.46 / 6.47 | 6.76 / 6.25 |

The simulated events are narrower, transversally and above all longitudinally, and have no X/Y asymmetry:
the efficiency of the selections of the data on the simulated 55Fe is above that on the data (log odds
0.827, BDT of the Micromegas alone 0.861; 0.800 on the run 229 by construction). The retune of the
response (diffusion and X/Y asymmetry) is to come from electric field simulations, not by hand (pending,
see [Detector response](Response.md)), and then this comparison is to be done again.

The BDT of the Micromegas alone (`TMVA.yaml --set vetoes=false`, its 6 observables) classifies the
simulations without muons as the data: trained with the data (the run 229 as signal, the background of the
run 228 of the pipeline tests as background), the dataset of the training keeps it and is the reference
(`--set signal=`) of the other datasets, and the selection (`Selection.yaml`) keeps 80 % of the run 229:

```bash
ln -s <rest-common-data>/Dataset_IAXO_D1_Run00228_Background.root Dataset_Run228_MM.root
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

Trained this way (2026-11-28), the BDT has a ROC integral of 0.996; on its own training background, the run
228, it leaves 27 events in 4-8 keV and r < 1 cm (optimistic: the sample of the training).
