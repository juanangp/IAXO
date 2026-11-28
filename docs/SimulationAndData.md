# Simulation and data

`analysis/datasets/CompareSimData.C` compares a simulated dataset with one of data,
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
