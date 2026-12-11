// Comparison of a simulated dataset with a dataset of data of IAXO-D1, both calibrated (Calibration.yaml):
// the calibrated spectrum in the fiducial region and the 8 observables of the log odds (LogOdds.yaml) in the
// energy window of the calibration and the fiducial region (cuts.yaml: energy, fiducial), each histogram
// normalized to its integral (the shapes), with the means and the Kolmogorov-Smirnov probability of each
// observable; e.g. the simulated 55Fe against the 55Fe of the run 229, the reference of the tuning of the
// response of the Micromegas (../../simulations/Geant4ToRaw.yaml). From the working folder of the datasets
// (outside the repository, e.g. datasets/ beside it; cuts.yaml is read beside this macro):
//   restRoot -l -b -q -e '.x ../IAXO/analysis/datasets/CompareSimData.C("Dataset_Fe55_MM_Calibrated.root",
//                         "Dataset_Run229_MM_Calibrated.root", "CompareSimData_Fe55.pdf")'
// With the datasets selected by the log odds or the BDT of the data (LogOddsSelection.yaml or Selection.yaml
// with the reference of the data, also for the simulation), it also gives the efficiency of the selection
// in the energy window and the fiducial region, of the simulation and of the data (80 % by construction):
//   restRoot -l -b -q -e '.x ../IAXO/analysis/datasets/CompareSimData.C("Dataset_Fe55_MM_Calibrated.root",
//                         "Dataset_Run229_MM_Calibrated.root", "CompareSimData_Fe55.pdf",
//                         "Dataset_Fe55RefData_MM_LogOddsSelected.root",
//                         "Dataset_Run229_MM_LogOddsSelected.root")'
// The steps to obtain these datasets are in docs/SimulationAndData.md.

#include <ROOT/RDataFrame.hxx>
#include <TCanvas.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TRestCut.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {

struct Variable {
    std::string name;
    std::string title;
    int nBins;
    double min;
    double max;
};

/// Fraction of the events of `input` within `cuts` that are in `selected` (the same cuts)
void PrintEfficiency(const std::string& label, const std::string& input, const std::string& selected,
                     const std::string& cuts) {
    if (selected.empty()) return;
    const double total = *ROOT::RDataFrame("AnalysisTree", input).Filter(cuts).Count();
    const double passed = *ROOT::RDataFrame("AnalysisTree", selected).Filter(cuts).Count();
    if (total <= 0) return;
    const double efficiency = passed / total;
    std::printf("Efficiency of the selection, %s: %.0f / %.0f = %.3f +- %.3f\n", label.c_str(),
                passed, total, efficiency, std::sqrt(efficiency * (1 - efficiency) / total));
}

}  // namespace

void CompareSimData(const std::string& simulation = "Dataset_Fe55_MM_Calibrated.root",
                    const std::string& data = "Dataset_Run229_MM_Calibrated.root",
                    const std::string& output = "CompareSimData_Fe55.pdf",
                    const std::string& simulationSelected = "", const std::string& dataSelected = "",
                    const std::string& cutsFile = "") {
    // The cuts of the chain, by default cuts.yaml beside this macro
    const std::string cutsYAML = cutsFile.empty() ? std::string(gSystem->GetDirName(__FILE__)) + "/cuts.yaml"
                                                  : cutsFile;
    const std::string fiducial = "(" + TRestCut(cutsYAML, "fiducial").GetExpression() + ")";
    const std::string window = fiducial + " && (" + TRestCut(cutsYAML, "energy").GetExpression() + ")";

    // The calibrated energy, then the observables of LogOdds.yaml with its ranges
    const std::vector<Variable> variables = {
        {"calib_Energy", "Energy (keV)", 56, 0, 14},
        {"trackAnalysis_MaxTrackSigmaZ", "MaxTrackSigmaZ (mm)", 55, 0, 5.5},
        {"trackAnalysis_EnergyBalance_XZ_YZ", "EnergyBalance_XZ_YZ", 100, -1, 1},
        {"trackAnalysis_MaxTrack_XZ_SigmaZ", "MaxTrack_XZ_SigmaZ (mm)", 60, 0, 3},
        {"trackAnalysis_MaxTrack_YZ_SigmaZ", "MaxTrack_YZ_SigmaZ (mm)", 60, 0, 3},
        {"trackAnalysis_MaxTrackEnergyRatio", "MaxTrackEnergyRatio (cut of LogOddsSelection.yaml)", 20, 0, 1},
        {"trackAnalysis_MaxTrack_XZ_SigmaX", "MaxTrack_XZ_SigmaX (mm)", 60, 0, 3},
        {"trackAnalysis_MaxTrack_YZ_SigmaY", "MaxTrack_YZ_SigmaY (mm)", 60, 0, 3},
        {"trackAnalysis_SigmaBalance_XZ_YZ", "SigmaBalance_XZ_YZ", 60, -0.6, 0.6}};

    ROOT::RDataFrame simulationFrame("AnalysisTree", simulation);
    ROOT::RDataFrame dataFrame("AnalysisTree", data);
    const auto simulationEntries = *simulationFrame.Filter(window).Count();
    const auto dataEntries = *dataFrame.Filter(window).Count();
    std::printf("Entries in the energy window and the fiducial region: simulation %llu, data %llu\n",
                static_cast<unsigned long long>(simulationEntries),
                static_cast<unsigned long long>(dataEntries));

    gStyle->SetOptStat(0);
    TCanvas canvas("canvas", "Simulation and data", 1500, 1200);
    canvas.Divide(3, 3);
    std::vector<TH1D*> histograms;
    std::vector<TLegend*> legends;
    std::printf("%-36s %22s %22s %8s\n", "Observable", "Data mean", "Simulation mean", "KS prob");
    for (size_t i = 0; i < variables.size(); i++) {
        const auto& variable = variables[i];
        // The spectrum in the fiducial region, the observables also in the energy window
        const std::string cuts = i == 0 ? fiducial : window;
        const ROOT::RDF::TH1DModel model("", (";" + variable.title + ";Fraction of entries").c_str(),
                                         variable.nBins, variable.min, variable.max);
        auto* dataHistogram = static_cast<TH1D*>(
            dataFrame.Filter(cuts).Histo1D(model, variable.name)->Clone(("data_" + variable.name).c_str()));
        auto* simulationHistogram = static_cast<TH1D*>(simulationFrame.Filter(cuts)
                                                           .Histo1D(model, variable.name)
                                                           ->Clone(("simulation_" + variable.name).c_str()));
        const double probability = simulationHistogram->KolmogorovTest(dataHistogram);
        std::printf("%-36s %10.4g +- %-9.2g %10.4g +- %-9.2g %8.3g\n", variable.title.c_str(),
                    dataHistogram->GetMean(), dataHistogram->GetMeanError(), simulationHistogram->GetMean(),
                    simulationHistogram->GetMeanError(), probability);
        for (auto* histogram : {dataHistogram, simulationHistogram}) {
            if (histogram->Integral() > 0) histogram->Scale(1 / histogram->Integral());
        }

        canvas.cd(i + 1);
        dataHistogram->SetLineColor(kBlack);
        dataHistogram->SetMarkerStyle(20);
        dataHistogram->SetMarkerSize(0.5);
        simulationHistogram->SetLineColor(kRed + 1);
        simulationHistogram->SetLineWidth(2);
        const double maximum = std::max(dataHistogram->GetMaximum(), simulationHistogram->GetMaximum());
        dataHistogram->SetMaximum(1.2 * maximum);
        dataHistogram->Draw("E");
        simulationHistogram->Draw("HIST SAME");
        auto* legend = new TLegend(0.5, 0.72, 0.89, 0.89);
        legend->AddEntry(dataHistogram, Form("Data, mean %.3g", dataHistogram->GetMean()), "lep");
        legend->AddEntry(simulationHistogram, Form("Simulation, mean %.3g", simulationHistogram->GetMean()),
                         "l");
        legend->AddEntry(static_cast<TObject*>(nullptr), Form("KS prob. %.2g", probability), "");
        legend->SetBorderSize(0);
        legend->Draw();
        histograms.push_back(dataHistogram);
        histograms.push_back(simulationHistogram);
        legends.push_back(legend);
    }
    canvas.Print(output.c_str());

    PrintEfficiency("simulation", simulation, simulationSelected, window);
    PrintEfficiency("data", data, dataSelected, window);

    for (auto* histogram : histograms) delete histogram;
    for (auto* legend : legends) delete legend;
}
