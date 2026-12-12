// Summary of the runs of the gaseous sources of IAXO-D1, 37Ar and 83mKr (SourcesChain.sh), against the drift
// field: for each self-calibrated dataset (Calibration.yaml, Dataset_<run>_MM_Calibrated.root; the source
// from the energy of its peak, 2.82 keV 37Ar, 41.5 keV 83mKr) the
// drift field and velocity of its reconstruction (the medium of ../RawToTracks.yaml, set by the options of
// the run, e.g. runOptions.txt of the setup), the peak of its source (position in ADC and FWHM, the fit of
// its calibration, metadata calib) and its time and events. A table, and SourcesSummary.pdf with a page per
// source:
//   1. the position of the peak (ADC) against the drift field: the charge collected (transmission of the
//      mesh, attachment);
//   2. the FWHM of the peak (%) against the drift field;
//   3. the calibrated spectrum of each run (all the events, normalized), a colour per run.
// Launched in the folder of the datasets (<output dir>/datasets of SourcesChain.sh), all the source datasets
// of the folder or the samples given (separated by spaces):
//   restRoot -l -b -q -e '.x <IAXO>/analysis/sources/SourcesSummary.C+'
//   restRoot -l -b -q -e '.x <IAXO>/analysis/sources/SourcesSummary.C+(".", "64 65 66")'

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TKey.h>
#include <TLegend.h>
#include <TRestDataSet.h>
#include <TRestMetadata.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

const std::vector<std::string> kSources = {"Ar37", "Kr83"};

struct SourceRun {
    std::string sample;
    std::string source;
    int run = 0;
    double driftField = NAN;     // V/cm
    double driftVelocity = NAN;  // mm/us
    double position = NAN;       // ADC
    double positionError = NAN;
    double fwhm = NAN;  // %
    double hours = 0;
    long long events = 0;
    std::unique_ptr<TH1D> spectrum;
};

// The stored configuration of the first metadata of a class in the RESTMetadataStore of a file (null if none)
YAML::Node FindMetadata(TFile& file, const std::string& className) {
    TDirectory* store = file.GetDirectory("RESTMetadataStore");
    if (!store) return YAML::Node();
    TIter next(store->GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) {
        YAML::Node node = TRestMetadata::ReadMetadata(&file, key->GetName());
        if (node.IsMap() && node["class"] && node["class"].as<std::string>() == className) return node;
    }
    return YAML::Node();
}

// The runs of the source datasets of a folder: Dataset_<run>_MM_Calibrated.root
std::vector<std::string> FindSamples(const std::string& directory) {
    std::vector<std::string> samples;
    const std::string suffix = "_MM_Calibrated.root";
    TSystemDirectory folder("folder", directory.c_str());
    std::unique_ptr<TList> files(folder.GetListOfFiles());
    if (!files) return samples;
    for (auto* object : *files) {
        const std::string name = object->GetName();
        const size_t end = name.size() - suffix.size();
        if (name.size() <= suffix.size() || name.compare(end, suffix.size(), suffix) != 0) continue;
        if (name.rfind("Dataset_", 0) != 0) continue;
        const std::string run = name.substr(8, end - 8);
        if (!run.empty() && run.find_first_not_of("0123456789") == std::string::npos) samples.push_back(run);
    }
    return samples;
}

}  // namespace

void SourcesSummary(const std::string& directory = ".", const std::string& sampleList = "",
                    const std::string& outputFileName = "SourcesSummary.pdf") {
    gStyle->SetOptStat(0);
    std::vector<std::string> samples;
    std::istringstream list(sampleList);
    for (std::string sample; list >> sample;) samples.push_back(sample);
    if (samples.empty()) samples = FindSamples(directory);
    if (samples.empty()) {
        std::printf("No datasets Dataset_<run>_MM_Calibrated.root in %s\n", directory.c_str());
        return;
    }

    std::vector<SourceRun> runs;
    for (const auto& sample : samples) {
        const std::string fileName = directory + "/Dataset_" + sample + "_MM_Calibrated.root";
        if (gSystem->AccessPathName(fileName.c_str())) {
            std::printf("No %s: skipped\n", fileName.c_str());
            continue;
        }
        SourceRun run;
        run.sample = sample;
        run.run = std::atoi(sample.c_str());
        {
            TFile file(fileName.c_str());
            const YAML::Node calib = TRestMetadata::ReadMetadata(&file, "calib");
            if (calib.IsMap() && calib["peaks"] && calib["peaks"].size() > 0) {
                const YAML::Node peak = calib["peaks"][0];
                // The source of the run from the energy of its peak (keV)
                if (peak["energy"]) run.source = peak["energy"].as<double>() < 10 ? "Ar37" : "Kr83";
                if (peak["position"]) run.position = peak["position"].as<double>();
                if (peak["fwhm"]) run.fwhm = peak["fwhm"].as<double>();
                if (peak["fitParameters"] && peak["fitParameters"]["mean"])
                    run.positionError = peak["fitParameters"]["mean"][1].as<double>();
            }
            // The field of the medium in V/mm (the units of rest-for-physics-toolkit)
            const YAML::Node medium = FindMetadata(file, "TRestDetectorMedium");
            if (medium.IsMap() && medium["charge"]) {
                if (medium["charge"]["driftField"])
                    run.driftField = 10 * medium["charge"]["driftField"].as<double>();
                if (medium["charge"]["driftVelocity"])
                    run.driftVelocity = medium["charge"]["driftVelocity"].as<double>();
            }
        }
        TRestDataSet dataSet(fileName);
        run.hours = dataSet.GetTotalTime() / 3600;
        const double maxEnergy = run.source == "Kr83" ? 60 : 6;
        auto histogram = dataSet.GetDataFrame().Histo1D(
            {("spectrum" + sample).c_str(), "", 120, 0, maxEnergy}, "calib_Energy");
        run.events = static_cast<long long>(histogram->GetEntries());
        run.spectrum.reset(static_cast<TH1D*>(histogram->Clone(("spectrum_" + sample).c_str())));
        run.spectrum->SetDirectory(nullptr);
        runs.push_back(std::move(run));
    }
    std::stable_sort(runs.begin(), runs.end(), [](const SourceRun& a, const SourceRun& b) {
        if (a.source != b.source) return a.source < b.source;
        if (a.driftField != b.driftField) return a.driftField < b.driftField;
        return a.run < b.run;
    });

    std::printf("%-6s %6s %12s %14s %8s %9s %16s %8s\n", "Source", "Run", "Field(V/cm)", "Velocity(mm/us)",
                "Hours", "Events", "Peak (ADC)", "FWHM(%)");
    for (const auto& run : runs) {
        std::printf("%-6s %6d %12.1f %14.2f %8.2f %9lld %9.0f +- %4.0f %8.1f\n", run.source.c_str(), run.run,
                    run.driftField, run.driftVelocity, run.hours, run.events, run.position, run.positionError,
                    run.fwhm);
    }

    TCanvas canvas("canvas", "", 1500, 500);
    canvas.Print((outputFileName + "[").c_str());
    for (const auto& source : kSources) {
        TGraphErrors position, fwhm;
        std::vector<SourceRun*> ofSource;
        for (auto& run : runs) {
            if (run.source != source) continue;
            ofSource.push_back(&run);
            if (std::isnan(run.driftField) || std::isnan(run.position)) continue;
            const int n = position.GetN();
            position.SetPoint(n, run.driftField, run.position);
            position.SetPointError(n, 0, std::isnan(run.positionError) ? 0 : run.positionError);
            fwhm.SetPoint(n, run.driftField, run.fwhm);
        }
        if (ofSource.empty()) continue;
        canvas.Clear();
        canvas.Divide(3, 1);
        canvas.cd(1);
        position.SetTitle((source + ": peak position;Drift field (V/cm);Peak (ADC)").c_str());
        position.SetMarkerStyle(20);
        position.Draw("AP");
        canvas.cd(2);
        fwhm.SetTitle((source + ": resolution;Drift field (V/cm);FWHM (%)").c_str());
        fwhm.SetMarkerStyle(20);
        fwhm.Draw("AP");
        canvas.cd(3);
        TLegend legend(0.55, 0.5, 0.9, 0.9);
        double maximum = 0;
        for (auto* run : ofSource) {
            if (run->spectrum->Integral() > 0) run->spectrum->Scale(1 / run->spectrum->Integral());
            maximum = std::max(maximum, run->spectrum->GetMaximum());
        }
        int colour = 0;
        for (auto* run : ofSource) {
            TH1D* spectrum = run->spectrum.get();
            spectrum->SetTitle((source + ": calibrated spectra;Energy (keV);Fraction of events").c_str());
            spectrum->SetLineColor(1 + colour % 9);
            spectrum->SetMaximum(1.1 * maximum);
            spectrum->Draw(colour == 0 ? "hist" : "hist same");
            legend.AddEntry(spectrum, Form("Run %d, %.0f V/cm", run->run, run->driftField), "l");
            colour++;
        }
        legend.Draw();
        canvas.Print(outputFileName.c_str());
    }
    canvas.Print((outputFileName + "]").c_str());
    std::printf("Summary in %s\n", outputFileName.c_str());
}
