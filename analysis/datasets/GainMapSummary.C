// Summary of the gain map of a dataset processed by TRestDataSetGainMap (GainMap.yaml, 55Fe, or
// ../sources/GainMap.yaml, 37Ar; Dataset_<sample>_MM_GainMap.root, which stores the map):
// * the resolution of the first peak of the map before (calibrated with the whole readout,
//   <name>_EnergyNoSegmentation) and after the gain map (calibrated with the segment of each event,
//   <name>_Energy), fitted on the same events (those with a position) in ±window of the energy of the peak,
//   with the peak model and background of the map;
// * the rejected segments (few events, bad fits: calibrated with the whole readout, 0 in the map);
// * the relative gain of each segment (the position of the first peak over that of the whole readout: the
//   TH2D relativeGain_0 stored in the dataset, or computed from the stored spectra if the dataset is of a
//   rest-for-physics-toolkit without it), and the spectrum of each segment with its fit.
// A table on the screen and <output> (GainMapSummary_<sample>.pdf by default): 1. the relative gain of the
// segments; 2. the spectra before and after the map with their fits; 3. the spectra of the segments (pads as
// the readout: bottom left the lowest X and Y).
//   restRoot -l -b -q -e '.x IAXO/analysis/datasets/GainMapSummary.C+("Dataset_64_MM_GainMap.root")'
//   55Fe (its K-beta line above the peak: a narrower window):
//   restRoot -l -b -q -e '.x IAXO/analysis/datasets/GainMapSummary.C+("Dataset_344_MM_GainMap.root", 0.15)'
// name: that of the process in the configuration (gainMap).

#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TRestDataSet.h>
#include <TRestDataSetGainMap.h>
#include <TRestPeakFit.h>
#include <TStyle.h>
#include <TVirtualPad.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>

void GainMapSummary(const std::string& fileName, double window = 0.25, std::string output = "",
                    const std::string& name = "gainMap", int nBins = 200) {
    gStyle->SetOptStat(0);
    gStyle->SetPaintTextFormat(".2f");
    if (output.empty()) {
        std::string base = fileName.substr(fileName.find_last_of('/') + 1);
        base = base.substr(0, base.rfind(".root"));
        if (base.rfind("Dataset_", 0) == 0) base = base.substr(8);
        output = "GainMapSummary_" + base + ".pdf";
    }

    TRestDataSetGainMap gainMap;
    gainMap.ReadFromFile(fileName, name);
    TH1D* full = gainMap.GetFullSpectrum();
    if (!full || !gainMap.GetSegmentSpectrum(0, 0) || gainMap.fPeaks.empty()) {
        std::printf("No gain map '%s' in %s\n", name.c_str(), fileName.c_str());
        return;
    }
    const double energy = static_cast<double>(gainMap.fPeaks[0].fEnergy);  // keV
    const auto model = TRestPeakFit::ModelFromString(gainMap.fPeakModel);
    const auto background = TRestPeakFit::BackgroundFromString(gainMap.fBackground);

    // The resolution before and after the map, on the same events (with a position: after is finite)
    const std::string before = gainMap.GetEnergyNoSegmentationColumn(), after = gainMap.GetEnergyColumn();
    TRestDataSet dataSet(fileName);
    auto frame = dataSet.GetDataFrame().Filter("std::isfinite(double(" + after + "))");
    auto histoBefore = frame.Histo1D({"before", "", nBins, 0, 2 * energy}, before);
    auto histoAfter = frame.Histo1D({"after", "", nBins, 0, 2 * energy}, after);
    std::unique_ptr<TH1D> spectrumBefore(static_cast<TH1D*>(histoBefore->Clone("spectrumBefore")));
    std::unique_ptr<TH1D> spectrumAfter(static_cast<TH1D*>(histoAfter->Clone("spectrumAfter")));
    spectrumBefore->SetDirectory(nullptr);
    spectrumAfter->SetDirectory(nullptr);
    const double low = energy * (1 - window), high = energy * (1 + window);
    const auto peakBefore = TRestPeakFit::FitPeak(*spectrumBefore, low, high, "fit", model, background);
    const auto peakAfter = TRestPeakFit::FitPeak(*spectrumAfter, low, high, "fit", model, background);
    auto fwhmError = [](const TRestPeakFit::Peak& peak) {
        return peak.GetRelativeFWHM() * std::hypot(peak.sigmaError / peak.sigma, peak.meanError / peak.mean);
    };
    std::printf("Peak of %g keV, %.0f events with a position, fit in [%.2f, %.2f] keV:\n", energy,
                spectrumAfter->GetEntries(), low, high);
    std::printf("  %-28s %8s %8s %9s %7s %6s\n", "", "Mean", "Error", "FWHM(%)", "Error", "Valid");
    std::printf("  %-28s %8.3f %8.3f %9.2f %7.2f %6d\n", "Whole readout (no map)", peakBefore.mean,
                peakBefore.meanError, peakBefore.GetRelativeFWHM(), fwhmError(peakBefore), peakBefore.valid);
    std::printf("  %-28s %8.3f %8.3f %9.2f %7.2f %6d\n", "Gain map", peakAfter.mean, peakAfter.meanError,
                peakAfter.GetRelativeFWHM(), fwhmError(peakAfter), peakAfter.valid);

    // 1. The relative gain of the segments: stored in the dataset, or computed (DrawGainMap)
    TFile file(fileName.c_str());
    const std::string storedName = "RESTDataSetStore/TRestDataSetGainMap/" + name + "/relativeGain_0";
    auto* stored = file.Get<TH2D>(storedName.c_str());
    TCanvas mapCanvas("mapCanvas", "", 900, 800);
    if (stored) {
        stored->SetStats(false);
        stored->SetBarOffset(0.2);
        stored->Draw("colz text");
        mapCanvas.Print((output + "(").c_str());
    } else {
        gainMap.DrawGainMap(0, true, true);
        gPad->GetCanvas()->SetCanvasSize(900, 800);
        gPad->GetCanvas()->Print((output + "(").c_str());
    }

    // 2. The spectra before and after the map
    TCanvas spectraCanvas("spectraCanvas", "", 900, 700);
    spectrumBefore->SetTitle(Form("Peak of %g keV;Energy (keV);Counts", energy));
    spectrumBefore->SetLineColor(kRed + 1);
    spectrumAfter->SetLineColor(kBlue + 1);
    if (auto* fit = spectrumBefore->GetFunction("fit")) fit->SetLineColor(kRed + 1);
    if (auto* fit = spectrumAfter->GetFunction("fit")) fit->SetLineColor(kBlue + 1);
    spectrumBefore->SetMaximum(1.1 * std::max(spectrumBefore->GetMaximum(), spectrumAfter->GetMaximum()));
    spectrumBefore->Draw();
    spectrumAfter->Draw("same");
    TLegend legend(0.55, 0.7, 0.9, 0.88);
    legend.AddEntry(spectrumBefore.get(), Form("No map: FWHM %.1f %%", peakBefore.GetRelativeFWHM()), "l");
    legend.AddEntry(spectrumAfter.get(), Form("Gain map: FWHM %.1f %%", peakAfter.GetRelativeFWHM()), "l");
    legend.Draw();
    spectraCanvas.Print(output.c_str());

    // 3. The spectra of the segments (their titles carry the edges of the segments, for the table)
    TCanvas segmentsCanvas("segmentsCanvas", "", 2400, 2400);
    gainMap.DrawSpectrum(true, -1, &segmentsCanvas);
    segmentsCanvas.Print((output + ")").c_str());

    const double reference = TRestPeakFit::GetPeakMean(*full, "g0");
    std::printf("Segments (whole readout: peak %.0f, %.0f events), %zu rejected:\n", reference,
                full->GetEntries(), gainMap.fRejected.size());
    std::printf("%3s %3s %-42s %10s %8s %8s %s\n", "x", "y", "Segment (mm)", "Peak", "Gain", "Events",
                "Rejected (calibrated with the whole readout)");
    for (int i = 0; i < gainMap.GetNumberOfSegmentsX(); i++) {
        for (int j = 0; j < gainMap.GetNumberOfSegmentsY(); j++) {
            TH1D* spectrum = gainMap.GetSegmentSpectrum(i, j);
            if (!spectrum) continue;
            const std::string title = spectrum->GetTitle();
            const double peak = TRestPeakFit::GetPeakMean(*spectrum, "g0");
            std::string segment = title.substr(0, title.find(';'));
            segment = segment.substr(0, segment.find(" rejected"));
            const std::string rejection = gainMap.GetRejection(i, j);
            std::printf("%3d %3d %-42s %10.0f %8.3f %8.0f %s\n", i, j, segment.c_str(), peak,
                        peak / reference, spectrum->GetEntries(),
                        rejection.empty() ? "" : ("rejected: " + rejection).c_str());
        }
    }
    std::printf("Saved %s\n", output.c_str());
}
