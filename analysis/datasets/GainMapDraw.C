// Drawing of the gain map of a dataset processed by TRestDataSetGainMap (../datasets/GainMap.yaml, 55Fe, or
// ../sources/GainMap.yaml, 37Ar; the map is stored in the output dataset, Dataset_<sample>_MM_GainMap.root):
// a table on the screen (per segment: its edges, the position of the first peak, the gain relative to the
// whole readout and the events of its spectrum) and <output> (GainMapDraw_<sample>.pdf by default):
//   1. the relative gain of each segment (the position of the first peak over that of the whole readout);
//   2. the spectrum of each segment with its fit (pads as the readout: bottom left the lowest X and Y);
//   3. the spectrum of the whole readout with its fit.
//   restRoot -l -b -q -e '.x IAXO/analysis/datasets/GainMapDraw.C+("Dataset_64_MM_GainMap.root")'
// name: that of the process in the configuration (gainMap).

#include <TCanvas.h>
#include <TH1D.h>
#include <TRestDataSetGainMap.h>
#include <TRestPeakFit.h>
#include <TStyle.h>

#include <cstdio>
#include <string>

void GainMapDraw(const std::string& fileName, std::string output = "", const std::string& name = "gainMap") {
    gStyle->SetOptStat(0);
    gStyle->SetPaintTextFormat(".2f");
    if (output.empty()) {
        std::string base = fileName.substr(fileName.find_last_of('/') + 1);
        base = base.substr(0, base.rfind(".root"));
        if (base.rfind("Dataset_", 0) == 0) base = base.substr(8);
        output = "GainMapDraw_" + base + ".pdf";
    }

    TRestDataSetGainMap gainMap;
    gainMap.ReadFromFile(fileName, name);
    TH1D* full = gainMap.GetFullSpectrum();
    if (!full || !gainMap.GetSegmentSpectrum(0, 0)) {
        std::printf("No gain map '%s' in %s\n", name.c_str(), fileName.c_str());
        return;
    }

    gainMap.DrawGainMap(0, true, true);
    gPad->GetCanvas()->SetCanvasSize(900, 800);
    gPad->GetCanvas()->Print((output + "(").c_str());
    // The spectra drawn first: their titles carry the edges of the segments
    TCanvas spectra("spectra", "", 2400, 2400);
    gainMap.DrawSpectrum(true, -1, &spectra);
    spectra.Print(output.c_str());

    // The position of the first peak: the mean of its fit (g0), NaN without it
    const double reference = TRestPeakFit::GetPeakMean(*full, "g0");
    std::printf("Whole readout: peak %.0f, %.0f events\n", reference, full->GetEntries());
    std::printf("%3s %3s %-32s %10s %8s %8s\n", "x", "y", "Segment (mm)", "Peak", "Gain", "Events");
    for (int i = 0; i < gainMap.GetNumberOfSegmentsX(); i++) {
        for (int j = 0; j < gainMap.GetNumberOfSegmentsY(); j++) {
            TH1D* spectrum = gainMap.GetSegmentSpectrum(i, j);
            if (!spectrum) continue;
            const std::string title = spectrum->GetTitle();
            const double peak = TRestPeakFit::GetPeakMean(*spectrum, "g0");
            std::printf("%3d %3d %-32s %10.0f %8.3f %8.0f\n", i, j, title.substr(0, title.find(';')).c_str(),
                        peak, peak / reference, spectrum->GetEntries());
        }
    }

    TCanvas fullCanvas("full", "", 900, 700);
    gainMap.DrawFullSpectrum(true, -1, &fullCanvas);
    fullCanvas.Print((output + ")").c_str());
    std::printf("Saved %s\n", output.c_str());
}
