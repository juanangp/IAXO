// Evolution of the gain and of the resolution of IAXO-D1 in a calibration dataset (any: 55Fe, 37Ar, 83mKr;
// a dataset of one run or of several, Dataset_<sample>_MM.root or _Calibrated.root): the events of the main
// track within fiducialRadius of the centre are split in slices of hoursPerSlice; in each slice the peak of
// the observable of the calibration (ADC) is the maximum of its spectrum in [minADC, maxADC], fitted with a
// gaussian in ±window of it (a fraction). Saved in <output> (CalibrationEvolution_<sample>.pdf by default):
// the peak position (ADC) and its FWHM (%) against the time, the events per slice; a table on the screen.
//   restRoot -l -b -q -e \
//       '.x IAXO/analysis/datasets/CalibrationEvolution.C+("Dataset_344_MM_Calibrated.root")'
//   37Ar (r < 20 mm, slices of 2 h, ±25 %):
//   restRoot -l -b -q -e '.x IAXO/analysis/datasets/CalibrationEvolution.C+("Dataset_64_MM_Calibrated.root",
//       "trackAnalysis_MaxTrackEnergy", 300, 20000, 2, 20, 0.25)'
//   83mKr: "trackAnalysis_TotalEnergy", 300, 150000, ..., 0.15 (as ../sources/Calibration.yaml)
// A slice with fewer than minEvents in the window of the peak is skipped.

#include <TAxis.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TRestDataSet.h>
#include <TStyle.h>
#include <TTimeStamp.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

void CalibrationEvolution(const std::string& fileName,
                          const std::string& observable = "trackAnalysis_MaxTrackEnergy", double minADC = 300,
                          double maxADC = 50000, double hoursPerSlice = 1, double fiducialRadius = 10,
                          double window = 0.25, std::string output = "", int nBins = 200,
                          int minEvents = 100) {
    gStyle->SetOptStat(0);
    if (output.empty()) {
        std::string base = fileName.substr(fileName.find_last_of('/') + 1);
        base = base.substr(0, base.rfind(".root"));
        if (base.rfind("Dataset_", 0) == 0) base = base.substr(8);
        output = "CalibrationEvolution_" + base + ".pdf";
    }

    TRestDataSet dataSet(fileName);
    const std::string radius2 = "trackAnalysis_MaxTrack_XZ_MeanX * trackAnalysis_MaxTrack_XZ_MeanX + "
                                "trackAnalysis_MaxTrack_YZ_MeanY * trackAnalysis_MaxTrack_YZ_MeanY";
    auto frame = dataSet.GetDataFrame()
                     .Filter(radius2 + " < " + std::to_string(fiducialRadius * fiducialRadius))
                     .Define("evolutionTime", "double(timeSeconds) + 1e-9 * timeNanoSecs")
                     .Define("evolutionAmplitude", "double(" + observable + ")");
    auto times = frame.Take<double>("evolutionTime");
    auto amplitudes = frame.Take<double>("evolutionAmplitude");
    if (times->empty()) {
        std::printf("No events in r < %g mm in %s\n", fiducialRadius, fileName.c_str());
        return;
    }
    const double start = *std::min_element(times->begin(), times->end());
    const double end = *std::max_element(times->begin(), times->end());
    const double slice = hoursPerSlice * 3600;
    const int nSlices = std::max(1, static_cast<int>(std::ceil((end - start) / slice)));
    std::vector<TH1D> spectra;
    for (int i = 0; i < nSlices; i++) {
        spectra.emplace_back(Form("slice%d", i), "", nBins, minADC, maxADC);
        spectra.back().SetDirectory(nullptr);
    }
    for (size_t n = 0; n < times->size(); n++) {
        const int i = std::min(nSlices - 1, static_cast<int>(((*times)[n] - start) / slice));
        spectra[i].Fill((*amplitudes)[n]);
    }

    TGraphErrors position, fwhm;
    TGraph events;
    std::printf("%6s %22s %8s %16s %8s\n", "Slice", "Centre (UTC)", "Events", "Peak (ADC)", "FWHM(%)");
    for (int i = 0; i < nSlices; i++) {
        TH1D& spectrum = spectra[i];
        const double centre = start + (i + 0.5) * slice;
        const double maximum = spectrum.GetXaxis()->GetBinCenter(spectrum.GetMaximumBin());
        const double low = maximum * (1 - window), high = maximum * (1 + window);
        const double inPeak = spectrum.Integral(spectrum.FindBin(low), spectrum.FindBin(high));
        events.SetPoint(events.GetN(), centre, spectrum.GetEntries());
        if (inPeak < minEvents) continue;
        TF1 gauss("gauss", "gaus", low, high);
        gauss.SetParameters(spectrum.GetMaximum(), maximum, maximum * window / 2);
        if (spectrum.Fit(&gauss, "QRN") != 0) continue;
        const double mean = gauss.GetParameter(1), sigma = std::abs(gauss.GetParameter(2));
        const double resolution = 100 * 2.3548 * sigma / mean;
        const double resolutionError =
            resolution * std::hypot(gauss.GetParError(2) / sigma, gauss.GetParError(1) / mean);
        const int n = position.GetN();
        position.SetPoint(n, centre, mean);
        position.SetPointError(n, slice / 2, gauss.GetParError(1));
        fwhm.SetPoint(n, centre, resolution);
        fwhm.SetPointError(n, slice / 2, resolutionError);
        const TTimeStamp date(static_cast<time_t>(centre), 0);
        std::printf("%6d %22s %8.0f %9.0f +- %4.0f %8.1f\n", i, date.AsString("s"), spectrum.GetEntries(),
                    mean, gauss.GetParError(1), resolution);
    }

    TCanvas canvas("canvas", "", 1500, 500);
    canvas.Divide(3, 1);
    auto timeAxis = [](TGraph& graph) {
        graph.SetMarkerStyle(20);
        graph.Draw("AP");
        graph.GetXaxis()->SetTimeDisplay(1);
        graph.GetXaxis()->SetTimeFormat("#splitline{%d/%m}{%H:%M}%F1970-01-01 00:00:00");
        graph.GetXaxis()->SetLabelOffset(0.02);
    };
    canvas.cd(1);
    position.SetTitle(Form("Peak position (r < %g mm);Date/time;Peak (ADC)", fiducialRadius));
    timeAxis(position);
    canvas.cd(2);
    fwhm.SetTitle("Resolution;Date/time;FWHM (%)");
    timeAxis(fwhm);
    canvas.cd(3);
    events.SetTitle(Form("Events per slice of %g h;Date/time;Events", hoursPerSlice));
    timeAxis(events);
    canvas.Print(output.c_str());
    std::printf("Saved %s\n", output.c_str());
}
