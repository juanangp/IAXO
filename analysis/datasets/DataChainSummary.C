// Summary of the datasets of the data of IAXO-D1 by campaigns (../DataChain.sh): for each campaign
// (Dataset_Calibration<N>-Vetoes_Calibrated.root and its background, <N> the first calibration run), the
// calibration (55Fe peak of the main track in ADC and in keV, resolution, the gain and the resolution of each
// file of the calibration in time) and the background after each BDT (Selection.yaml): that of the Micromegas
// and the vetoes (TMVA.yaml, datasets <sample>-Vetoes) and that of the Micromegas alone (TMVA.yaml
// vetoes=false, datasets <sample>-Vetoes-MMBDT, as for the simulations), without and with the simple veto cut
// (no veto peak at the trigger, cuts.yaml:vetoes), in the fiducial regions r < 1 cm and r < 2 cm and in the
// energy windows 1-7 keV and 1-10 keV: tables (campaigns, calibration files, efficiency of each selection on
// the calibration at the 55Fe peak, where the cut of the BDT is set at 80 %, and at the argon escape peak,
// ~3 keV, background) and DataChainSummary.pdf, with
//   1. the calibrated spectra of the calibrations (r < 1 cm, normalized), one per campaign;
//   2. the 55Fe peak in ADC (the gain) and its FWHM of each file of the calibrations against time;
//   3. for each BDT, the background spectra after it in each fiducial region, without and with the veto cut
//      (rate, all the campaigns and their sum);
//   4. the rate of each campaign in each energy window and fiducial region: the BDT with the vetoes, and the
//      BDT of the Micromegas with the veto cut;
//   5. the hitmaps (position of the main track) of all the runs: the calibrations (all their events), the
//      background before the BDTs and the events left by the BDT with the vetoes and by the BDT of the
//      Micromegas with the veto cut (in the widest energy window, a colour per campaign), with the fiducial
//      rings.
// Launched in the folder of the datasets (<output dir>/datasets of DataChain.sh):
//   restRoot -l -b -q -e '.x <IAXO>/analysis/datasets/DataChainSummary.C+'
//   restRoot -l -b -q -e '.x <IAXO>/analysis/datasets/DataChainSummary.C+("/scratch/iaxo-d1/datasets")'
// The fiducial region is the position of the main track (its mean in the XZ and YZ projections, the centre of
// the readout at 0), as cuts.yaml:fiducial; the calibration peak in 4-8 keV; the rates over the area of the
// fiducial region (pi r^2) and the time of the runs (sum of their lengths). A BDT whose datasets are missing
// is left out.

#include <ROOT/RDataFrame.hxx>
#include <TAxis.h>
#include <TEllipse.h>
#include <TGraph.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TList.h>
#include <TMath.h>
#include <TRestDataSet.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace {

// The BDTs (the suffix of their datasets and a short name: MM+V with the observables of the Micromegas and
// of the vetoes, MM with those of the Micromegas only), the fiducial regions of the background (radius, mm)
// and the energy windows (keV)
const std::array<std::pair<std::string, std::string>, 2> kBDTs = {
    {{"-Vetoes", "BDT MM+V"}, {"-Vetoes-MMBDT", "BDT MM"}}};
// The name of a selection: a BDT without (v = 0) or with (v = 1) the veto cut
std::string SelectionName(size_t b, int v) { return kBDTs[b].second + (v == 0 ? "" : ", veto cut"); }
constexpr std::array<double, 2> kRadii = {10, 20};
constexpr std::array<std::pair<double, double>, 2> kWindows = {{{1, 7}, {1, 10}}};
constexpr double kBinWidth = 0.5;  // keV, the background spectra
// The selections compared on the rate and hitmap pages: (BDT, veto cut), the BDT with the vetoes and the BDT
// of the Micromegas with the veto cut
const std::array<std::pair<size_t, int>, 2> kSeries = {{{0, 0}, {1, 1}}};
// The hitmaps: the readout (mm), bins of 0.5 mm
constexpr double kReadoutHalfSize = 30;
constexpr int kHitmapBins = 120;
const char* kPositionX = "double(trackAnalysis_MaxTrack_XZ_MeanX)";
const char* kPositionY = "double(trackAnalysis_MaxTrack_YZ_MeanY)";
const char* kRadius2 =
    "trackAnalysis_MaxTrack_XZ_MeanX * trackAnalysis_MaxTrack_XZ_MeanX + "
    "trackAnalysis_MaxTrack_YZ_MeanY * trackAnalysis_MaxTrack_YZ_MeanY";
const char* kPeak = "calib_Energy > 4 && calib_Energy < 8";
// The peaks of the calibration where the efficiency of the selections is measured: the 55Fe peak (where the
// cut of the BDT is set) and the escape peak of argon (5.9 - 2.96 keV), in keV
constexpr std::array<std::pair<double, double>, 2> kEfficiencyWindows = {{{4, 8}, {2.5, 3.5}}};
const std::array<const char*, 2> kEfficiencyNames = {"5.9 keV", "3 keV"};
const char* kNoVeto = "vetoPeaksTrigger == 0";
const std::vector<int> kColors = {kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2,
                                  kViolet + 1, kGray + 2, kYellow + 3, kPink + 1};

std::string Fiducial(double radius) {
    return std::string(kRadius2) + " < " + std::to_string(radius * radius);
}
double AreaCm2(double radius) { return TMath::Pi() * radius * radius / 100; }

// Counts in a window and region, the rate (counts / keV / cm2 / s) and its 68 % Poisson interval
struct Counts {
    double counts = 0, rate = 0, low = 0, high = 0;
};

Counts MakeCounts(double counts, double seconds, double area, double width) {
    Counts c;
    c.counts = counts;
    if (seconds <= 0) return c;
    const double scale = 1 / (seconds * area * width);
    c.rate = counts * scale;
    c.low = (counts > 0 ? 0.5 * TMath::ChisquareQuantile(0.1587, 2 * counts) : 0) * scale;
    c.high = 0.5 * TMath::ChisquareQuantile(0.8413, 2 * counts + 2) * scale;
    return c;
}

// A file of a calibration: its run, start (unix seconds), length (s), events in r < 1 cm, 55Fe peak in ADC
// (with its error) and FWHM (%)
struct CalibrationFile {
    int run = 0, subRun = 0;
    double start = 0, seconds = 0;
    long long events = 0;
    double peak = NAN, peakError = NAN, fwhm = NAN;
};

// Efficiency of a selection on the calibration in a window: the events left by the background under the peak
// (that of the background dataset scaled by time) subtracted
struct Efficiency {
    double total = 0, passed = 0;  // net counts
    double Value() const { return total > 0 ? passed / total : NAN; }
    double Error() const {
        const double e = Value();
        return total > 0 ? std::sqrt(std::max(0.0, e * (1 - e) / total)) : NAN;
    }
};

struct Campaign {
    std::string name;
    std::vector<CalibrationFile> files;
    double calibrationHours = 0, backgroundHours = 0;
    long long calibrationEntries = 0;
    double peakADC = 0, peakEnergy = 0, fwhm = 0;
    double bdtCut[2] = {NAN, NAN};  // [BDT]
    bool selected[2] = {false, false};
    Efficiency efficiency[2][2][2];  // [BDT][veto cut][window of kEfficiencyWindows]
    Counts counts[2][2][2][2];               // [BDT][radius][window][veto cut]
    std::unique_ptr<TH1D> spectra[2][2][2];  // [BDT][radius][veto cut], rate per keV and cm2
    std::unique_ptr<TH1D> calibrationSpectrum;
    // Hitmaps: the calibration, the background before the BDTs (widest window), and the positions of the
    // events left by each selection of kSeries (widest window)
    std::unique_ptr<TH2D> calibrationHitmap, backgroundHitmap;
    std::vector<double> selectedX[2], selectedY[2];
};

// A pad of 600 x 400 pixels (2 x 2 on the canvas) with a square frame, room for the palette
void SquareFrame() {
    gPad->SetTopMargin(0.1);
    gPad->SetBottomMargin(0.12);
    gPad->SetLeftMargin(0.2);
    gPad->SetRightMargin(0.28);
}

// The fiducial rings (kRadii) on the current pad, kept in keep
void DrawRings(std::vector<std::unique_ptr<TObject>>& keep) {
    for (double radius : kRadii) {
        auto ring = std::make_unique<TEllipse>(0, 0, radius, radius);
        ring->SetFillStyle(0);
        ring->SetLineColor(kBlack);
        ring->SetLineStyle(2);
        ring->SetLineWidth(2);
        ring->Draw();
        auto label = std::make_unique<TLatex>(0.75 * radius, 0.75 * radius, Form("%.0f cm", radius / 10));
        label->SetTextSize(0.045);
        label->Draw();
        keep.push_back(std::move(ring));
        keep.push_back(std::move(label));
    }
}

// An empty frame of the readout for the positions of the events
TH2D* HitmapFrame(const std::string& name, const std::string& title) {
    auto frame = new TH2D(name.c_str(), (title + ";X (mm);Y (mm)").c_str(), 1, -kReadoutHalfSize,
                          kReadoutHalfSize, 1, -kReadoutHalfSize, kReadoutHalfSize);
    frame->SetDirectory(nullptr);
    return frame;
}

std::string Date(double unixSeconds) {
    const std::time_t t = static_cast<std::time_t>(unixSeconds);
    char text[32];
    std::strftime(text, sizeof(text), "%Y-%m-%d %H:%M", std::gmtime(&t));
    return text;
}

// A cell of the background tables: the counts and the rate with its statistical error (sqrt of the counts);
// without counts, the 68 % upper limit of the rate
std::string Cell(const Counts& k) {
    if (k.counts > 0) return Form("%.0f  %.2e +- %.1e", k.counts, k.rate, k.rate / std::sqrt(k.counts));
    return Form("0  < %.1e", k.high);
}

bool Exists(const std::string& fileName) { return !gSystem->AccessPathName(fileName.c_str()); }

// Gaussian fit around the maximum of a histogram within [lo, hi]: the mean and the sigma
std::pair<double, double> FitPeak(TH1D& h, double lo, double hi) {
    h.GetXaxis()->SetRangeUser(lo, hi);
    const double x = h.GetBinCenter(h.GetMaximumBin());
    const double maximum = h.GetMaximum();
    h.GetXaxis()->SetRange(0, 0);
    if (maximum <= 0) return {NAN, NAN};
    TF1 peak("peak", "gaus", 0.85 * x, 1.15 * x);
    peak.SetParameters(maximum, x, 0.08 * x);
    h.Fit(&peak, "QN0R");
    return {peak.GetParameter(1), std::abs(peak.GetParameter(2))};
}

// The cut of a BDT: the score of the 80 % of its calibration (r < 1 cm, 4-8 keV) with the highest
double BDTCut(const std::string& tmvaFile) {
    TRestDataSet tmva(tmvaFile);
    auto scores = tmva.GetDataFrame()
                      .Filter(Fiducial(kRadii[0]))
                      .Filter(kPeak)
                      .Define("score", "double(bdt_score)")
                      .Take<double>("score");
    std::vector<double> values = *scores;
    if (values.empty()) return NAN;
    std::sort(values.begin(), values.end());
    return values[static_cast<size_t>(0.2 * (values.size() - 1))];
}

// Counts in r < 1 cm of a dataset with a BDT score in each window of kEfficiencyWindows: all, and passing the
// cut of the BDT without and with the veto cut: [window][veto cut][all, passed]
using WindowCounts = std::array<std::array<std::array<double, 2>, 2>, 2>;
WindowCounts CountWindows(const std::string& tmvaFile, double cut) {
    WindowCounts result{};
    TRestDataSet tmva(tmvaFile);
    auto fiducial = tmva.GetDataFrame().Filter(Fiducial(kRadii[0])).Define("score", "double(bdt_score)");
    ROOT::RDF::RResultPtr<ULong64_t> counts[2][2][2];
    for (size_t w = 0; w < kEfficiencyWindows.size(); w++) {
        auto window = fiducial.Filter("calib_Energy > " + std::to_string(kEfficiencyWindows[w].first) +
                                      " && calib_Energy < " + std::to_string(kEfficiencyWindows[w].second));
        // All the events of the window (the efficiency of the veto cut included in that of the selection)
        counts[w][0][0] = window.Count();
        counts[w][1][0] = counts[w][0][0];
        auto passed = window.Filter("score >= " + std::to_string(cut));
        counts[w][0][1] = passed.Count();
        counts[w][1][1] = passed.Filter(kNoVeto).Count();
    }
    for (size_t w = 0; w < 2; w++) {
        for (int v = 0; v < 2; v++) {
            for (int k = 0; k < 2; k++) result[w][v][k] = *counts[w][v][k];
        }
    }
    return result;
}

// The campaigns of the folder: the names <N> of Dataset_Calibration<N>-Vetoes_Calibrated.root
std::vector<std::string> FindCampaigns(const std::string& directory) {
    const std::string prefix = "Dataset_Calibration", suffix = "-Vetoes_Calibrated.root";
    std::vector<std::string> names;
    TSystemDirectory folder("datasets", directory.c_str());
    std::unique_ptr<TList> files(folder.GetListOfFiles());
    if (!files) return names;
    for (auto object : *files) {
        const std::string file = object->GetName();
        if (file.size() <= prefix.size() + suffix.size() || file.rfind(prefix, 0) != 0) continue;
        if (file.compare(file.size() - suffix.size(), suffix.size(), suffix) != 0) continue;
        names.push_back(file.substr(prefix.size(), file.size() - prefix.size() - suffix.size()));
    }
    std::stable_sort(names.begin(), names.end(), [](const std::string& a, const std::string& b) {
        return a.size() != b.size() ? a.size() < b.size() : a < b;
    });
    return names;
}

}  // namespace

void DataChainSummary(const std::string& directory = ".",
                      const std::string& outputFileName = "DataChainSummary.pdf") {
    gStyle->SetOptStat(0);
    const auto names = FindCampaigns(directory);
    if (names.empty()) {
        std::printf("No Dataset_Calibration<N>-Vetoes_Calibrated.root in %s\n", directory.c_str());
        return;
    }
    std::vector<Campaign> campaigns;
    // The 55Fe peak in ADC of each file of the calibrations, per campaign: time (unix seconds), peak, error
    std::vector<std::unique_ptr<TGraphErrors>> gains;
    // The FWHM (%) of the 55Fe peak of each file of the calibrations, per campaign
    std::vector<std::unique_ptr<TGraph>> resolutions;
    const int nBins = static_cast<int>(14 / kBinWidth);

    for (size_t c = 0; c < names.size(); c++) {
        Campaign campaign;
        campaign.name = names[c];
        const std::string base = directory + "/Dataset_";
        const std::string calibrationFile = base + "Calibration" + campaign.name + "-Vetoes_Calibrated.root";
        const std::string backgroundFile = base + "Background" + campaign.name + "-Vetoes_Calibrated.root";

        // Calibration: the peak in ADC and in keV in the fiducial region r < 1 cm, the gain of each file
        auto gain = std::make_unique<TGraphErrors>();
        auto resolution = std::make_unique<TGraph>();
        {
            TRestDataSet calibration(calibrationFile);
            campaign.calibrationHours = calibration.GetTotalTime() / 3600;
            auto fiducial = calibration.GetDataFrame().Filter(Fiducial(kRadii[0]));
            auto entries = calibration.GetDataFrame().Count();
            auto raw = fiducial.Histo1D({"raw", "", 400, 0, 20000}, "trackAnalysis_MaxTrackEnergy");
            auto energy = fiducial.Histo1D({"energy", "", 280, 0, 14}, "calib_Energy");
            auto hitmap = calibration.GetDataFrame()
                              .Define("x", kPositionX)
                              .Define("y", kPositionY)
                              .Histo2D({"calHitmap", "", kHitmapBins, -kReadoutHalfSize, kReadoutHalfSize,
                                        kHitmapBins, -kReadoutHalfSize, kReadoutHalfSize},
                                       "x", "y");
            const auto& runs = calibration.GetRuns();
            std::vector<ROOT::RDF::RResultPtr<TH1D>> perRun;
            for (size_t i = 0; i < runs.size(); i++) {
                perRun.push_back(fiducial.Filter("runIndex == " + std::to_string(i))
                                     .Histo1D({"run", "", 400, 0, 20000}, "trackAnalysis_MaxTrackEnergy"));
            }
            campaign.calibrationEntries = *entries;
            campaign.peakADC = FitPeak(*raw, 0, 20000).first;
            const auto [mean, sigma] = FitPeak(*energy, 4, 8);
            campaign.peakEnergy = mean;
            campaign.fwhm = 2.355 * sigma / mean * 100;
            auto spectrum = static_cast<TH1D*>(energy->Clone(("cal" + campaign.name).c_str()));
            campaign.calibrationSpectrum.reset(spectrum);
            spectrum->SetDirectory(nullptr);
            if (spectrum->Integral() > 0) spectrum->Scale(1 / spectrum->Integral());
            const std::string hitmapName = "calHitmap" + campaign.name;
            campaign.calibrationHitmap.reset(static_cast<TH2D*>(hitmap->Clone(hitmapName.c_str())));
            campaign.calibrationHitmap->SetDirectory(nullptr);
            for (size_t i = 0; i < runs.size(); i++) {
                CalibrationFile file;
                file.run = runs[i].run->GetRunNumber();
                file.subRun = runs[i].run->GetSubRunNumber();
                file.start = runs[i].run->GetStartTime();
                file.seconds = runs[i].run->GetEndTime() - runs[i].run->GetStartTime();
                file.events = static_cast<long long>(perRun[i]->GetEntries());
                if (file.events >= 100) {
                    const auto [peak, width] = FitPeak(*perRun[i], 0, 20000);
                    file.peak = peak;
                    file.peakError = width / std::sqrt(file.events);
                    file.fwhm = 2.355 * width / peak * 100;
                    const int n = gain->GetN();
                    gain->SetPoint(n, file.start + file.seconds / 2, peak);
                    gain->SetPointError(n, 0, file.peakError);
                    resolution->SetPoint(n, file.start + file.seconds / 2, file.fwhm);
                }
                campaign.files.push_back(file);
            }
        }
        gains.push_back(std::move(gain));
        resolutions.push_back(std::move(resolution));
        // The time of the background (of the runs, the same in the selected datasets) and its hitmap before
        // the BDTs in the widest energy window
        const std::string widest = "calib_Energy > " + std::to_string(kWindows.back().first) +
                                   " && calib_Energy < " + std::to_string(kWindows.back().second);
        double seconds = 0;
        if (Exists(backgroundFile)) {
            TRestDataSet background(backgroundFile);
            seconds = background.GetTotalTime();
            auto hitmap = background.GetDataFrame()
                              .Filter(widest)
                              .Define("x", kPositionX)
                              .Define("y", kPositionY)
                              .Histo2D({"bkgHitmap", "", kHitmapBins, -kReadoutHalfSize, kReadoutHalfSize,
                                        kHitmapBins, -kReadoutHalfSize, kReadoutHalfSize},
                                       "x", "y");
            const std::string hitmapName = "bkgHitmap" + campaign.name;
            campaign.backgroundHitmap.reset(static_cast<TH2D*>(hitmap->Clone(hitmapName.c_str())));
            campaign.backgroundHitmap->SetDirectory(nullptr);
        }
        campaign.backgroundHours = seconds / 3600;

        // Each BDT: its cut, and the background after it, counts in each region and window, without and with
        // the veto cut, and the spectra of each region
        for (size_t b = 0; b < kBDTs.size(); b++) {
            const std::string tmvaFile = base + "Calibration" + campaign.name + kBDTs[b].first + "_TMVA.root";
            const std::string selectedFile =
                base + "Background" + campaign.name + kBDTs[b].first + "_Selected.root";
            if (Exists(tmvaFile)) campaign.bdtCut[b] = BDTCut(tmvaFile);
            // Efficiency on the calibration at its peaks, the background under them subtracted (the
            // background classified by the same BDT, scaled by the time of the calibration)
            if (!std::isnan(campaign.bdtCut[b])) {
                const auto cal = CountWindows(tmvaFile, campaign.bdtCut[b]);
                const std::string bkgTmva =
                    base + "Background" + campaign.name + kBDTs[b].first + "_TMVA.root";
                WindowCounts bkg{};
                double scale = 0;
                if (Exists(bkgTmva) && seconds > 0) {
                    bkg = CountWindows(bkgTmva, campaign.bdtCut[b]);
                    scale = campaign.calibrationHours * 3600 / seconds;
                }
                for (int v = 0; v < 2; v++) {
                    for (size_t w = 0; w < kEfficiencyWindows.size(); w++) {
                        campaign.efficiency[b][v][w].total = cal[w][v][0] - scale * bkg[w][v][0];
                        campaign.efficiency[b][v][w].passed = cal[w][v][1] - scale * bkg[w][v][1];
                    }
                }
            }
            if (!Exists(selectedFile)) continue;
            campaign.selected[b] = true;
            TRestDataSet selected(selectedFile);
            auto frame = selected.GetDataFrame();
            ROOT::RDF::RResultPtr<ULong64_t> counts[2][2][2];
            ROOT::RDF::RResultPtr<TH1D> spectra[2][2];
            // The positions of the events left by the selections of kSeries with this BDT (widest window)
            ROOT::RDF::RResultPtr<std::vector<double>> positions[2][2];  // [series][x, y]
            for (size_t s = 0; s < kSeries.size(); s++) {
                if (kSeries[s].first != b) continue;
                auto left = frame.Filter(widest)
                                .Filter(kSeries[s].second == 0 ? "true" : kNoVeto)
                                .Define("x", kPositionX)
                                .Define("y", kPositionY);
                positions[s][0] = left.Take<double>("x");
                positions[s][1] = left.Take<double>("y");
            }
            for (size_t r = 0; r < kRadii.size(); r++) {
                auto region = frame.Filter(Fiducial(kRadii[r]));
                auto regionVeto = region.Filter(kNoVeto);
                spectra[r][0] = region.Histo1D({"s", "", nBins, 0, 14}, "calib_Energy");
                spectra[r][1] = regionVeto.Histo1D({"v", "", nBins, 0, 14}, "calib_Energy");
                for (size_t w = 0; w < kWindows.size(); w++) {
                    const std::string window = "calib_Energy > " + std::to_string(kWindows[w].first) +
                                               " && calib_Energy < " + std::to_string(kWindows[w].second);
                    counts[r][w][0] = region.Filter(window).Count();
                    counts[r][w][1] = regionVeto.Filter(window).Count();
                }
            }
            for (size_t s = 0; s < kSeries.size(); s++) {
                if (kSeries[s].first != b) continue;
                campaign.selectedX[s] = *positions[s][0];
                campaign.selectedY[s] = *positions[s][1];
            }
            for (size_t r = 0; r < kRadii.size(); r++) {
                const double area = AreaCm2(kRadii[r]);
                for (size_t w = 0; w < kWindows.size(); w++) {
                    const double width = kWindows[w].second - kWindows[w].first;
                    for (int v = 0; v < 2; v++) {
                        campaign.counts[b][r][w][v] = MakeCounts(*counts[r][w][v], seconds, area, width);
                    }
                }
                for (int v = 0; v < 2; v++) {
                    const std::string name = Form("bkg%s_%zu_%zu_%d", names[c].c_str(), b, r, v);
                    auto h = static_cast<TH1D*>(spectra[r][v]->Clone(name.c_str()));
                    h->SetDirectory(nullptr);
                    h->Sumw2();
                    if (seconds > 0) h->Scale(1 / (seconds * area * kBinWidth));
                    campaign.spectra[b][r][v].reset(h);
                }
            }
        }
        campaigns.push_back(std::move(campaign));
    }

    // Tables
    const std::string folder = directory == "." ? gSystem->WorkingDirectory() : directory;
    std::printf("\nCalibrations of %s (r < 1 cm); BDT cuts at 80 %% of the calibration\n", folder.c_str());
    std::printf("Gain RMS: the spread of the 55Fe peak in ADC of the files of the calibration\n");
    std::printf("%-9s %7s %8s %5s %8s %8s %7s %6s %12s %12s %7s\n", "Campaign", "Cal h", "Cal ev", "Files",
                "Peak ADC", "Gain RMS", "E keV", "FWHM%", "Cut BDT MM+V", "Cut BDT MM", "Bkg h");
    for (const auto& c : campaigns) {
        double sum = 0, sum2 = 0;
        int n = 0;
        for (const auto& f : c.files) {
            if (std::isnan(f.peak)) continue;
            sum += f.peak;
            sum2 += f.peak * f.peak;
            n++;
        }
        const double mean = n > 0 ? sum / n : NAN;
        const double rms = n > 1 ? std::sqrt(std::max(0.0, sum2 / n - mean * mean)) / mean * 100 : NAN;
        std::printf("%-9s %7.1f %8lld %5zu %8.0f %8s %7.2f %6.1f %12.3f %12.3f %7.1f\n", c.name.c_str(),
                    c.calibrationHours, c.calibrationEntries, c.files.size(), c.peakADC,
                    std::isnan(rms) ? "-" : Form("%.1f%%", rms), c.peakEnergy, c.fwhm, c.bdtCut[0],
                    c.bdtCut[1], c.backgroundHours);
    }

    // Each file of the calibrations: the 55Fe peak of the main track in r < 1 cm (ADC) and its FWHM
    std::printf("\nCalibration files (r < 1 cm; start in UTC; - fewer than 100 events)\n");
    std::printf("%-9s %6s %4s %16s %6s %7s %9s %6s\n", "Campaign", "Run", "Sub", "Start", "Hours", "Events",
                "Peak ADC", "FWHM%");
    for (const auto& c : campaigns) {
        for (const auto& f : c.files) {
            std::printf("%-9s %6d %4d %16s %6.2f %7lld", c.name.c_str(), f.run, f.subRun,
                        Date(f.start).c_str(), f.seconds / 3600, f.events);
            if (std::isnan(f.peak)) {
                std::printf(" %9s %6s\n", "-", "-");
            } else {
                std::printf(" %9.0f %6.1f\n", f.peak, f.fwhm);
            }
        }
    }

    // Efficiency of each selection on the calibration at its two peaks
    std::printf("\nEfficiency (%%) of the selections on the calibration (r < 1 cm), at the 55Fe peak "
                "(4-8 keV, where the\ncut of the BDT is set at 80 %%) and at the argon escape peak (2.5-3.5 "
                "keV); the background under the\npeaks (the background classified by the same BDT, scaled by "
                "time) subtracted; binomial errors\n");
    std::printf("%-9s", "");
    for (size_t b = 0; b < kBDTs.size(); b++) {
        for (int v = 0; v < 2; v++) std::printf(" %-25s", SelectionName(b, v).c_str());
    }
    std::printf("\n%-9s", "Campaign");
    for (size_t i = 0; i < 2 * kBDTs.size(); i++) {
        std::printf(" %12s %12s", kEfficiencyNames[0], kEfficiencyNames[1]);
    }
    std::printf("\n");
    auto efficiencyCell = [](const Efficiency& e) -> std::string {
        if (std::isnan(e.Value())) return "-";
        return Form("%.1f +- %.1f", 100 * e.Value(), 100 * e.Error());
    };
    Efficiency allEfficiencies[2][2][2];
    for (const auto& c : campaigns) {
        std::printf("%-9s", c.name.c_str());
        for (size_t b = 0; b < kBDTs.size(); b++) {
            for (int v = 0; v < 2; v++) {
                for (size_t w = 0; w < kEfficiencyWindows.size(); w++) {
                    const auto& e = c.efficiency[b][v][w];
                    std::printf(" %12s", efficiencyCell(e).c_str());
                    allEfficiencies[b][v][w].total += e.total;
                    allEfficiencies[b][v][w].passed += e.passed;
                }
            }
        }
        std::printf("\n");
    }
    std::printf("%-9s", "All");
    for (size_t b = 0; b < kBDTs.size(); b++) {
        for (int v = 0; v < 2; v++) {
            for (size_t w = 0; w < kEfficiencyWindows.size(); w++) {
                std::printf(" %12s", efficiencyCell(allEfficiencies[b][v][w]).c_str());
            }
        }
    }
    std::printf("\n");

    // Background: a table per fiducial region and energy window, a column per selection (counts and rate)
    std::printf("\nBackground selections (each BDT trained per campaign, cut at 80 %% of its calibration "
                "at the 55Fe\npeak; efficiencies in the table above):\n"
                "  BDT MM+V            BDT of the observables of the Micromegas and of the vetoes\n"
                "  BDT MM              BDT of the observables of the Micromegas only\n"
                "  ..., veto cut       and no veto peak at the trigger (vetoPeaksTrigger == 0)\n"
                "Each cell: counts and rate (c/keV/cm2/s) +- its statistical error (sqrt of the counts);\n"
                "without counts, < the 68 %% upper limit; - the selection is missing (no "
                "Dataset_Background<N><suffix>_Selected.root)\n");
    for (size_t r = 0; r < kRadii.size(); r++) {
        for (size_t w = 0; w < kWindows.size(); w++) {
            const double area = AreaCm2(kRadii[r]);
            const double width = kWindows[w].second - kWindows[w].first;
            std::printf("\nBackground in r < %.0f cm (%.2f cm2), %.0f-%.0f keV\n", kRadii[r] / 10, area,
                        kWindows[w].first, kWindows[w].second);
            std::printf("%-9s %7s", "Campaign", "Bkg h");
            for (size_t b = 0; b < kBDTs.size(); b++) {
                for (int v = 0; v < 2; v++) std::printf(" %26s", SelectionName(b, v).c_str());
            }
            std::printf("\n");
            double totals[2][2] = {}, seconds[2] = {}, hours = 0;
            for (const auto& c : campaigns) {
                std::printf("%-9s %7.1f", c.name.c_str(), c.backgroundHours);
                if (c.backgroundHours <= 0) {
                    std::printf("  no background (Dataset_Background%s-Vetoes_Calibrated.root)\n",
                                c.name.c_str());
                    continue;
                }
                hours += c.backgroundHours;
                for (size_t b = 0; b < kBDTs.size(); b++) {
                    if (c.selected[b]) seconds[b] += c.backgroundHours * 3600;
                    for (int v = 0; v < 2; v++) {
                        if (!c.selected[b]) {
                            std::printf(" %26s", "-");
                            continue;
                        }
                        const auto& k = c.counts[b][r][w][v];
                        std::printf(" %26s", Cell(k).c_str());
                        totals[b][v] += k.counts;
                    }
                }
                std::printf("\n");
            }
            // All the campaigns with each selection
            std::printf("%-9s %7.1f", "All", hours);
            for (size_t b = 0; b < kBDTs.size(); b++) {
                for (int v = 0; v < 2; v++) {
                    const auto t = MakeCounts(totals[b][v], seconds[b], area, width);
                    std::printf(" %26s", seconds[b] > 0 ? Cell(t).c_str() : "-");
                }
            }
            std::printf("\n");
        }
    }

    // Plots
    TCanvas canvas("summary", "IAXO-D1 campaigns", 1200, 800);
    canvas.Print((outputFileName + "[").c_str());
    std::vector<std::unique_ptr<TObject>> keep;  // objects drawn on the current page

    // 1. Calibration spectra
    canvas.Clear();
    auto calibrationLegend = std::make_unique<TLegend>(0.12, 0.55, 0.42, 0.88);
    bool first = true;
    for (size_t c = 0; c < campaigns.size(); c++) {
        auto h = campaigns[c].calibrationSpectrum.get();
        h->SetTitle("Calibrations (r < 1 cm);Energy (keV);Fraction of the events");
        h->SetLineColor(kColors[c % kColors.size()]);
        h->Draw(first ? "hist" : "hist same");
        first = false;
        calibrationLegend->AddEntry(h,
                                    Form("%s: %.2f keV, FWHM %.1f %%", campaigns[c].name.c_str(),
                                         campaigns[c].peakEnergy, campaigns[c].fwhm),
                                    "l");
    }
    calibrationLegend->SetTextSize(0.03);
    calibrationLegend->Draw();
    canvas.Print(outputFileName.c_str());

    // 2. Gain (55Fe peak in ADC) and FWHM of each file of the calibrations against time
    canvas.Clear();
    canvas.Divide(1, 2);
    for (int panel = 0; panel < 2; panel++) {
        canvas.cd(panel + 1);
        auto all = std::make_unique<TGraph>();
        for (size_t c = 0; c < campaigns.size(); c++) {
            const TGraph* g = panel == 0 ? static_cast<TGraph*>(gains[c].get()) : resolutions[c].get();
            for (int i = 0; i < g->GetN(); i++) all->SetPoint(all->GetN(), g->GetPointX(i), g->GetPointY(i));
        }
        if (all->GetN() == 0) continue;
        all->SetTitle(panel == 0 ? "55Fe peak of each calibration file (r < 1 cm);Date (UTC);Peak (ADC)"
                                 : "FWHM of the 55Fe peak of each calibration file;Date (UTC);FWHM (%)");
        all->SetMarkerStyle(1);
        all->Draw("AP");
        all->GetXaxis()->SetTimeDisplay(1);
        all->GetXaxis()->SetTimeFormat("#splitline{%d/%m}{%H:%M}%F1970-01-01 00:00:00");
        all->GetXaxis()->SetLabelOffset(0.03);
        all->GetXaxis()->SetTitleOffset(1.4);
        if (panel == 1) {
            all->SetMinimum(0);
            all->SetMaximum(1.3 * TMath::MaxElement(all->GetN(), all->GetY()));
        }
        auto legend = std::make_unique<TLegend>(0.12, 0.7, 0.3, 0.88);
        for (size_t c = 0; c < campaigns.size(); c++) {
            TGraph* g = panel == 0 ? static_cast<TGraph*>(gains[c].get()) : resolutions[c].get();
            if (g->GetN() == 0) continue;
            g->SetMarkerStyle(20);
            g->SetMarkerColor(kColors[c % kColors.size()]);
            g->SetLineColor(kColors[c % kColors.size()]);
            g->Draw("P same");
            legend->AddEntry(g, campaigns[c].name.c_str(), "p");
        }
        legend->SetTextSize(0.05);
        legend->Draw();
        keep.push_back(std::move(all));
        keep.push_back(std::move(legend));
    }
    canvas.Print(outputFileName.c_str());
    keep.clear();

    // 3. For each BDT, the background spectra after it: a row per fiducial region, without and with the veto
    // cut
    for (size_t b = 0; b < kBDTs.size(); b++) {
        canvas.Clear();
        canvas.Divide(2, 2);
        for (size_t r = 0; r < kRadii.size(); r++) {
            for (int v = 0; v < 2; v++) {
                canvas.cd(2 * r + v + 1);
                gPad->SetLogy();
                auto legend = std::make_unique<TLegend>(0.65, 0.6, 0.88, 0.88);
                double maximum = 0, seconds = 0;
                for (const auto& c : campaigns) {
                    if (c.spectra[b][r][v]) maximum = std::max(maximum, c.spectra[b][r][v]->GetMaximum());
                }
                auto sum = std::make_unique<TH1D>(Form("sum_%zu_%zu_%d", b, r, v), "", nBins, 0, 14);
                sum->SetDirectory(nullptr);
                first = true;
                for (size_t c = 0; c < campaigns.size(); c++) {
                    auto h = campaigns[c].spectra[b][r][v].get();
                    if (!h) continue;
                    h->SetTitle(Form("%s, r < %.0f cm;Energy (keV);Rate (c/keV/cm^{2}/s)",
                                     SelectionName(b, v).c_str(), kRadii[r] / 10));
                    h->SetLineColor(kColors[c % kColors.size()]);
                    h->SetMaximum(10 * std::max(maximum, 1e-8));
                    h->SetMinimum(1e-7);
                    h->Draw(first ? "hist" : "hist same");
                    first = false;
                    legend->AddEntry(h, campaigns[c].name.c_str(), "l");
                    sum->Add(h, campaigns[c].backgroundHours * 3600);
                    seconds += campaigns[c].backgroundHours * 3600;
                }
                if (seconds > 0) {
                    sum->Scale(1 / seconds);
                    sum->SetLineColor(kBlack);
                    sum->SetLineWidth(2);
                    sum->Draw("E same");
                    legend->AddEntry(sum.get(), "All", "l");
                }
                legend->SetTextSize(0.04);
                legend->Draw();
                keep.push_back(std::move(sum));
                keep.push_back(std::move(legend));
            }
        }
        canvas.Print(outputFileName.c_str());
        keep.clear();
    }

    // 4. Rate of each campaign: a panel per energy window; per fiducial region, the BDT with the vetoes and
    // the BDT of the Micromegas with the veto cut
    canvas.Clear();
    canvas.Divide(2, 1);
    std::vector<std::unique_ptr<TGraphAsymmErrors>> graphs;
    const std::array<int, 2> seriesColors = {kBlue + 1, kRed + 1};  // of kSeries
    for (size_t w = 0; w < kWindows.size(); w++) {
        canvas.cd(w + 1);
        gPad->SetLogy();
        double minimum = 1e9, maximum = 0;
        auto legend = std::make_unique<TLegend>(0.45, 0.75, 0.88, 0.88);
        const size_t firstGraph = graphs.size();
        int index = 0;
        for (size_t r = 0; r < kRadii.size(); r++) {
            for (size_t s = 0; s < kSeries.size(); s++) {
                const auto [b, v] = kSeries[s];
                const int color = seriesColors[s];
                auto graph = std::make_unique<TGraphAsymmErrors>();
                for (size_t c = 0; c < campaigns.size(); c++) {
                    if (!campaigns[c].selected[b]) continue;
                    const Counts& k = campaigns[c].counts[b][r][w][v];
                    if (k.high <= 0) continue;
                    // A campaign without counts at a tenth of its upper limit
                    const double rate = k.counts > 0 ? k.rate : k.high / 10;
                    const int n = graph->GetN();
                    graph->SetPoint(n, c + 0.12 * (index - 1.5), rate);
                    graph->SetPointError(n, 0, 0, rate - k.low, k.high - rate);
                    minimum = std::min(minimum, rate / 3);
                    maximum = std::max(maximum, k.high);
                }
                graph->SetMarkerStyle(r == 0 ? 20 : 24);
                graph->SetMarkerColor(color);
                graph->SetLineColor(color);
                legend->AddEntry(graph.get(),
                                 Form("r < %.0f cm, %s", kRadii[r] / 10, SelectionName(b, v).c_str()), "p");
                graphs.push_back(std::move(graph));
                index++;
            }
        }
        auto frame = std::make_unique<TH1D>(Form("frame%zu", w),
                                            Form("Background in %.0f-%.0f keV;Campaign;Rate (c/keV/cm^{2}/s)",
                                                 kWindows[w].first, kWindows[w].second),
                                            campaigns.size(), -0.5, campaigns.size() - 0.5);
        frame->SetDirectory(nullptr);
        for (size_t c = 0; c < campaigns.size(); c++) {
            frame->GetXaxis()->SetBinLabel(c + 1, campaigns[c].name.c_str());
        }
        frame->SetMinimum(minimum < 1e9 ? minimum : 1e-8);
        frame->SetMaximum(maximum > 0 ? 3 * maximum : 1e-3);
        frame->Draw("AXIS");
        for (size_t g = firstGraph; g < graphs.size(); g++) graphs[g]->Draw("P same");
        legend->SetTextSize(0.035);
        legend->Draw();
        keep.push_back(std::move(frame));
        keep.push_back(std::move(legend));
    }
    canvas.Print(outputFileName.c_str());
    keep.clear();

    // 5. Hitmaps of all the runs (all the campaigns summed): the calibration, the background before the BDTs
    // and the events left by each selection of kSeries (a colour per campaign), with the fiducial rings
    gStyle->SetPalette(kBird);
    const std::string window = Form("%.0f-%.0f keV", kWindows.back().first, kWindows.back().second);
    {
        const std::string label = "all the runs";
        canvas.Clear();
        canvas.Divide(2, 2);
        // The calibration and the background before the BDTs
        for (int panel = 0; panel < 2; panel++) {
            canvas.cd(panel + 1);
            SquareFrame();
            auto h = std::make_unique<TH2D>(Form("hitmap_%d", panel), "", kHitmapBins,
                                            -kReadoutHalfSize, kReadoutHalfSize, kHitmapBins,
                                            -kReadoutHalfSize, kReadoutHalfSize);
            h->SetDirectory(nullptr);
            for (size_t c = 0; c < campaigns.size(); c++) {
                const TH2D* source = panel == 0 ? campaigns[c].calibrationHitmap.get()
                                                : campaigns[c].backgroundHitmap.get();
                if (source) h->Add(source);
            }
            h->SetTitle(panel == 0 ? Form("Calibration, %s;X (mm);Y (mm);Events", label.c_str())
                                   : Form("Background before the BDTs, %s, %s;X (mm);Y (mm);Events",
                                          window.c_str(), label.c_str()));
            h->GetZaxis()->SetTitleOffset(1.3);
            h->Draw("colz");
            DrawRings(keep);
            keep.push_back(std::move(h));
        }
        // The events left by each selection
        for (size_t s = 0; s < kSeries.size(); s++) {
            canvas.cd(s + 3);
            SquareFrame();
            const auto [b, v] = kSeries[s];
            std::unique_ptr<TH2D> frame(HitmapFrame(Form("hitmapFrame_%zu", s),
                                                    Form("After %s, %s, %s", SelectionName(b, v).c_str(),
                                                         window.c_str(), label.c_str())));
            frame->Draw("AXIS");
            DrawRings(keep);
            auto legend = std::make_unique<TLegend>(0.73, 0.55, 0.99, 0.9);
            int events = 0;
            for (size_t c = 0; c < campaigns.size(); c++) {
                const auto& x = campaigns[c].selectedX[s];
                const auto& y = campaigns[c].selectedY[s];
                if (x.empty()) continue;
                auto points = std::make_unique<TGraph>(x.size(), x.data(), y.data());
                points->SetMarkerStyle(20);
                points->SetMarkerSize(0.7);
                points->SetMarkerColor(kColors[c % kColors.size()]);
                points->Draw("P same");
                legend->AddEntry(points.get(), Form("%s: %zu", campaigns[c].name.c_str(), x.size()), "p");
                events += x.size();
                keep.push_back(std::move(points));
            }
            legend->SetHeader(Form("Events: %d", events));
            legend->SetTextSize(0.04);
            legend->Draw();
            keep.push_back(std::move(frame));
            keep.push_back(std::move(legend));
        }
        canvas.Print(outputFileName.c_str());
        keep.clear();
    }

    canvas.Print((outputFileName + "]").c_str());
    std::printf("Written %s\n", outputFileName.c_str());
}
