// Summary of the datasets of the data of IAXO-D1 by campaigns (../DataChain.sh): for each campaign <N>/<B>
// (its calibration run: Dataset_Calibration<N>_Combined_Calibrated.root, and its background runs <B>, e.g.
// 339+342, Dataset_Background<B>_Combined_Calibrated.root), the runs of its background, the calibration
// (55Fe peak of the main track in ADC and in keV, resolution, the gain and the resolution of each file of the
// calibration in time) and the background after five selections (Selection.yaml, LogOddsSelection.yaml):
//   - BDT MM+vetoes: the BDT of the observables of the Micromegas and of the vetoes (TMVA.yaml, datasets
//     <sample>_Combined_BDT);
//   - BDT MM only: the BDT of the observables of the Micromegas alone (TMVA.yaml vetoes=false, datasets
//     <sample>_Combined_BDTMM, as for the simulations), the vetoes not used;
//   - BDT MM + veto cut: that BDT and the simple veto cut (no two veto peaks within 0.5 us at the trigger
//     and none over 1400 ADC, cuts.yaml:vetoes);
//   - Log odds, and Log odds + veto cut: the log odds of the Micromegas (LogOdds.yaml, datasets
//     <sample>_Combined_LogOdds; the PDFs of the calibration only, no training with the background: the
//     whole background classified, Dataset_Background<B>_Combined_LogOddsSelected.root), without and with
//     the veto cut;
// each BDT is trained by each campaign N, with its calibration as signal and its whole background
// (Dataset_Calibration<N>-By<N>_Combined_BDT.root), and classifies the calibration and the background of the
// other campaigns M (Dataset_Calibration<M>-By<N>..., Dataset_Background<B>-By<N>...), cut at 80 % of the
// calibration of M at the 55Fe peak: the result of a campaign is the mean of the BDTs trained by the other
// campaigns (no background event classified by a BDT trained with it), with DataChain.sh CROSS_BDT=1; its own
// BDT, trained with its background, only in the matrices of the BDTs (biased); without CROSS_BDT, its own
// BDT (optimistic). In the fiducial regions r < 1 cm and r < 2 cm and in
// the energy windows 1-7 keV (the region of interest) and 1-10 keV. Tables (campaigns and their runs,
// calibration files, efficiency of each selection on the calibration at the 55Fe peak and at the argon
// escape peak, ~3 keV, background, matrices of the BDTs) and DataChainSummary.pdf, with
//   1. the calibrated spectra of the calibrations (r < 1 cm, normalized), one per campaign;
//   2. the 55Fe peak in ADC (the gain) and its FWHM of each file of the calibrations against time;
//   3. the spectrum of all the calibrations (r < 1 cm) before and after each selection, and the efficiency of
//      each selection against the energy;
//   4. the background spectra after each selection in each fiducial region (rate, all the campaigns and
//      their sum);
//   5. the rate of each campaign in each energy window and fiducial region: BDT MM+vetoes and BDT MM + veto
//      cut;
//   6. the hitmaps (position of the main track) of all the runs, with the fiducial rings: the calibrations
//      (all their events), the background before the BDTs in the region of interest, and the events left by
//      each selection in the region of interest (a colour per campaign).
// Launched in the folder of the datasets (<output dir>/datasets of DataChain.sh), with the campaigns
// (<calibration run>/<background runs joined by +>, separated by spaces; a calibration alone has no
// background; all the calibrations of the folder, without background, if empty):
//   restRoot -l -b -q -e '.x <IAXO>/analysis/datasets/DataChainSummary.C+(".", "333/334 340/339+342")'
//   restRoot -l -b -q -e '.x <IAXO>/analysis/datasets/DataChainSummary.C+("/scratch/iaxo-d1/datasets")'
// The fiducial region is the position of the main track (its mean in the XZ and YZ projections, the centre of
// the readout at 0), as cuts.yaml:fiducial; the calibration peak in 4-8 keV; the rates over the area of the
// fiducial region (pi r^2) and the time of the runs (sum of their lengths). A BDT whose datasets are missing
// is left out.

#include <ROOT/RDataFrame.hxx>
#include <TAxis.h>
#include <TCanvas.h>
#include <TEllipse.h>
#include <TError.h>
#include <TF1.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TList.h>
#include <TMath.h>
#include <TRestDataSet.h>
#include <TRestDataSetTMVA.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

// The methods of selection: the name of their datasets (_<name>; the background selected, _<selected>), their
// score (the events above the score of the 80 % of the calibration kept) and whether it is a BDT, trained per
// campaign with its calibration and its whole background and classifying the other campaigns, or the log
// odds (LogOdds.yaml, the PDFs of the calibration only)
struct Method {
    const char* name;
    const char* selected;
    const char* score;
    bool bdt;
};
const std::array<Method, 3> kMethods = {{{"BDT", "BDT_Selected", "double(bdt_score)", true},
                                         {"BDTMM", "BDTMM_Selected", "double(bdt_score)", true},
                                         {"LogOdds", "LogOddsSelected", "-double(logOdds_total)", false}}};
constexpr size_t kNBDTs = 2;  // the BDTs, the first methods (0: Micromegas and vetoes, 1: Micromegas only)
// The selections of the background: a method (bdt, the index of kMethods), without (0) or with (1) the veto
// cut, and the name
struct Selection {
    size_t bdt;
    int vetoCut;
    const char* name;
};
constexpr size_t kNSelections = 5;
const std::array<Selection, kNSelections> kSelections = {{{0, 0, "BDT MM+vetoes"},
                                                          {1, 0, "BDT MM only"},
                                                          {1, 1, "BDT MM + veto cut"},
                                                          {2, 0, "Log odds"},
                                                          {2, 1, "Log odds + veto cut"}}};
// The selections compared on the rate page
const std::array<size_t, 3> kRateSelections = {0, 2, 4};
constexpr std::array<double, 2> kRadii = {10, 20};  // mm
// The energy windows of the background (keV), the first one the region of interest (hitmaps)
constexpr std::array<std::pair<double, double>, 2> kWindows = {{{1, 7}, {1, 10}}};
constexpr double kBinWidth = 0.5;  // keV, the background spectra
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
const std::array<const char*, 2> kEfficiencyNames = {"6 keV", "3 keV"};
// The spectra of the calibration before and after the selections (keV)
constexpr int kCalibrationBins = 50;
constexpr double kCalibrationMax = 10;
// The veto cut (cuts.yaml:vetoes): no two veto peaks within 0.5 us at the trigger (-1 to 3 us), none over
// 1400 ADC
const char* kNoVeto = "vetoCoincidentTrigger == 0 && vetoLargeTrigger == 0";
const std::vector<int> kColors = {kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2,
                                  kViolet + 1, kGray + 2, kYellow + 3, kPink + 1};
const std::array<int, kNSelections> kSelectionColors = {kBlue + 1, kGreen + 2, kRed + 1, kOrange + 7,
                                                        kMagenta + 1};

std::string Fiducial(double radius) {
    return std::string(kRadius2) + " < " + std::to_string(radius * radius);
}
std::string EnergyWindow(double lo, double hi) {
    return "calib_Energy > " + std::to_string(lo) + " && calib_Energy < " + std::to_string(hi);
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

std::unique_ptr<TH1D> Detach(const TH1D& h, const std::string& name) {
    std::unique_ptr<TH1D> copy(static_cast<TH1D*>(h.Clone(name.c_str())));
    copy->SetDirectory(nullptr);
    return copy;
}
std::unique_ptr<TH2D> Detach(const TH2D& h, const std::string& name) {
    std::unique_ptr<TH2D> copy(static_cast<TH2D*>(h.Clone(name.c_str())));
    copy->SetDirectory(nullptr);
    return copy;
}

struct Campaign {
    std::string name;        // the calibration run
    std::string background;  // the background runs joined by +, e.g. 339+342 (empty: no background)
    std::vector<CalibrationFile> files;
    double calibrationHours = 0, backgroundHours = 0;
    long long calibrationEntries = 0;
    double peakADC = 0, peakEnergy = 0, fwhm = 0;
    std::vector<int> backgroundRuns;  // the runs of its background
    size_t backgroundFiles = 0;       // the files of its background
    // The cut of each method on its calibration: of the BDT trained by the campaign, of the log odds
    double bdtCut[3] = {NAN, NAN, NAN};
    double roc[2] = {NAN, NAN};  // ROC integral (test sample) of the BDTs trained by the campaign
    // The background left by each BDT trained by each campaign (its own one included), in the region of
    // interest [BDT][training campaign][radius][veto cut]
    std::map<std::string, std::array<std::array<double, 2>, 2>> byTraining[2];
    // Its background classified by its own BDTs (trained with it: optimistic), without those of the other
    // campaigns (DataChain.sh without CROSS_BDT=1)
    bool ownBDT = false;
    // The result of each method (a BDT: the mean of those trained by the other campaigns, or its own one)
    bool selected[3] = {false, false, false};
    // [method][veto cut]...
    Efficiency efficiency[3][2][2];          // [window of kEfficiencyWindows]
    Counts counts[3][2][2][2];               // [radius][window]
    std::unique_ptr<TH1D> spectra[3][2][2];  // [radius], rate per keV and cm2
    std::vector<double> selectedX[3][2], selectedY[3][2];  // positions of the events left, region of interest
    std::unique_ptr<TH1D> calibrationPassed[3][2];         // calibration (r < 1 cm) left by the selection
    std::unique_ptr<TH1D> calibrationAll;                  // calibration (r < 1 cm), same binning
    std::unique_ptr<TH1D> calibrationSpectrum;             // normalized, page 1
    // Hitmaps: the calibration and the background before the BDTs (region of interest)
    std::unique_ptr<TH2D> calibrationHitmap, backgroundHitmap;
    // The name shown: the calibration run and the background runs, e.g. "340/339+342"
    std::string Label() const { return name + "/" + (background.empty() ? "-" : background); }
};

// The observables of a BDT, over all its trainings (campaigns): their importance in the BDT
// (TRestDataSetTMVA variableImportance, sum 1) and their separation between signal and background
// (variableSeparation, 0 to 1)
struct Ranking {
    std::vector<std::string> observables;  // in the order they are found
    std::map<std::string, std::vector<double>> importance, separation;
    void Add(const TRestDataSetTMVA& tmva) {
        for (size_t i = 0; i < tmva.fObservables.size(); i++) {
            const std::string& name = tmva.fObservables[i];
            if (std::find(observables.begin(), observables.end(), name) == observables.end())
                observables.push_back(name);
            if (i < tmva.fVariableImportance.size()) importance[name].push_back(tmva.fVariableImportance[i]);
            if (i < tmva.fVariableSeparation.size()) separation[name].push_back(tmva.fVariableSeparation[i]);
        }
    }
    static double Mean(const std::vector<double>& values) {
        double sum = 0;
        for (double value : values) sum += value;
        return values.empty() ? NAN : sum / values.size();
    }
    // The observables sorted by their mean importance, the most important first
    std::vector<std::string> Sorted() {
        std::vector<std::string> sorted = observables;
        std::stable_sort(sorted.begin(), sorted.end(), [this](const std::string& a, const std::string& b) {
            return Mean(importance[a]) > Mean(importance[b]);
        });
        return sorted;
    }
};

// Margins of a pad giving a square frame: a pad of width x height pixels, the frame of side `side` (a
// fraction of the height), the left margin (fraction of the width)
void SquareFrame(double width, double height, double side, double left) {
    const double frameWidth = side * height / width;
    gPad->SetLeftMargin(left);
    gPad->SetRightMargin(1 - left - frameWidth);
    gPad->SetTopMargin((1 - side) / 2);
    gPad->SetBottomMargin((1 - side) / 2);
}

// The fiducial rings (kRadii) on the current pad, kept in keep
void DrawRings(std::vector<std::unique_ptr<TObject>>& keep, double textSize) {
    for (double radius : kRadii) {
        auto ring = std::make_unique<TEllipse>(0, 0, radius, radius);
        ring->SetFillStyle(0);
        ring->SetLineColor(kBlack);
        ring->SetLineStyle(2);
        ring->SetLineWidth(2);
        ring->Draw();
        auto label = std::make_unique<TLatex>(0.75 * radius, 0.75 * radius, Form("%.0f cm", radius / 10));
        label->SetTextSize(textSize);
        label->Draw();
        keep.push_back(std::move(ring));
        keep.push_back(std::move(label));
    }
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
    // A mean over several BDTs may not be a whole number
    const char* format = k.counts == std::round(k.counts) ? "%.0f  %.2e +- %.1e" : "%.1f  %.2e +- %.1e";
    if (k.counts > 0) return Form(format, k.counts, k.rate, k.rate / std::sqrt(k.counts));
    return Form("0  < %.1e", k.high);
}

std::string EfficiencyCell(const Efficiency& e) {
    if (std::isnan(e.Value())) return "-";
    return Form("%.1f +- %.1f", 100 * e.Value(), 100 * e.Error());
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

// The cut of a method: the score (of kMethods) of the 80 % of its calibration (r < 1 cm, 4-8 keV) with the
// highest
double Cut(const std::string& scoreFile, const std::string& score) {
    TRestDataSet tmva(scoreFile);
    auto scores = tmva.GetDataFrame()
                      .Filter(Fiducial(kRadii[0]))
                      .Filter(kPeak)
                      .Define("score", score)
                      .Take<double>("score");
    std::vector<double> values = *scores;
    if (values.empty()) return NAN;
    std::sort(values.begin(), values.end());
    return values[static_cast<size_t>(0.2 * (values.size() - 1))];
}

// A dataset with a score (r < 1 cm): the counts in each window of kEfficiencyWindows, all and passing the
// cut without and with the veto cut ([window][veto cut][all, passed]), and the spectra, all and passing
// ([veto cut])
struct ScoreCounts {
    double counts[2][2][2] = {};
    std::unique_ptr<TH1D> all, passed[2];
};
ScoreCounts CountScores(const std::string& scoreFile, const std::string& score, double cut,
                        const std::string& name) {
    ScoreCounts result;
    TRestDataSet tmva(scoreFile);
    auto fiducial = tmva.GetDataFrame().Filter(Fiducial(kRadii[0])).Define("score", score);
    auto passed = fiducial.Filter("score >= " + std::to_string(cut));
    auto passedVeto = passed.Filter(kNoVeto);
    const ROOT::RDF::TH1DModel model("h", "", kCalibrationBins, 0, kCalibrationMax);
    auto all = fiducial.Histo1D(model, "calib_Energy");
    ROOT::RDF::RResultPtr<TH1D> spectra[2] = {passed.Histo1D(model, "calib_Energy"),
                                              passedVeto.Histo1D(model, "calib_Energy")};
    ROOT::RDF::RResultPtr<ULong64_t> counts[2][3];
    for (size_t w = 0; w < kEfficiencyWindows.size(); w++) {
        const auto [lo, hi] = kEfficiencyWindows[w];
        const std::string window = EnergyWindow(lo, hi);
        counts[w][0] = fiducial.Filter(window).Count();
        counts[w][1] = passed.Filter(window).Count();
        counts[w][2] = passedVeto.Filter(window).Count();
    }
    for (size_t w = 0; w < 2; w++) {
        for (int v = 0; v < 2; v++) {
            // All the events of the window: the efficiency of the veto cut is included in that of the
            // selection
            result.counts[w][v][0] = *counts[w][0];
            result.counts[w][v][1] = *counts[w][1 + v];
        }
    }
    result.all = Detach(*all, name + "_all");
    for (int v = 0; v < 2; v++) result.passed[v] = Detach(*spectra[v], name + "_passed" + std::to_string(v));
    return result;
}

// A background dataset selected by a method: the counts in each fiducial region and window ([radius][window]
// [veto cut]), the spectra ([radius][veto cut], counts) and the events left in the region of interest
// ([veto cut]: a key runIndex * 1e9 + eventID, and their position)
struct SelectedEvents {
    double counts[2][2][2] = {};
    std::unique_ptr<TH1D> spectra[2][2];
    std::vector<double> keys[2], x[2], y[2];
};
SelectedEvents CountSelected(const std::string& fileName, const std::string& roi, int nBins,
                             const std::string& name) {
    SelectedEvents result;
    TRestDataSet selected(fileName);
    auto frame = selected.GetDataFrame();
    ROOT::RDF::RResultPtr<ULong64_t> counts[2][2][2];
    ROOT::RDF::RResultPtr<TH1D> spectra[2][2];
    ROOT::RDF::RResultPtr<std::vector<double>> events[2][3];  // [veto cut][key, x, y]
    for (int v = 0; v < 2; v++) {
        auto left = frame.Filter(roi)
                        .Filter(v == 0 ? "true" : kNoVeto)
                        .Define("key", "double(runIndex) * 1e9 + double(eventID)")
                        .Define("x", kPositionX)
                        .Define("y", kPositionY);
        events[v][0] = left.Take<double>("key");
        events[v][1] = left.Take<double>("x");
        events[v][2] = left.Take<double>("y");
    }
    for (size_t r = 0; r < kRadii.size(); r++) {
        auto region = frame.Filter(Fiducial(kRadii[r]));
        auto regionVeto = region.Filter(kNoVeto);
        spectra[r][0] = region.Histo1D({"s", "", nBins, 0, 14}, "calib_Energy");
        spectra[r][1] = regionVeto.Histo1D({"v", "", nBins, 0, 14}, "calib_Energy");
        for (size_t w = 0; w < kWindows.size(); w++) {
            const std::string window = EnergyWindow(kWindows[w].first, kWindows[w].second);
            counts[r][w][0] = region.Filter(window).Count();
            counts[r][w][1] = regionVeto.Filter(window).Count();
        }
    }
    for (size_t r = 0; r < kRadii.size(); r++) {
        for (size_t w = 0; w < kWindows.size(); w++) {
            for (int v = 0; v < 2; v++) result.counts[r][w][v] = *counts[r][w][v];
        }
        for (int v = 0; v < 2; v++) {
            result.spectra[r][v] = Detach(*spectra[r][v], Form("%s_%zu_%d", name.c_str(), r, v));
        }
    }
    for (int v = 0; v < 2; v++) {
        result.keys[v] = *events[v][0];
        result.x[v] = *events[v][1];
        result.y[v] = *events[v][2];
    }
    return result;
}

// The campaigns: those given (<calibration run>/<background runs>, separated by spaces), or all the
// calibrations of the folder (without background), the names <N> of Dataset_Calibration<N>_Combined_
// Calibrated.root
std::vector<std::string> FindCampaigns(const std::string& directory, const std::string& given) {
    const std::string prefix = "Dataset_Calibration", suffix = "_Combined_Calibrated.root";
    std::vector<std::string> names;
    if (!given.empty()) {
        std::istringstream list(given);
        for (std::string name; list >> name;) {
            const std::string calibration = name.substr(0, name.find('/'));
            if (Exists(directory + "/" + prefix + calibration + suffix)) {
                names.push_back(name);
            } else {
                std::printf("No %s%s%s in %s: campaign skipped\n", prefix.c_str(), calibration.c_str(),
                            suffix.c_str(), directory.c_str());
            }
        }
        return names;
    }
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

void DataChainSummary(const std::string& directory = ".", const std::string& campaignList = "",
                      const std::string& outputFileName = "DataChainSummary.pdf") {
    gStyle->SetOptStat(0);
    const auto names = FindCampaigns(directory, campaignList);
    if (names.empty()) {
        std::printf("No Dataset_Calibration<N>_Combined_Calibrated.root in %s\n", directory.c_str());
        return;
    }
    std::vector<Campaign> campaigns;
    std::array<Ranking, 2> rankings;  // the observables of each BDT [BDT]
    // The 55Fe peak in ADC of each file of the calibrations, per campaign: time (unix seconds), peak, error
    std::vector<std::unique_ptr<TGraphErrors>> gains;
    // The FWHM (%) of the 55Fe peak of each file of the calibrations, per campaign
    std::vector<std::unique_ptr<TGraph>> resolutions;
    const int nBins = static_cast<int>(14 / kBinWidth);
    const std::string roi = EnergyWindow(kWindows[0].first, kWindows[0].second);
    const ROOT::RDF::TH2DModel hitmapModel("hitmap", "", kHitmapBins, -kReadoutHalfSize, kReadoutHalfSize,
                                           kHitmapBins, -kReadoutHalfSize, kReadoutHalfSize);

    // The campaigns that trained the BDTs (with their calibration and their whole background)
    std::vector<std::string> trained;
    for (const auto& name : names) {
        const size_t slash = name.find('/');
        if (slash == std::string::npos) continue;
        const std::string n = name.substr(0, slash);
        const std::string trainingFile =
            directory + "/Dataset_Calibration" + n + "-By" + n + "_Combined_BDT.root";
        if (Exists(trainingFile)) trained.push_back(n);
    }

    for (size_t c = 0; c < names.size(); c++) {
        Campaign campaign;
        // <calibration run>/<background runs>, or the calibration run alone (no background)
        const size_t slash = names[c].find('/');
        campaign.name = names[c].substr(0, slash);
        if (slash != std::string::npos) campaign.background = names[c].substr(slash + 1);
        const std::string base = directory + "/Dataset_";
        const std::string calibrationFile =
            base + "Calibration" + campaign.name + "_Combined_Calibrated.root";
        // A dataset of the background: Dataset_Background<B><by>_Combined_<stage>.root, by "-By<N>" when
        // classified by the BDT trained by the campaign N
        auto backgroundFile = [&](const std::string& by, const std::string& stage) {
            return base + "Background" + campaign.background + by + "_Combined_" + stage + ".root";
        };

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
                              .Histo2D(hitmapModel, "x", "y");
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
            campaign.calibrationSpectrum = Detach(*energy, "cal" + campaign.name);
            auto spectrum = campaign.calibrationSpectrum.get();
            if (spectrum->Integral() > 0) spectrum->Scale(1 / spectrum->Integral());
            campaign.calibrationHitmap = Detach(*hitmap, "calHitmap" + campaign.name);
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
        // The background: its runs, its time (of the runs, the same in the selected datasets) and the hitmap
        // before the selections in the region of interest
        double seconds = 0;
        if (!campaign.background.empty() && Exists(backgroundFile("", "Calibrated"))) {
            TRestDataSet background(backgroundFile("", "Calibrated"));
            seconds = background.GetTotalTime();
            campaign.backgroundFiles = background.GetRuns().size();
            std::set<int> backgroundRuns;
            for (const auto& run : background.GetRuns()) backgroundRuns.insert(run.run->GetRunNumber());
            campaign.backgroundRuns.assign(backgroundRuns.begin(), backgroundRuns.end());
            auto hitmap = background.GetDataFrame()
                              .Filter(roi)
                              .Define("x", kPositionX)
                              .Define("y", kPositionY)
                              .Histo2D(hitmapModel, "x", "y");
            campaign.backgroundHitmap = Detach(*hitmap, "bkgHitmap" + campaign.name);
        }
        campaign.backgroundHours = seconds / 3600;

        // Each method: each BDT trained by a campaign N (with its calibration and its whole background)
        // classifies the calibration and the background of this one (Dataset_Calibration<M>-By<N>...,
        // Dataset_Background<B>-By<N>...), the log odds once: the cut at 80 % of the calibration of this
        // campaign, the efficiency on it, and the background left (without and with the veto cut). The BDT
        // trained by this campaign classifies its own background, used in the training: only in the matrix of
        // the BDTs (biased); the result of a BDT is the mean of those trained by the other campaigns
        for (size_t b = 0; b < kMethods.size(); b++) {
            const Method& method = kMethods[b];
            const std::vector<std::string> by = method.bdt ? trained : std::vector<std::string>{""};
            Efficiency efficiency[2][2];  // [veto cut][window], summed over the BDTs
            std::unique_ptr<TH1D> calibrationPassed[2];
            double counts[2][2][2] = {};             // [radius][window][veto cut], summed over the BDTs
            std::unique_ptr<TH1D> spectra[2][2];     // [radius][veto cut], summed over the BDTs
            std::set<double> seen[2];                // the events left by any of the BDTs [veto cut]
            size_t used = 0;
            // The BDTs of the other campaigns (DataChain.sh CROSS_BDT=1); without them, its own BDT
            bool others = false;
            for (const auto& n : by) {
                if (method.bdt && n != campaign.name && Exists(backgroundFile("-By" + n, method.selected))) {
                    others = true;
                }
            }
            if (method.bdt && !others) campaign.ownBDT = true;
            for (const auto& n : by) {
                const bool own = method.bdt && n == campaign.name;
                const std::string suffix = method.bdt ? "-By" + n : std::string();
                const std::string calibrationScores =
                    base + "Calibration" + campaign.name + suffix + "_Combined_" + method.name + ".root";
                if (!Exists(calibrationScores)) continue;
                // The training of a BDT: its ROC integral, the importance and separation of its observables
                if (own) {
                    try {
                        TRestDataSetTMVA tmva;
                        tmva.ReadFromFile(calibrationScores, "bdt");
                        campaign.roc[b] = tmva.fROCIntegral;
                        rankings[b].Add(tmva);
                    } catch (const std::exception& error) {
                        std::printf("%s: %s\n", calibrationScores.c_str(), error.what());
                    }
                }
                const double cut = Cut(calibrationScores, method.score);
                if (own || !method.bdt) campaign.bdtCut[b] = cut;
                const std::string backgroundScores = backgroundFile(suffix, method.name);
                const std::string selectedFile = backgroundFile(suffix, method.selected);
                if (std::isnan(cut) || seconds <= 0 || !Exists(backgroundScores) || !Exists(selectedFile)) {
                    continue;
                }
                const std::string tag = Form("%s_%zu_%s", campaign.name.c_str(), b, n.c_str());
                auto left = CountSelected(selectedFile, roi, nBins, "bkg" + tag);
                if (method.bdt) {
                    auto& cell = campaign.byTraining[b][n];
                    for (size_t r = 0; r < kRadii.size(); r++) {
                        for (int v = 0; v < 2; v++) cell[r][v] = left.counts[r][0][v];
                    }
                }
                if (own && others) continue;
                used++;
                // Efficiency on the calibration at its peaks, the background under them subtracted (the
                // background classified by the same method, scaled by the time of the calibration)
                auto cal = CountScores(calibrationScores, method.score, cut, "cal" + tag);
                auto bkg = CountScores(backgroundScores, method.score, cut, "bkgScores" + tag);
                const double scale = campaign.calibrationHours * 3600 / seconds;
                for (int v = 0; v < 2; v++) {
                    for (size_t w = 0; w < kEfficiencyWindows.size(); w++) {
                        efficiency[v][w].total += cal.counts[w][v][0] - scale * bkg.counts[w][v][0];
                        efficiency[v][w].passed += cal.counts[w][v][1] - scale * bkg.counts[w][v][1];
                    }
                    if (calibrationPassed[v]) {
                        calibrationPassed[v]->Add(cal.passed[v].get());
                    } else {
                        calibrationPassed[v] = std::move(cal.passed[v]);
                    }
                }
                if (b == 0 && !campaign.calibrationAll) campaign.calibrationAll = std::move(cal.all);
                // The background left: counts and spectra summed, the events left by any of the BDTs once
                for (size_t r = 0; r < kRadii.size(); r++) {
                    for (size_t w = 0; w < kWindows.size(); w++) {
                        for (int v = 0; v < 2; v++) counts[r][w][v] += left.counts[r][w][v];
                    }
                    for (int v = 0; v < 2; v++) {
                        if (spectra[r][v]) {
                            spectra[r][v]->Add(left.spectra[r][v].get());
                        } else {
                            spectra[r][v] = std::move(left.spectra[r][v]);
                        }
                    }
                }
                for (int v = 0; v < 2; v++) {
                    for (size_t i = 0; i < left.keys[v].size(); i++) {
                        if (!seen[v].insert(left.keys[v][i]).second) continue;
                        campaign.selectedX[b][v].push_back(left.x[v][i]);
                        campaign.selectedY[b][v].push_back(left.y[v][i]);
                    }
                }
            }
            if (used == 0) continue;
            // The mean over the BDTs (the same events of the calibration and of the background in all)
            campaign.selected[b] = true;
            for (int v = 0; v < 2; v++) {
                for (size_t w = 0; w < kEfficiencyWindows.size(); w++) {
                    auto& e = campaign.efficiency[b][v][w];
                    e.total = efficiency[v][w].total / used;
                    e.passed = efficiency[v][w].passed / used;
                }
                calibrationPassed[v]->Scale(1. / used);
                campaign.calibrationPassed[b][v] = std::move(calibrationPassed[v]);
            }
            for (size_t r = 0; r < kRadii.size(); r++) {
                const double area = AreaCm2(kRadii[r]);
                for (size_t w = 0; w < kWindows.size(); w++) {
                    const double width = kWindows[w].second - kWindows[w].first;
                    for (int v = 0; v < 2; v++) {
                        campaign.counts[b][v][r][w] =
                            MakeCounts(counts[r][w][v] / used, seconds, area, width);
                    }
                }
                for (int v = 0; v < 2; v++) {
                    auto& h = spectra[r][v];
                    h->Sumw2();
                    h->Scale(1 / (used * seconds * area * kBinWidth));
                    campaign.spectra[b][v][r] = std::move(h);
                }
            }
        }
        campaigns.push_back(std::move(campaign));
    }

    // Tables
    const std::string folder = directory == "." ? gSystem->WorkingDirectory() : directory;
    std::printf("\nCampaigns of %s: each background run with the last calibration run before it among the "
                "runs\nanalysed (or the calibration given, background@calibration). In the tables and the "
                "figures each\ncampaign is <calibration run>/<background runs>\n",
                folder.c_str());
    std::printf("%-15s %11s %7s  %s\n", "Campaign", "Calibration", "Files", "Background runs");
    for (const auto& c : campaigns) {
        std::string runs;
        for (int run : c.backgroundRuns) runs += (runs.empty() ? "" : " ") + std::to_string(run);
        std::printf("%-15s %11s %7zu  %s\n", c.Label().c_str(), c.name.c_str(), c.backgroundFiles,
                    runs.empty() ? "none" : runs.c_str());
    }

    std::printf("\nCalibrations (r < 1 cm); cuts at 80 %% of the calibration: BDT score of the BDTs trained "
                "by the\ncampaign; log odds max, the total log odds of the 80 %% of the calibration with the "
                "lowest\n");
    std::printf("Gain RMS: the spread of the 55Fe peak in ADC of the files of the calibration\n");
    std::printf("%-15s %7s %8s %5s %8s %8s %7s %6s %15s %15s %12s %7s\n", "Campaign", "Cal h", "Cal ev",
                "Files", "Peak ADC", "Gain RMS", "E keV", "FWHM%", "Cut MM+vetoes", "Cut MM only",
                "Log odds max", "Bkg h");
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
        std::printf("%-15s %7.1f %8lld %5zu %8.0f %8s %7.2f %6.1f %15.3f %15.3f %12.2f %7.1f\n",
                    c.Label().c_str(), c.calibrationHours, c.calibrationEntries, c.files.size(), c.peakADC,
                    std::isnan(rms) ? "-" : Form("%.1f%%", rms), c.peakEnergy, c.fwhm, c.bdtCut[0],
                    c.bdtCut[1], -c.bdtCut[2], c.backgroundHours);
    }

    // Each file of the calibrations: the 55Fe peak of the main track in r < 1 cm (ADC) and its FWHM
    std::printf("\nCalibration files (r < 1 cm; start in UTC; - fewer than 100 events)\n");
    std::printf("%-15s %6s %4s %16s %6s %7s %9s %6s\n", "Campaign", "Run", "Sub", "Start", "Hours", "Events",
                "Peak ADC", "FWHM%");
    for (const auto& c : campaigns) {
        for (const auto& f : c.files) {
            std::printf("%-15s %6d %4d %16s %6.2f %7lld", c.Label().c_str(), f.run, f.subRun,
                        Date(f.start).c_str(), f.seconds / 3600, f.events);
            if (std::isnan(f.peak)) {
                std::printf(" %9s %6s\n", "-", "-");
            } else {
                std::printf(" %9.0f %6.1f\n", f.peak, f.fwhm);
            }
        }
    }

    // The selections
    std::printf("\nSelections, cut at 80 %% of the calibration of each campaign at the 55Fe peak. Each BDT "
                "is trained by\na campaign, with its calibration and its whole background; with "
                "DataChain.sh CROSS_BDT=1 it also\nclassifies the other campaigns, and the result of a "
                "campaign is the mean of the BDTs trained by the\nothers (its own BDT only in the matrices "
                "below); otherwise its own BDT (optimistic)\n"
                "  BDT MM+vetoes       BDT of the observables of the Micromegas and of the vetoes\n"
                "  BDT MM only         BDT of the observables of the Micromegas only, the vetoes not used\n"
                "  BDT MM + veto cut   BDT MM only and no two veto peaks within 0.5 us at the trigger, "
                "none over\n                      1400 ADC (vetoCoincidentTrigger == 0 && "
                "vetoLargeTrigger == 0)\n"
                "  Log odds            log odds of the Micromegas (LogOdds.yaml: the PDFs of the "
                "calibration, no\n                      training with the background), the whole background, "
                "the vetoes not used\n"
                "  Log odds + veto cut log odds and the veto cut\n");

    // The BDTs: ROC integral of each training, and their observables sorted by importance
    std::printf("\nROC integral (test sample) of the BDTs trained by each campaign\n");
    std::printf("%-15s %15s %15s\n", "Campaign", "BDT MM+vetoes", "BDT MM only");
    for (const auto& c : campaigns) {
        std::printf("%-15s %15.4f %15.4f\n", c.Label().c_str(), c.roc[0], c.roc[1]);
    }

    // The matrices of the BDTs (DataChain.sh CROSS_BDT=1): the background of each campaign (a row) left by
    // the BDT trained by each campaign (a column), in the region of interest; its own BDT (*) trained with
    // that background
    bool cross = false;
    for (const auto& c : campaigns) cross = cross || c.byTraining[0].size() > 1 || c.byTraining[1].size() > 1;
    for (size_t s = 0; s < kSelections.size() && cross; s++) {
        const auto [b, v, name] = kSelections[s];
        if (b >= kNBDTs) continue;
        for (size_t r = 0; r < kRadii.size(); r++) {
            std::printf("\nMatrix of the %s: counts in r < %.0f cm, %.0f-%.0f keV of the background of each "
                        "campaign (rows)\nleft by the BDT trained by each campaign (columns); * its own BDT, "
                        "trained with that background\n(biased); Others: the mean of the other BDTs, the "
                        "result\n",
                        name, kRadii[r] / 10, kWindows[0].first, kWindows[0].second);
            std::printf("%-15s", "Background");
            for (const auto& t : trained) {
                for (const auto& c : campaigns) {
                    if (c.name == t) std::printf(" %14s", c.Label().c_str());
                }
            }
            std::printf(" %8s\n", "Others");
            for (const auto& c : campaigns) {
                if (c.byTraining[b].empty()) continue;
                std::printf("%-15s", c.Label().c_str());
                double others = 0;
                int nOthers = 0;
                for (const auto& t : trained) {
                    const auto cell = c.byTraining[b].find(t);
                    if (cell == c.byTraining[b].end()) {
                        std::printf(" %14s", "-");
                        continue;
                    }
                    const double counts = cell->second[r][v];
                    std::printf(" %14s", Form("%.0f%s", counts, t == c.name ? "*" : ""));
                    if (t != c.name) {
                        others += counts;
                        nOthers++;
                    }
                }
                std::printf(" %8s\n", nOthers > 0 ? Form("%.1f", others / nOthers) : "-");
            }
        }
    }
    const std::array<const char*, 2> bdtNames = {"BDT MM+vetoes", "BDT MM only"};
    for (size_t b = 0; b < kNBDTs; b++) {
        auto& ranking = rankings[b];
        if (ranking.observables.empty()) continue;
        std::printf("\nObservables of the %s, sorted by their importance in the BDT (sum 1) and their "
                    "separation between\nsignal and background (0: the same distributions, 1: disjoint); "
                    "the mean, minimum and maximum\nover the campaigns\n",
                    bdtNames[b]);
        std::printf("%-36s %10s %15s %10s %15s\n", "Observable", "Importance", "(min-max)", "Separation",
                    "(min-max)");
        for (const auto& name : ranking.Sorted()) {
            const auto& importance = ranking.importance[name];
            const auto& separation = ranking.separation[name];
            auto range = [](const std::vector<double>& values) -> std::string {
                if (values.empty()) return "-";
                const auto [low, high] = std::minmax_element(values.begin(), values.end());
                return Form("(%.3f-%.3f)", *low, *high);
            };
            std::printf("%-36s %10.3f %15s %10.3f %15s\n", name.c_str(), Ranking::Mean(importance),
                        range(importance).c_str(), Ranking::Mean(separation), range(separation).c_str());
        }
    }

    // Efficiency of each selection on the calibration at its two peaks
    std::printf("\nEfficiency (%%) of the selections on the calibration (r < 1 cm): at the 55Fe peak (6 keV, "
                "4-8 keV,\nwhere the cut of the BDT is set at 80 %%) and at the argon escape peak (3 keV, "
                "2.5-3.5 keV); the\nbackground under the peaks (classified by the same BDT, scaled by time) "
                "subtracted; the mean of the\nBDTs trained by the other campaigns; binomial errors\n");
    std::printf("%-15s", "");
    for (const auto& s : kSelections) std::printf(" %-25s", s.name);
    std::printf("\n%-15s", "Campaign");
    for (size_t i = 0; i < kSelections.size(); i++) {
        std::printf(" %12s %12s", kEfficiencyNames[0], kEfficiencyNames[1]);
    }
    std::printf("\n");
    Efficiency allEfficiencies[kNSelections][2];  // [selection][window]
    for (const auto& c : campaigns) {
        std::printf("%-15s", c.Label().c_str());
        for (size_t s = 0; s < kSelections.size(); s++) {
            for (size_t w = 0; w < kEfficiencyWindows.size(); w++) {
                const auto& e = c.efficiency[kSelections[s].bdt][kSelections[s].vetoCut][w];
                std::printf(" %12s", EfficiencyCell(e).c_str());
                allEfficiencies[s][w].total += e.total;
                allEfficiencies[s][w].passed += e.passed;
            }
        }
        std::printf("\n");
    }
    std::printf("%-15s", "All");
    for (size_t s = 0; s < kSelections.size(); s++) {
        for (size_t w = 0; w < kEfficiencyWindows.size(); w++) {
            std::printf(" %12s", EfficiencyCell(allEfficiencies[s][w]).c_str());
        }
    }
    std::printf("\n");

    // Background: a table per fiducial region and energy window, a column per selection (counts and rate)
    std::printf("\nBackground: each cell the counts and the rate (c/keV/cm2/s) +- its statistical error "
                "(sqrt of the\ncounts); without counts, < the 68 %% upper limit; - the selection is missing "
                "(no Dataset_Background\n<B>[-By<N>]_Combined_<method>_Selected.root); a BDT, the mean of "
                "those trained by the other\ncampaigns (DataChain.sh CROSS_BDT=1); * its own BDTs, trained "
                "with that background\n(optimistic)\n");
    for (size_t r = 0; r < kRadii.size(); r++) {
        for (size_t w = 0; w < kWindows.size(); w++) {
            const double area = AreaCm2(kRadii[r]);
            const double width = kWindows[w].second - kWindows[w].first;
            std::printf("\nBackground in r < %.0f cm (%.2f cm2), %.0f-%.0f keV\n", kRadii[r] / 10, area,
                        kWindows[w].first, kWindows[w].second);
            std::printf("%-15s %7s", "Campaign", "Bkg h");
            for (const auto& s : kSelections) std::printf(" %26s", s.name);
            std::printf("\n");
            double totals[kNSelections] = {}, seconds[kNSelections] = {}, hours = 0;
            for (const auto& c : campaigns) {
                std::printf("%-15s %7.1f", (c.Label() + (c.ownBDT ? "*" : "")).c_str(), c.backgroundHours);
                if (c.backgroundHours <= 0) {
                    std::printf("  no background (Dataset_Background%s_Combined_Calibrated.root)\n",
                                c.background.empty() ? "<runs>" : c.background.c_str());
                    continue;
                }
                hours += c.backgroundHours;
                for (size_t s = 0; s < kSelections.size(); s++) {
                    const auto [b, v, name] = kSelections[s];
                    if (!c.selected[b]) {
                        std::printf(" %26s", "-");
                        continue;
                    }
                    seconds[s] += c.backgroundHours * 3600;
                    const auto& k = c.counts[b][v][r][w];
                    std::printf(" %26s", Cell(k).c_str());
                    totals[s] += k.counts;
                }
                std::printf("\n");
            }
            // All the campaigns with each selection
            std::printf("%-15s %7.1f", "All", hours);
            for (size_t s = 0; s < kSelections.size(); s++) {
                const auto t = MakeCounts(totals[s], seconds[s], area, width);
                std::printf(" %26s", seconds[s] > 0 ? Cell(t).c_str() : "-");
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
                                    Form("%s: %.2f keV, FWHM %.1f %%", campaigns[c].Label().c_str(),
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
            legend->AddEntry(g, campaigns[c].Label().c_str(), "p");
        }
        legend->SetTextSize(0.05);
        legend->Draw();
        keep.push_back(std::move(all));
        keep.push_back(std::move(legend));
    }
    canvas.Print(outputFileName.c_str());
    keep.clear();

    // 3. The calibrations (r < 1 cm, all the campaigns) before and after each selection, and the efficiency
    // against the energy (the background under the peaks not subtracted here)
    {
        auto all = std::make_unique<TH1D>("calAll", "", kCalibrationBins, 0, kCalibrationMax);
        all->SetDirectory(nullptr);
        std::vector<std::unique_ptr<TH1D>> passed;
        for (size_t s = 0; s < kSelections.size(); s++) {
            passed.push_back(
                std::make_unique<TH1D>(Form("calPassed%zu", s), "", kCalibrationBins, 0, kCalibrationMax));
            passed.back()->SetDirectory(nullptr);
        }
        for (const auto& c : campaigns) {
            if (c.calibrationAll) all->Add(c.calibrationAll.get());
            for (size_t s = 0; s < kSelections.size(); s++) {
                const auto& h = c.calibrationPassed[kSelections[s].bdt][kSelections[s].vetoCut];
                if (h) passed[s]->Add(h.get());
            }
        }
        canvas.Clear();
        canvas.Divide(1, 2);
        canvas.cd(1);
        all->SetTitle("Calibrations (r < 1 cm, all the campaigns) before and after the selections;Energy "
                      "(keV);Events");
        all->SetLineColor(kBlack);
        all->SetLineWidth(2);
        all->Draw("hist");
        auto legend = std::make_unique<TLegend>(0.12, 0.5, 0.5, 0.88);
        legend->AddEntry(all.get(), "All", "l");
        // The selections whose datasets are missing are left out
        std::vector<size_t> shown;
        for (size_t s = 0; s < kSelections.size(); s++) {
            if (!std::isnan(allEfficiencies[s][0].Value())) shown.push_back(s);
        }
        for (size_t s : shown) {
            passed[s]->SetLineColor(kSelectionColors[s]);
            passed[s]->SetLineWidth(2);
            passed[s]->Draw("hist same");
            legend->AddEntry(passed[s].get(),
                             Form("%s: %s %s %%, %s %s %%", kSelections[s].name, kEfficiencyNames[0],
                                  EfficiencyCell(allEfficiencies[s][0]).c_str(), kEfficiencyNames[1],
                                  EfficiencyCell(allEfficiencies[s][1]).c_str()),
                             "l");
        }
        legend->SetTextSize(0.045);
        legend->Draw();
        canvas.cd(2);
        gPad->SetGridy();
        auto efficiencyLegend = std::make_unique<TLegend>(0.12, 0.7, 0.4, 0.88);
        for (size_t s : shown) {
            auto ratio = std::make_unique<TGraphAsymmErrors>();
            // The bins without events are skipped (a warning each time, not written)
            const int level = gErrorIgnoreLevel;
            gErrorIgnoreLevel = kError;
            ratio->Divide(passed[s].get(), all.get(), "cl=0.683 b(1,1) mode");
            gErrorIgnoreLevel = level;
            ratio->SetTitle("Efficiency of the selections on the calibrations;Energy (keV);Efficiency");
            ratio->SetMarkerStyle(20);
            ratio->SetMarkerSize(0.7);
            ratio->SetMarkerColor(kSelectionColors[s]);
            ratio->SetLineColor(kSelectionColors[s]);
            ratio->Draw(s == shown[0] ? "AP" : "P same");
            if (s == shown[0]) {
                ratio->GetXaxis()->SetLimits(1.5, 8.5);
                ratio->SetMinimum(0);
                ratio->SetMaximum(1.05);
            }
            efficiencyLegend->AddEntry(ratio.get(), kSelections[s].name, "p");
            keep.push_back(std::move(ratio));
        }
        efficiencyLegend->SetTextSize(0.045);
        efficiencyLegend->Draw();
        canvas.Print(outputFileName.c_str());
        keep.clear();
    }

    // 4. Background spectra after each selection (a column) in each fiducial region (a row)
    canvas.Clear();
    canvas.Divide(kSelections.size(), kRadii.size());
    for (size_t r = 0; r < kRadii.size(); r++) {
        for (size_t s = 0; s < kSelections.size(); s++) {
            const auto [b, v, name] = kSelections[s];
            canvas.cd(r * kSelections.size() + s + 1);
            gPad->SetLogy();
            auto legend = std::make_unique<TLegend>(0.65, 0.6, 0.88, 0.88);
            double maximum = 0, seconds = 0;
            for (const auto& c : campaigns) {
                if (c.spectra[b][v][r]) maximum = std::max(maximum, c.spectra[b][v][r]->GetMaximum());
            }
            auto sum = std::make_unique<TH1D>(Form("sum_%zu_%zu", s, r), "", nBins, 0, 14);
            sum->SetDirectory(nullptr);
            first = true;
            for (size_t c = 0; c < campaigns.size(); c++) {
                auto h = campaigns[c].spectra[b][v][r].get();
                if (!h) continue;
                h->SetTitle(Form("%s, r < %.0f cm;Energy (keV);Rate (c/keV/cm^{2}/s)", name, kRadii[r] / 10));
                h->SetLineColor(kColors[c % kColors.size()]);
                h->SetMaximum(10 * std::max(maximum, 1e-8));
                h->SetMinimum(1e-7);
                h->Draw(first ? "hist" : "hist same");
                first = false;
                legend->AddEntry(h, campaigns[c].Label().c_str(), "l");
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
            legend->SetTextSize(0.05);
            legend->Draw();
            keep.push_back(std::move(sum));
            keep.push_back(std::move(legend));
        }
    }
    canvas.Print(outputFileName.c_str());
    keep.clear();

    // 5. Rate of each campaign: a panel per energy window; per fiducial region, the selections of
    // kRateSelections
    canvas.Clear();
    canvas.Divide(2, 1);
    std::vector<std::unique_ptr<TGraphAsymmErrors>> graphs;
    for (size_t w = 0; w < kWindows.size(); w++) {
        canvas.cd(w + 1);
        gPad->SetLogy();
        double minimum = 1e9, maximum = 0;
        auto legend = std::make_unique<TLegend>(0.45, 0.75, 0.88, 0.88);
        const size_t firstGraph = graphs.size();
        int index = 0;
        for (size_t r = 0; r < kRadii.size(); r++) {
            for (size_t s : kRateSelections) {
                const auto [b, v, name] = kSelections[s];
                auto graph = std::make_unique<TGraphAsymmErrors>();
                for (size_t c = 0; c < campaigns.size(); c++) {
                    if (!campaigns[c].selected[b]) continue;
                    const Counts& k = campaigns[c].counts[b][v][r][w];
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
                graph->SetMarkerColor(kSelectionColors[s]);
                graph->SetLineColor(kSelectionColors[s]);
                legend->AddEntry(graph.get(), Form("r < %.0f cm, %s", kRadii[r] / 10, name), "p");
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
            frame->GetXaxis()->SetBinLabel(c + 1, campaigns[c].Label().c_str());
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

    // 6. Hitmaps of all the runs (all the campaigns summed), with the fiducial rings: the calibrations and
    // the background before the BDTs in the region of interest (a page each), and the events left by each
    // selection in the region of interest (a colour per campaign)
    gStyle->SetPalette(kBird);
    const std::string roiName = Form("%.0f-%.0f keV", kWindows[0].first, kWindows[0].second);
    for (int panel = 0; panel < 2; panel++) {
        canvas.Clear();
        SquareFrame(1200, 800, 0.8, 0.2);
        auto h = std::make_unique<TH2D>(Form("hitmap%d", panel), "", kHitmapBins, -kReadoutHalfSize,
                                        kReadoutHalfSize, kHitmapBins, -kReadoutHalfSize, kReadoutHalfSize);
        h->SetDirectory(nullptr);
        for (const auto& c : campaigns) {
            const TH2D* source = panel == 0 ? c.calibrationHitmap.get() : c.backgroundHitmap.get();
            if (source) h->Add(source);
        }
        h->SetTitle(panel == 0 ? "Calibrations, all the runs;X (mm);Y (mm);Events"
                               : Form("Background before the BDTs, %s, all the runs;X (mm);Y (mm);Events",
                                      roiName.c_str()));
        h->GetZaxis()->SetTitleOffset(1.2);
        h->Draw("colz");
        DrawRings(keep, 0.03);
        canvas.Print(outputFileName.c_str());
        keep.push_back(std::move(h));
        keep.clear();
    }
    canvas.Clear();
    canvas.Divide(kSelections.size(), 1);
    for (size_t s = 0; s < kSelections.size(); s++) {
        const auto [b, v, name] = kSelections[s];
        canvas.cd(s + 1);
        SquareFrame(400, 800, 0.4, 0.17);
        auto frame = std::make_unique<TH2D>(Form("hitmapFrame%zu", s),
                                            Form("After %s, %s;X (mm);Y (mm)", name, roiName.c_str()), 1,
                                            -kReadoutHalfSize, kReadoutHalfSize, 1, -kReadoutHalfSize,
                                            kReadoutHalfSize);
        frame->SetDirectory(nullptr);
        frame->Draw("AXIS");
        DrawRings(keep, 0.04);
        auto legend = std::make_unique<TLegend>(0.17, 0.04, 0.83, 0.27);
        legend->SetNColumns(2);
        size_t events = 0;
        for (size_t c = 0; c < campaigns.size(); c++) {
            const auto& x = campaigns[c].selectedX[b][v];
            const auto& y = campaigns[c].selectedY[b][v];
            if (x.empty()) continue;
            auto points = std::make_unique<TGraph>(x.size(), x.data(), y.data());
            points->SetMarkerStyle(20);
            points->SetMarkerSize(0.6);
            points->SetMarkerColor(kColors[c % kColors.size()]);
            points->Draw("P same");
            legend->AddEntry(points.get(), Form("%s: %zu", campaigns[c].Label().c_str(), x.size()), "p");
            events += x.size();
            keep.push_back(std::move(points));
        }
        legend->SetHeader(Form("Events: %zu", events));
        legend->SetTextSize(0.04);
        legend->Draw();
        keep.push_back(std::move(frame));
        keep.push_back(std::move(legend));
    }
    canvas.Print(outputFileName.c_str());
    keep.clear();

    // 7. The observables of each BDT: their mean importance and separation (over the campaigns and the
    // trainings), the most important on top
    canvas.Clear();
    canvas.Divide(2, 1);
    for (size_t b = 0; b < kNBDTs; b++) {
        auto& ranking = rankings[b];
        if (ranking.observables.empty()) continue;
        canvas.cd(b + 1);
        gPad->SetLeftMargin(0.42);
        gPad->SetRightMargin(0.03);
        const auto sorted = ranking.Sorted();
        const int n = sorted.size();
        auto importance = std::make_unique<TH1D>(Form("importance%zu", b),
                                                 Form("%s;;Importance, separation", b == 0 ? "BDT MM+vetoes" :
                                                                                             "BDT MM only"),
                                                 n, 0, n);
        auto separation = std::make_unique<TH1D>(Form("separation%zu", b), "", n, 0, n);
        importance->SetDirectory(nullptr);
        separation->SetDirectory(nullptr);
        for (int i = 0; i < n; i++) {
            // The most important at the top of the horizontal bars
            const int bin = n - i;
            importance->GetXaxis()->SetBinLabel(bin, sorted[i].c_str());
            importance->SetBinContent(bin, Ranking::Mean(ranking.importance[sorted[i]]));
            separation->SetBinContent(bin, Ranking::Mean(ranking.separation[sorted[i]]));
        }
        importance->SetFillColor(kBlue + 1);
        importance->SetBarWidth(0.4);
        importance->SetBarOffset(0.55);
        separation->SetFillColor(kOrange + 7);
        separation->SetBarWidth(0.4);
        separation->SetBarOffset(0.1);
        importance->SetMinimum(0);
        importance->SetMaximum(1.1 * std::max(importance->GetMaximum(), separation->GetMaximum()));
        importance->GetXaxis()->SetLabelSize(0.03);
        importance->Draw("hbar");
        separation->Draw("hbar same");
        auto legend = std::make_unique<TLegend>(0.6, 0.12, 0.95, 0.22);
        legend->AddEntry(importance.get(), "Importance", "f");
        legend->AddEntry(separation.get(), "Separation", "f");
        legend->SetTextSize(0.03);
        legend->Draw();
        keep.push_back(std::move(importance));
        keep.push_back(std::move(separation));
        keep.push_back(std::move(legend));
    }
    canvas.Print(outputFileName.c_str());
    keep.clear();

    canvas.Print((outputFileName + "]").c_str());
    std::printf("Written %s\n", outputFileName.c_str());
}
