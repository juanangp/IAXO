// Summary of the datasets of the data of IAXO-D1 (../DataChain.sh and ../HighLevel.sh) for the pairs of a
// file of pairs (format in ../ReadPairs.sh, e.g. <output dir>/pairs.txt): for each pair <N>/<B> (the
// background run B with its calibration run N: Dataset_Calibration<N>_Combined_Calibrated.root,
// Dataset_Background<B>_Combined_Calibrated.root), the
// calibration (55Fe peak of the main track in ADC and in keV, resolution, the gain and the resolution of each
// file of the calibration in time) and the background after five selections:
//   - BDT MM+vetoes: the BDT of the observables of the Micromegas and of the vetoes (TMVA.yaml);
//   - BDT MM only: the BDT of the observables of the Micromegas alone (TMVA.yaml vetoes=false, as for the
//     simulations), the vetoes not used;
//   - BDT MM + veto cut: that BDT and the simple veto cut (no two veto peaks within 0.5 us at the trigger
//     and none over 1400 ADC, cuts.yaml:vetoes);
//   - Log odds, and Log odds + veto cut: the log odds of the Micromegas (LogOdds.yaml, datasets
//     <sample>_Combined_LogOdds and Dataset_Background<B>_Combined_LogOddsSelected.root; the PDFs of the
//     calibration, no training with the background: all the events), without and with the veto cut.
// The BDTs are trained once with all the runs of the file (HighLevel.sh), each one as two BDTs (TMVA.yaml,
// folds: 2): one trained with the events of even eventID scores those of odd eventID, the other trained with
// the odd ones scores the even ones (Dataset_TrainingSignal_Combined_BDT.root...); they classify all the
// events of each run (Dataset_<sample>_Combined_BDT.root..., Dataset_Background<B>_Combined_BDT_Selected.root
// ...): the cut at 80 % of the calibration at the 55Fe peak. The check of the training: the efficiency at
// the 55Fe peak and the background in the events of odd eventID (scored by the BDT of the even ones) and of
// even eventID (scored by the BDT of the odd ones): the efficiencies the same by construction (a cut per
// fold, Selection.yaml folds: 2), the backgrounds the same within their errors if both BDTs are
// equivalent (neither learnt its half of the samples). In the fiducial regions r < 1 cm and
// r < 2 cm and in the energy windows 1-7 keV (the region of interest) and 1-10 keV. Tables (pairs,
// calibration files, the BDTs, efficiency of each selection on the calibration at the 55Fe peak and at the
// argon escape peak, ~3 keV, the check of the training, background, and the final numbers: the efficiency and
// the background of all the pairs with each selection) and DataChainSummary.pdf:
//   0. the final numbers (as in the log);
//   1. the calibrated spectra of the calibrations (r < 1 cm, normalized);
//   2. the 55Fe peak in ADC (the gain) and its FWHM of each file of the calibrations against time;
//   3. the spectrum of all the calibrations (r < 1 cm) before and after each selection, and the efficiency of
//      each selection against the energy;
//   4. the background spectra after each selection in each fiducial region (rate of all the pairs);
//   5. the rate of each pair in each energy window and fiducial region: BDT MM+vetoes, BDT MM + veto cut and
//      log odds + veto cut;
//   6. the hitmaps (position of the main track) of all the runs, with the fiducial rings: the calibrations
//      (all their events) and the background before the selections in the region of interest (logarithmic
//      scale: a noisy spot does not hide the rest; its position in the log), and the events left by each
//      selection in the region of interest;
//   7. the observables of the BDTs: their importance and their separation between signal and background.
// Launched in the folder of the datasets (<output dir>/datasets) with the file of pairs (HighLevel.sh does):
//   restRoot -l -b -q -e '.x <IAXO>/analysis/datasets/DataChainSummary.C+(".", "../pairs.txt")'
// The fiducial region is the position of the main track (its mean in the XZ and YZ projections, the centre of
// the readout at 0), as cuts.yaml:fiducial; the calibration peak in 4-8 keV; the rates over the area of the
// fiducial region (pi r^2) and the time of the runs (sum of their lengths). A selection whose datasets are
// missing (e.g. the BDTs before HighLevel.sh) is left out. Runs without vetoes (../DataChain.sh VETOES=0,
// datasets Dataset_<sample>_MM_... instead of _Combined_...): only the BDT MM only and the log odds.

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
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

// The methods of selection: the name of their datasets (_<name>; the background selected, _<selected>), their
// score (the events above the score of the 80 % of the calibration kept) and whether it is a BDT, trained
// with all the runs (each event scored by the BDT of the other parity of eventID), or the log odds
// (LogOdds.yaml, the PDFs of the calibration only)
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
// The selections compared on the rate page (without vetoes, those shown)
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
// The energy ratio cut (cuts.yaml:energyRatio), part of every selection (selectionCuts of Selection.yaml and
// LogOddsSelection.yaml): the calibration events failing it count as rejected
const char* kEnergyRatio = "trackAnalysis_MaxTrackEnergyRatio < 0.04";
// The events of odd eventID (scored by the BDT trained with the even ones) and of even eventID (by the BDT
// trained with the odd ones), TMVA.yaml folds: 2
const std::array<const char*, 2> kParities = {"eventID % 2 == 1", "eventID % 2 == 0"};
// The cut of a selection in each of them (a BDT, a cut per fold; the log odds, the same)
using FoldCuts = std::array<double, 2>;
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
// The runs with vetoes (datasets Dataset_<sample>_Combined_..., the Micromegas combined with the vetoes) or
// without them (Dataset_<sample>_MM_..., ../DataChain.sh VETOES=0: no veto cut, no BDT of the vetoes), from
// the datasets of the first calibration of the file of pairs
bool gVetoes = true;
std::string gKind = "Combined";
std::string NoVeto() { return gVetoes ? kNoVeto : "true"; }
// The selections shown: all with vetoes; without them, those without the veto cut nor the BDT of the vetoes
std::vector<size_t> ShownSelections() {
    std::vector<size_t> shown;
    for (size_t s = 0; s < kNSelections; s++) {
        if (gVetoes || (kSelections[s].vetoCut == 0 && kSelections[s].bdt != 0)) shown.push_back(s);
    }
    return shown;
}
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

struct Pair {
    std::string name;        // the calibration run
    std::string background;  // the background run (empty: a calibration alone)
    // The first pair of its calibration: the calibration in the tables, plots and sums of the calibrations
    bool firstOfCalibration = true;
    // In the training of the BDTs (its file of pairs, HighLevel.sh): the background (or the calibration of
    // a pair without background), and the calibration; a run added later (APPEND=1) was never in the
    // samples of the training
    bool trained = true, calibrationTrained = true;
    std::vector<CalibrationFile> files;
    double calibrationHours = 0, backgroundHours = 0;
    long long calibrationEntries = 0;
    double peakADC = 0, peakEnergy = 0, fwhm = 0;
    size_t backgroundFiles = 0;  // the files of its background
    // The cut of each method on its calibration
    FoldCuts bdtCut[3] = {{NAN, NAN}, {NAN, NAN}, {NAN, NAN}};  // [odd, even] of kParities
    // The result of each method, and the time of its background (s)
    bool selected[3] = {false, false, false};
    double seconds[3] = {0, 0, 0};
    // [method][veto cut]...
    Efficiency efficiency[3][2][2];          // [window of kEfficiencyWindows]
    Efficiency parityEfficiency[3][2][2];  // [odd, even] at the 55Fe peak (r < 1 cm), no subtraction
    double parityCounts[3][2][2][2] = {};  // [window][odd, even]: the background left in r < 2 cm
    Counts counts[3][2][2][2];               // [radius][window]
    std::unique_ptr<TH1D> spectra[3][2][2];  // [radius], rate per keV and cm2
    std::vector<double> selectedX[3][2], selectedY[3][2];  // positions of the events left, region of interest
    std::unique_ptr<TH1D> calibrationPassed[3][2];         // calibration (r < 1 cm) left by the selection
    std::unique_ptr<TH1D> calibrationAll[3];               // calibration (r < 1 cm) of each method
    std::unique_ptr<TH1D> calibrationSpectrum;             // normalized, page 1
    // Hitmaps: the calibration and the background before the selections (region of interest)
    std::unique_ptr<TH2D> calibrationHitmap, backgroundHitmap;
    // Without a selection, without (0) and with (1) the veto cut: the counts of the
    // calibration (r < 1 cm) and of the background (scaled by time below) at the peaks of
    // kEfficiencyWindows ([veto cut][window]), the efficiency on the calibration, and the background in each
    // fiducial region and window ([veto cut][radius][window])
    double calibrationPeakCounts[2][2] = {}, backgroundPeakCounts[2][2] = {};
    Efficiency noSelectionEfficiency[2][2];
    double noSelectionCounts[2][2][2] = {};
    // The name shown: the calibration run and the background run, e.g. "340/342"
    std::string Label() const { return name + "/" + (background.empty() ? "-" : background); }
};

// The observables of a BDT: their importance in the BDT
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

// A cell of the final numbers: the counts and the rate; without counts, the 68 % upper limit; - no time
std::string FinalCell(const Counts& k) {
    if (k.high <= 0) return "-";
    return k.counts > 0 ? Form("%.0f  %.2e", k.counts, k.rate) : Form("0  < %.1e", k.high);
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

// The cut of a method, as its selection (TRestDataSetSignalSelection of Selection.yaml and
// LogOddsSelection.yaml): the score (of kMethods) of the 80 % of its calibration (r < 1 cm, 4-8 keV) with the
// highest, the events failing the energy ratio cut placed at the lowest score (rejected); a BDT, a cut per
// fold of eventID ([odd, even], as kParities; folds: 2), the log odds the same for both
FoldCuts Cut(const std::string& scoreFile, const std::string& score, bool folds) {
    TRestDataSet tmva(scoreFile);
    auto frame = tmva.GetDataFrame()
                     .Filter(Fiducial(kRadii[0]))
                     .Filter(kPeak)
                     .Define("score", "(" + std::string(kEnergyRatio) + ") ? " + score +
                                          " : -std::numeric_limits<double>::infinity()")
                     .Define("odd", "int(" + std::string(kParities[0]) + ")");
    auto scores = frame.Take<double>("score");
    auto odd = frame.Take<int>("odd");
    std::array<std::vector<double>, 2> values;
    for (size_t i = 0; i < scores->size(); i++) values[folds && !(*odd)[i] ? 1 : 0].push_back((*scores)[i]);
    FoldCuts cuts = {NAN, NAN};
    for (size_t p = 0; p < (folds ? 2 : 1); p++) {
        auto& v = values[p];
        if (v.empty()) continue;
        std::sort(v.begin(), v.end());
        cuts[p] = v[std::min(static_cast<size_t>(std::floor(0.2 * v.size())), v.size() - 1)];
    }
    if (!folds) cuts[1] = cuts[0];
    return cuts;
}

// A number in an expression of RDataFrame (full precision, the infinities as C++)
std::string Number(double x) {
    if (std::isinf(x)) return x > 0 ? "std::numeric_limits<double>::infinity()"
                                    : "-std::numeric_limits<double>::infinity()";
    return Form("%.17g", x);
}

// The events passing the cut of their fold (Cut) and the energy ratio cut
std::string Passes(const FoldCuts& cuts) {
    return "(" + std::string(kEnergyRatio) + ") && score >= ((" + kParities[0] + ") ? " + Number(cuts[0]) +
           " : " + Number(cuts[1]) + ")";
}

// A dataset with a score (r < 1 cm): the counts in each window of kEfficiencyWindows, all and passing the
// cut without and with the veto cut ([window][veto cut][all, passed]), and the spectra, all and passing
// ([veto cut])
struct ScoreCounts {
    double counts[2][2][2] = {};
    double parity[2][2][2] = {};  // at the 55Fe peak: [veto cut][odd, even][all, passed]
    std::unique_ptr<TH1D> all, passed[2];
};
ScoreCounts CountScores(const std::string& scoreFile, const std::string& score, const FoldCuts& cuts,
                        const std::string& name) {
    ScoreCounts result;
    TRestDataSet tmva(scoreFile);
    auto fiducial = tmva.GetDataFrame().Filter(Fiducial(kRadii[0])).Define("score", score);
    auto passed = fiducial.Filter(Passes(cuts));
    auto passedVeto = passed.Filter(NoVeto());
    const ROOT::RDF::TH1DModel model("h", "", kCalibrationBins, 0, kCalibrationMax);
    auto all = fiducial.Histo1D(model, "calib_Energy");
    ROOT::RDF::RResultPtr<TH1D> spectra[2] = {passed.Histo1D(model, "calib_Energy"),
                                              passedVeto.Histo1D(model, "calib_Energy")};
    ROOT::RDF::RResultPtr<ULong64_t> counts[2][3], parity[2][3];  // [window], [parity]; all, passed, + veto
    for (size_t p = 0; p < kParities.size(); p++) {
        auto peak = fiducial.Filter(kPeak).Filter(kParities[p]);
        auto peakPassed = peak.Filter(Passes(cuts));
        parity[p][0] = peak.Count();
        parity[p][1] = peakPassed.Count();
        parity[p][2] = peakPassed.Filter(NoVeto()).Count();
    }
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
    for (int v = 0; v < 2; v++) {
        for (size_t p = 0; p < kParities.size(); p++) {
            result.parity[v][p][0] = *parity[p][0];
            result.parity[v][p][1] = *parity[p][1 + v];
        }
    }
    result.all = Detach(*all, name + "_all");
    for (int v = 0; v < 2; v++) result.passed[v] = Detach(*spectra[v], name + "_passed" + std::to_string(v));
    return result;
}

// A background dataset selected by a method: the counts in each fiducial region and window ([radius][window]
// [veto cut]), the spectra ([radius][veto cut], counts) and the events left in the region of interest
// ([veto cut]: their position); in r < 2 cm, the counts of the events of odd and of even eventID
// ([window][veto cut][odd, even])
struct SelectedEvents {
    double counts[2][2][2] = {};
    double parity[2][2][2] = {};
    std::unique_ptr<TH1D> spectra[2][2];
    std::vector<double> x[2], y[2];
};
SelectedEvents CountSelected(const std::string& fileName, const std::string& roi, int nBins,
                             const std::string& name) {
    SelectedEvents result;
    TRestDataSet selected(fileName);
    auto frame = selected.GetDataFrame();
    ROOT::RDF::RResultPtr<ULong64_t> counts[2][2][2], parity[2][2][2];
    ROOT::RDF::RResultPtr<TH1D> spectra[2][2];
    ROOT::RDF::RResultPtr<std::vector<double>> events[2][2];  // [veto cut][x, y]
    for (int v = 0; v < 2; v++) {
        auto left = frame.Filter(roi).Filter(v == 0 ? std::string("true") : NoVeto());
        events[v][0] = left.Define("x", kPositionX).Take<double>("x");
        events[v][1] = left.Define("y", kPositionY).Take<double>("y");
    }
    for (size_t r = 0; r < kRadii.size(); r++) {
        auto region = frame.Filter(Fiducial(kRadii[r]));
        auto regionVeto = region.Filter(NoVeto());
        spectra[r][0] = region.Histo1D({"s", "", nBins, 0, 14}, "calib_Energy");
        spectra[r][1] = regionVeto.Histo1D({"v", "", nBins, 0, 14}, "calib_Energy");
        for (size_t w = 0; w < kWindows.size(); w++) {
            const std::string window = EnergyWindow(kWindows[w].first, kWindows[w].second);
            counts[r][w][0] = region.Filter(window).Count();
            counts[r][w][1] = regionVeto.Filter(window).Count();
            if (r + 1 != kRadii.size()) continue;
            for (size_t p = 0; p < kParities.size(); p++) {
                parity[w][0][p] = region.Filter(window).Filter(kParities[p]).Count();
                parity[w][1][p] = regionVeto.Filter(window).Filter(kParities[p]).Count();
            }
        }
    }
    for (size_t w = 0; w < kWindows.size(); w++) {
        for (int v = 0; v < 2; v++) {
            for (size_t p = 0; p < kParities.size(); p++) result.parity[w][v][p] = *parity[w][v][p];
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
        result.x[v] = *events[v][0];
        result.y[v] = *events[v][1];
    }
    return result;
}

// The events of a dataset in r < 1 cm at the peaks of kEfficiencyWindows, without and
// with the veto cut ([veto cut][window]), and in each fiducial region and window of the background ([veto
// cut][radius][window])
void CountWithoutSelection(TRestDataSet& dataSet, double peaks[2][2], double regions[2][2][2]) {
    auto all = dataSet.GetDataFrame();
    ROOT::RDF::RResultPtr<ULong64_t> peakCounts[2][2], regionCounts[2][2][2];
    for (int v = 0; v < 2; v++) {
        auto frame = all.Filter(v == 0 ? std::string("true") : NoVeto());
        for (size_t w = 0; w < kEfficiencyWindows.size(); w++) {
            const auto [lo, hi] = kEfficiencyWindows[w];
            peakCounts[v][w] = frame.Filter(Fiducial(kRadii[0])).Filter(EnergyWindow(lo, hi)).Count();
        }
        for (size_t r = 0; r < kRadii.size(); r++) {
            for (size_t w = 0; w < kWindows.size(); w++) {
                regionCounts[v][r][w] = frame.Filter(Fiducial(kRadii[r]))
                                            .Filter(EnergyWindow(kWindows[w].first, kWindows[w].second))
                                            .Count();
            }
        }
    }
    for (int v = 0; v < 2; v++) {
        for (size_t w = 0; w < kEfficiencyWindows.size(); w++) peaks[v][w] = *peakCounts[v][w];
        if (!regions) continue;
        for (size_t r = 0; r < kRadii.size(); r++) {
            for (size_t w = 0; w < kWindows.size(); w++) regions[v][r][w] = *regionCounts[v][r][w];
        }
    }
}

// The pairs of a file of pairs (../ReadPairs.sh: <calibration> <excluded> <background> <excluded>, - for
// none, # a comment): <calibration run>/<background run>, or the calibration run alone; those without the
// calibrated dataset of their calibration in the folder skipped. Sets gVetoes and gKind
std::vector<std::string> ReadPairs(const std::string& directory, const std::string& pairsFile) {
    std::vector<std::string> names;
    std::ifstream file(pairsFile);
    if (!file) {
        std::printf("Cannot open the file of pairs %s\n", pairsFile.c_str());
        return names;
    }
    for (std::string line; std::getline(file, line);) {
        std::istringstream words(line.substr(0, line.find('#')));
        std::string calibration, calibrationExcluded, background;
        if (!(words >> calibration)) continue;
        words >> calibrationExcluded >> background;
        calibration = std::to_string(std::stoi(calibration));
        if (background == "-") background.clear();
        if (!background.empty()) background = std::to_string(std::stoi(background));
        // The kind of the datasets (with or without vetoes) from the first calibration
        const std::string prefix = directory + "/Dataset_Calibration" + calibration;
        if (names.empty() && !Exists(prefix + "_Combined_Calibrated.root") &&
            Exists(prefix + "_MM_Calibrated.root")) {
            gVetoes = false;
            gKind = "MM";
        }
        const std::string fileName = prefix + "_" + gKind + "_Calibrated.root";
        if (!Exists(fileName)) {
            std::printf("No %s: pair skipped\n", fileName.c_str());
            continue;
        }
        names.push_back(background.empty() ? calibration : calibration + "/" + background);
    }
    return names;
}

// The runs (calibrations and backgrounds) of the file of pairs of the training of the BDTs
// (state/training_pairs.txt of HighLevel.sh), read as ReadPairs (without checking their datasets); false if
// there is no such file
bool ReadTrainingRuns(const std::string& fileName, std::set<std::string>& runs) {
    std::ifstream file(fileName);
    if (fileName.empty() || !file) return false;
    for (std::string line; std::getline(file, line);) {
        std::istringstream words(line.substr(0, line.find('#')));
        std::string calibration, calibrationExcluded, background;
        if (!(words >> calibration)) continue;
        words >> calibrationExcluded >> background;
        calibration = std::to_string(std::stoi(calibration));
        if (background == "-") background.clear();
        if (!background.empty()) background = std::to_string(std::stoi(background));
        runs.insert(calibration);
        if (!background.empty()) runs.insert(background);
    }
    return true;
}

}  // namespace

// trainingPairsFile: the file of pairs of the training of the BDTs (HighLevel.sh: state/training_pairs.txt;
// without it all the runs are in the training): the check of the training (odd against even eventID) only
// with its runs, the pairs whose background was added later marked
void DataChainSummary(const std::string& directory = ".", const std::string& pairsFile = "../pairs.txt",
                      const std::string& outputFileName = "DataChainSummary.pdf",
                      const std::string& trainingPairsFile = "") {
    gStyle->SetOptStat(0);
    const auto names = ReadPairs(directory, pairsFile);
    std::set<std::string> trainingRuns;
    const bool hasTraining = ReadTrainingRuns(trainingPairsFile, trainingRuns);
    if (names.empty()) {
        std::printf("No pair of %s with its datasets in %s\n", pairsFile.c_str(), directory.c_str());
        return;
    }
    const std::vector<size_t> shownSelections = ShownSelections();
    std::vector<Pair> pairs;
    std::array<Ranking, 2> rankings;  // the observables of each BDT [BDT]
    // The 55Fe peak in ADC of each file of the calibrations, per pair: time (unix seconds), peak, error
    std::vector<std::unique_ptr<TGraphErrors>> gains;
    // The FWHM (%) of the 55Fe peak of each file of the calibrations, per pair
    std::vector<std::unique_ptr<TGraph>> resolutions;
    const int nBins = static_cast<int>(14 / kBinWidth);
    const std::string roi = EnergyWindow(kWindows[0].first, kWindows[0].second);
    const ROOT::RDF::TH2DModel hitmapModel("hitmap", "", kHitmapBins, -kReadoutHalfSize, kReadoutHalfSize,
                                           kHitmapBins, -kReadoutHalfSize, kReadoutHalfSize);

    // The BDTs trained with all the runs (HighLevel.sh): their ROC integral (the test samples of both folds),
    // the importance and separation of their observables
    double roc[kNBDTs] = {NAN, NAN};
    for (size_t b = 0; b < kNBDTs; b++) {
        const std::string training =
            directory + "/Dataset_TrainingSignal_" + gKind + "_" + kMethods[b].name + ".root";
        if (!Exists(training)) continue;
        try {
            TRestDataSetTMVA tmva;
            tmva.ReadFromFile(training, "bdt");
            roc[b] = tmva.fROCIntegral;
            rankings[b].Add(tmva);
        } catch (const std::exception& error) {
            std::printf("%s: %s\n", training.c_str(), error.what());
        }
    }
    std::set<std::string> calibrationsSeen;

    for (size_t c = 0; c < names.size(); c++) {
        Pair pair;
        // <calibration run>/<background run>, or the calibration run alone (no background)
        const size_t slash = names[c].find('/');
        pair.name = names[c].substr(0, slash);
        if (slash != std::string::npos) pair.background = names[c].substr(slash + 1);
        pair.firstOfCalibration = calibrationsSeen.insert(pair.name).second;
        pair.calibrationTrained = !hasTraining || trainingRuns.count(pair.name) > 0;
        pair.trained = pair.background.empty() ? pair.calibrationTrained
                                               : !hasTraining || trainingRuns.count(pair.background) > 0;
        const std::string base = directory + "/Dataset_";
        const std::string calibrationFile =
            base + "Calibration" + pair.name + "_" + gKind + "_Calibrated.root";
        // A dataset of a run: Dataset_<sample>_<kind>_<stage>.root
        auto backgroundFile = [&](const std::string& sample, const std::string& stage) {
            return base + sample + "_" + gKind + "_" + stage + ".root";
        };
        const std::string backgroundSample = "Background" + pair.background;
        const std::string tag = pair.name + "_" + pair.background;

        // Calibration: the peak in ADC and in keV in the fiducial region r < 1 cm, the gain of each file
        auto gain = std::make_unique<TGraphErrors>();
        auto resolution = std::make_unique<TGraph>();
        {
            TRestDataSet calibration(calibrationFile);
            pair.calibrationHours = calibration.GetTotalTime() / 3600;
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
            pair.calibrationEntries = *entries;
            pair.peakADC = FitPeak(*raw, 0, 20000).first;
            const auto [mean, sigma] = FitPeak(*energy, 4, 8);
            pair.peakEnergy = mean;
            pair.fwhm = 2.355 * sigma / mean * 100;
            pair.calibrationSpectrum = Detach(*energy, "cal" + tag);
            auto spectrum = pair.calibrationSpectrum.get();
            if (spectrum->Integral() > 0) spectrum->Scale(1 / spectrum->Integral());
            pair.calibrationHitmap = Detach(*hitmap, "calHitmap" + tag);
            CountWithoutSelection(calibration, pair.calibrationPeakCounts, nullptr);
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
                pair.files.push_back(file);
            }
        }
        gains.push_back(std::move(gain));
        resolutions.push_back(std::move(resolution));
        // The background: its files, its time (of the runs, the same in the selected datasets) and the
        // hitmap before the selections in the region of interest
        double seconds = 0;
        if (!pair.background.empty() && Exists(backgroundFile(backgroundSample, "Calibrated"))) {
            TRestDataSet background(backgroundFile(backgroundSample, "Calibrated"));
            seconds = background.GetTotalTime();
            pair.backgroundFiles = background.GetRuns().size();
            auto hitmap = background.GetDataFrame()
                              .Filter(roi)
                              .Define("x", kPositionX)
                              .Define("y", kPositionY)
                              .Histo2D(hitmapModel, "x", "y");
            pair.backgroundHitmap = Detach(*hitmap, "bkgHitmap" + tag);
            CountWithoutSelection(background, pair.backgroundPeakCounts, pair.noSelectionCounts);
            // The efficiency of the veto cut alone on the calibration, the background under the peaks
            // subtracted as for the selections
            const double scale = pair.calibrationHours * 3600 / seconds;
            for (int v = 0; v < 2; v++) {
                for (size_t w = 0; w < kEfficiencyWindows.size(); w++) {
                    auto& e = pair.noSelectionEfficiency[v][w];
                    e.total = pair.calibrationPeakCounts[0][w] - scale * pair.backgroundPeakCounts[0][w];
                    e.passed = pair.calibrationPeakCounts[v][w] - scale * pair.backgroundPeakCounts[v][w];
                }
            }
        }
        pair.backgroundHours = seconds / 3600;

        // Each method: the cut at 80 % of the calibration, the efficiency on it, and the background left
        // (without and with the veto cut); a BDT, also in the events of odd and of even eventID
        for (size_t b = 0; b < kMethods.size(); b++) {
            const Method& method = kMethods[b];
            const std::string calibrationScores = backgroundFile("Calibration" + pair.name, method.name);
            if (!Exists(calibrationScores)) continue;
            const FoldCuts cut = Cut(calibrationScores, method.score, method.bdt);
            pair.bdtCut[b] = cut;
            const std::string backgroundScores = backgroundFile(backgroundSample, method.name);
            const std::string selectedFile = backgroundFile(backgroundSample, method.selected);
            if (std::isnan(cut[0]) || std::isnan(cut[1]) || seconds <= 0 || !Exists(backgroundScores) ||
                !Exists(selectedFile)) {
                continue;
            }
            const std::string methodTag = Form("%s_%zu", tag.c_str(), b);
            auto left = CountSelected(selectedFile, roi, nBins, "bkg" + methodTag);
            // Efficiency on the calibration at its peaks, the background under them subtracted (the
            // background classified by the same method, scaled by the time of the calibration: the same
            // fraction of the events in both)
            auto cal = CountScores(calibrationScores, method.score, cut, "cal" + methodTag);
            auto bkg = CountScores(backgroundScores, method.score, cut, "bkgScores" + methodTag);
            const double scale = pair.calibrationHours * 3600 / seconds;
            for (int v = 0; v < 2; v++) {
                for (size_t w = 0; w < kEfficiencyWindows.size(); w++) {
                    auto& e = pair.efficiency[b][v][w];
                    e.total = cal.counts[w][v][0] - scale * bkg.counts[w][v][0];
                    e.passed = cal.counts[w][v][1] - scale * bkg.counts[w][v][1];
                }
                pair.calibrationPassed[b][v] = std::move(cal.passed[v]);
                for (size_t p = 0; p < kParities.size(); p++) {
                    pair.parityEfficiency[b][v][p] = {cal.parity[v][p][0], cal.parity[v][p][1]};
                }
                for (size_t w = 0; w < kWindows.size(); w++) {
                    for (size_t p = 0; p < kParities.size(); p++) {
                        pair.parityCounts[b][v][w][p] = left.parity[w][v][p];
                    }
                }
            }
            pair.calibrationAll[b] = std::move(cal.all);
            pair.selected[b] = true;
            pair.seconds[b] = seconds;
            for (size_t r = 0; r < kRadii.size(); r++) {
                const double area = AreaCm2(kRadii[r]);
                for (size_t w = 0; w < kWindows.size(); w++) {
                    const double width = kWindows[w].second - kWindows[w].first;
                    for (int v = 0; v < 2; v++) {
                        pair.counts[b][v][r][w] =
                            MakeCounts(left.counts[r][w][v], seconds, area, width);
                    }
                }
                for (int v = 0; v < 2; v++) {
                    auto& h = left.spectra[r][v];
                    h->Sumw2();
                    h->Scale(1 / (seconds * area * kBinWidth));
                    pair.spectra[b][v][r] = std::move(h);
                }
            }
            for (int v = 0; v < 2; v++) {
                pair.selectedX[b][v] = left.x[v];
                pair.selectedY[b][v] = left.y[v];
            }
        }
        pairs.push_back(std::move(pair));
    }

    // Tables
    const std::string folder = directory == "." ? gSystem->WorkingDirectory() : directory;
    std::printf("\nPairs of %s in %s: each background run with its calibration run, <calibration>/"
                "<background>\nin the tables and the figures\n",
                pairsFile.c_str(), folder.c_str());
    std::printf("%-15s %11s %10s %7s\n", "Pair", "Calibration", "Background", "Files");
    for (const auto& c : pairs) {
        std::printf("%-15s %11s %10s %7zu\n", c.Label().c_str(), c.name.c_str(),
                    c.background.empty() ? "none" : c.background.c_str(), c.backgroundFiles);
    }

    std::printf("\nCalibrations (r < 1 cm); cuts at 80 %% of the calibration with the energy ratio cut (as "
                "Selection.yaml):\nBDT score, odd/even eventID (a cut per fold); log odds max, the total "
                "log odds of the 80 %%\nof the calibration with the lowest\n");
    std::printf("Gain RMS: the spread of the 55Fe peak in ADC of the files of the calibration\n");
    std::printf("%-11s %7s %8s %5s %8s %8s %7s %6s %15s %15s %12s\n", "Calibration", "Cal h", "Cal ev",
                "Files", "Peak ADC", "Gain RMS", "E keV", "FWHM%", "Cut MM+vetoes", "Cut MM only",
                "Log odds max");
    for (const auto& c : pairs) {
        if (!c.firstOfCalibration) continue;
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
        const std::string gainRMS = std::isnan(rms) ? "-" : Form("%.1f%%", rms);
        const std::string cutBDT = Form("%.3f/%.3f", c.bdtCut[0][0], c.bdtCut[0][1]);
        const std::string cutBDTMM = Form("%.3f/%.3f", c.bdtCut[1][0], c.bdtCut[1][1]);
        std::printf("%-11s %7.1f %8lld %5zu %8.0f %8s %7.2f %6.1f %15s %15s %12.2f\n", c.name.c_str(),
                    c.calibrationHours, c.calibrationEntries, c.files.size(), c.peakADC, gainRMS.c_str(),
                    c.peakEnergy, c.fwhm, cutBDT.c_str(), cutBDTMM.c_str(), -c.bdtCut[2][0]);
    }

    // Each file of the calibrations: the 55Fe peak of the main track in r < 1 cm (ADC) and its FWHM
    std::printf("\nCalibration files (r < 1 cm; start in UTC; - fewer than 100 events)\n");
    std::printf("%6s %4s %16s %6s %7s %9s %6s\n", "Run", "Sub", "Start", "Hours", "Events", "Peak ADC",
                "FWHM%");
    for (const auto& c : pairs) {
        if (!c.firstOfCalibration) continue;
        for (const auto& f : c.files) {
            std::printf("%6d %4d %16s %6.2f %7lld", f.run, f.subRun, Date(f.start).c_str(), f.seconds / 3600,
                        f.events);
            if (std::isnan(f.peak)) {
                std::printf(" %9s %6s\n", "-", "-");
            } else {
                std::printf(" %9.0f %6.1f\n", f.peak, f.fwhm);
            }
        }
    }

    // The selections
    std::printf("\nSelections, cut at 80 %% of the calibration of each pair at the 55Fe peak. The BDTs are "
                "trained once\nwith all the runs of the pairs (calibrations as signal, backgrounds in "
                "1-10 keV as background),\ntwo per BDT: the one trained with the even eventIDs classifies "
                "the odd ones and the other way round\n"
                "  BDT MM+vetoes       BDT of the observables of the Micromegas and of the vetoes\n"
                "  BDT MM only         BDT of the observables of the Micromegas only, the vetoes not used\n"
                "  BDT MM + veto cut   BDT MM only and no two veto peaks within 0.5 us at the trigger, "
                "none over\n                      1400 ADC (vetoCoincidentTrigger == 0 && "
                "vetoLargeTrigger == 0)\n"
                "  Log odds            log odds of the Micromegas (LogOdds.yaml: the PDFs of the "
                "calibration, no\n                      training with the background), all the events, "
                "the vetoes not used\n"
                "  Log odds + veto cut log odds and the veto cut\n");

    // The BDTs: ROC integral, and their observables sorted by importance
    const std::array<const char*, 2> bdtNames = {"BDT MM+vetoes", "BDT MM only"};
    std::printf("\nROC integral (test sample of the training): BDT MM+vetoes %.4f, BDT MM only %.4f\n",
                roc[0], roc[1]);
    for (size_t b = 0; b < kNBDTs; b++) {
        auto& ranking = rankings[b];
        if (ranking.observables.empty()) continue;
        std::printf("\nObservables of the %s, sorted by their importance in the BDT (sum 1), and their "
                    "separation\nbetween signal and background (0: the same distributions, 1: disjoint)\n",
                    bdtNames[b]);
        std::printf("%-36s %10s %10s\n", "Observable", "Importance", "Separation");
        for (const auto& name : ranking.Sorted()) {
            std::printf("%-36s %10.3f %10.3f\n", name.c_str(), Ranking::Mean(ranking.importance[name]),
                        Ranking::Mean(ranking.separation[name]));
        }
    }

    // Efficiency of each selection on the calibration at its two peaks
    std::printf("\nEfficiency (%%) of the selections on the calibration (r < 1 cm): at the 55Fe peak (6 keV, "
                "4-8 keV,\nwhere the cut of the BDT is set at 80 %%) and at the argon escape peak (3 keV, "
                "2.5-3.5 keV); the\nbackground under the peaks (classified by the same method, scaled by "
                "time) subtracted; binomial\nerrors. All: each calibration once\n");
    std::printf("%-15s", "");
    for (size_t s : shownSelections) std::printf(" %-25s", kSelections[s].name);
    std::printf("\n%-15s", "Pair");
    for (size_t i = 0; i < shownSelections.size(); i++) {
        std::printf(" %12s %12s", kEfficiencyNames[0], kEfficiencyNames[1]);
    }
    std::printf("\n");
    Efficiency allEfficiencies[kNSelections][2];  // [selection][window]
    for (const auto& c : pairs) {
        std::printf("%-15s", c.Label().c_str());
        for (size_t s : shownSelections) {
            for (size_t w = 0; w < kEfficiencyWindows.size(); w++) {
                const auto& e = c.efficiency[kSelections[s].bdt][kSelections[s].vetoCut][w];
                std::printf(" %12s", EfficiencyCell(e).c_str());
                if (!c.firstOfCalibration) continue;
                allEfficiencies[s][w].total += e.total;
                allEfficiencies[s][w].passed += e.passed;
            }
        }
        std::printf("\n");
    }
    std::printf("%-15s", "All");
    for (size_t s : shownSelections) {
        for (size_t w = 0; w < kEfficiencyWindows.size(); w++) {
            std::printf(" %12s", EfficiencyCell(allEfficiencies[s][w]).c_str());
        }
    }
    std::printf("\n");

    // The check of the training of the BDTs: the events of odd eventID (scored by the BDT trained with the
    // even ones) against those of even eventID (scored by the BDT trained with the odd ones)
    const size_t checkWindow = kWindows.size() - 1;
    std::printf("\nCheck of the training of the BDTs: the events of odd eventID (scored by the BDT trained "
                "with the\neven ones) and of even eventID (by the BDT trained with the odd ones), the same "
                "within their\nerrors if both BDTs are equivalent. Efficiency (%%) at the 55Fe peak (r < 1 "
                "cm, 4-8 keV, the\nbackground not subtracted) and background counts in r < %.0f cm, "
                "%.0f-%.0f keV (the window of\nthe training); Odd - even: their difference in standard "
                "deviations (all the pairs)\n",
                kRadii.back() / 10, kWindows[checkWindow].first, kWindows[checkWindow].second);
    bool anyAdded = false;
    for (const auto& c : pairs) anyAdded = anyAdded || !c.trained;
    if (anyAdded) {
        std::printf("Pairs marked *: their background added after the training of the BDTs (APPEND=1), "
                    "never in the\nsamples of the training: not in All nor in Odd - even (nor a "
                    "calibration added)\n");
    }
    std::printf("%-15s", "");
    for (size_t s : shownSelections) {
        if (kSelections[s].bdt < kNBDTs) std::printf(" %-41s", kSelections[s].name);
    }
    std::printf("\n%-15s", "Pair");
    for (size_t s : shownSelections) {
        if (kSelections[s].bdt >= kNBDTs) continue;
        std::printf(" %12s %12s %7s %7s", "6 keV odd", "6 keV even", "Bkg odd", "even");
    }
    std::printf("\n");
    Efficiency allParity[kNSelections][2];  // [selection][odd, even]
    double allParityCounts[kNSelections][2] = {};
    std::set<std::string> parityCalibrations;  // the calibrations of the training already summed
    for (const auto& c : pairs) {
        std::printf("%-15s", (c.Label() + (c.trained ? "" : " *")).c_str());
        const bool sumCalibration = c.calibrationTrained && parityCalibrations.insert(c.name).second;
        for (size_t s : shownSelections) {
            const auto [b, v, name] = kSelections[s];
            if (b >= kNBDTs) continue;
            for (size_t p = 0; p < kParities.size(); p++) {
                const auto& e = c.parityEfficiency[b][v][p];
                std::printf(" %12s", EfficiencyCell(e).c_str());
                if (!sumCalibration) continue;
                allParity[s][p].total += e.total;
                allParity[s][p].passed += e.passed;
            }
            for (size_t p = 0; p < kParities.size(); p++) {
                if (!c.selected[b]) {
                    std::printf(" %7s", "-");
                    continue;
                }
                std::printf(" %7.0f", c.parityCounts[b][v][checkWindow][p]);
                if (c.trained) allParityCounts[s][p] += c.parityCounts[b][v][checkWindow][p];
            }
        }
        std::printf("\n");
    }
    std::printf("%-15s", "All");
    for (size_t s : shownSelections) {
        if (kSelections[s].bdt >= kNBDTs) continue;
        for (size_t p = 0; p < kParities.size(); p++) {
            std::printf(" %12s", EfficiencyCell(allParity[s][p]).c_str());
        }
        for (size_t p = 0; p < kParities.size(); p++) std::printf(" %7.0f", allParityCounts[s][p]);
    }
    std::printf("\n%-15s", "Odd - even");
    for (size_t s : shownSelections) {
        if (kSelections[s].bdt >= kNBDTs) continue;
        const auto& odd = allParity[s][0];
        const auto& even = allParity[s][1];
        const double error = std::hypot(odd.Error(), even.Error());
        const double sum = allParityCounts[s][0] + allParityCounts[s][1];
        const double countsSigma = (allParityCounts[s][0] - allParityCounts[s][1]) / std::sqrt(sum);
        const std::string efficiencyCell =
            error > 0 ? std::string(Form("%+.1f sd", (odd.Value() - even.Value()) / error)) : "-";
        const std::string countsCell = sum > 0 ? std::string(Form("%+.1f sd", countsSigma)) : "-";
        std::printf(" %25s %15s", efficiencyCell.c_str(), countsCell.c_str());
    }
    std::printf("\n");

    // Background: a table per fiducial region and energy window, a column per selection (counts and rate)
    std::printf("\nBackground: each cell the counts and the rate (c/keV/cm2/s) +- its statistical error "
                "(sqrt of the\ncounts); without counts, < the 68 %% upper limit; - the selection is missing "
                "(no Dataset_Background\n<B>_<kind>_<method>_Selected.root); Bkg h: the time of the runs\n");
    Counts allCounts[2][2][kNSelections];  // all the pairs: [radius][window][selection]
    double allHours = 0;
    for (size_t r = 0; r < kRadii.size(); r++) {
        for (size_t w = 0; w < kWindows.size(); w++) {
            const double area = AreaCm2(kRadii[r]);
            const double width = kWindows[w].second - kWindows[w].first;
            std::printf("\nBackground in r < %.0f cm (%.2f cm2), %.0f-%.0f keV\n", kRadii[r] / 10, area,
                        kWindows[w].first, kWindows[w].second);
            std::printf("%-15s %7s", "Pair", "Bkg h");
            for (size_t s : shownSelections) std::printf(" %26s", kSelections[s].name);
            std::printf("\n");
            double totals[kNSelections] = {}, seconds[kNSelections] = {}, hours = 0;
            for (const auto& c : pairs) {
                std::printf("%-15s %7.1f", c.Label().c_str(), c.backgroundHours);
                if (c.backgroundHours <= 0) {
                    std::printf("  no background (Dataset_Background%s_%s_Calibrated.root)\n",
                                c.background.empty() ? "<run>" : c.background.c_str(), gKind.c_str());
                    continue;
                }
                hours += c.backgroundHours;
                for (size_t s : shownSelections) {
                    const auto [b, v, name] = kSelections[s];
                    if (!c.selected[b]) {
                        std::printf(" %26s", "-");
                        continue;
                    }
                    seconds[s] += c.seconds[b];
                    const auto& k = c.counts[b][v][r][w];
                    std::printf(" %26s", Cell(k).c_str());
                    totals[s] += k.counts;
                }
                std::printf("\n");
            }
            // All the pairs with each selection
            std::printf("%-15s %7.1f", "All", hours);
            allHours = hours;
            for (size_t s : shownSelections) {
                const auto t = MakeCounts(totals[s], seconds[s], area, width);
                if (seconds[s] > 0) allCounts[r][w][s] = t;
                std::printf(" %26s", seconds[s] > 0 ? Cell(t).c_str() : "-");
            }
            std::printf("\n");
        }
    }

    // The final numbers: all the pairs with each selection, the efficiency on the calibrations and the
    // background in each fiducial region and energy window (counts and rate), in the log and on page 0
    std::vector<std::string> finalNumbers;
    finalNumbers.push_back(Form("Final numbers: %zu pairs, %.1f h of background, the cut at 80 %% of the "
                                "calibration of each pair",
                                pairs.size(), allHours));
    finalNumbers.push_back(Form("%-22s %13s %13s", "Selection", "Eff. 6 keV %", "Eff. 3 keV %"));
    for (size_t r = 0; r < kRadii.size(); r++) {
        for (size_t w = 0; w < kWindows.size(); w++) {
            const std::string region =
                Form("r < %.0f cm, %.0f-%.0f keV", kRadii[r] / 10, kWindows[w].first, kWindows[w].second);
            finalNumbers.back() += Form(" %22s", region.c_str());
        }
    }
    for (size_t s : shownSelections) {
        std::string line = Form("%-22s %13s %13s", kSelections[s].name,
                                EfficiencyCell(allEfficiencies[s][0]).c_str(),
                                EfficiencyCell(allEfficiencies[s][1]).c_str());
        for (size_t r = 0; r < kRadii.size(); r++) {
            for (size_t w = 0; w < kWindows.size(); w++) {
                const Counts& k = allCounts[r][w][s];
                line += Form(" %22s", FinalCell(k).c_str());
            }
        }
        finalNumbers.push_back(line);
    }
    // Without a selection, and with the veto cut alone (with vetoes)
    for (int v = 0; v < (gVetoes ? 2 : 1); v++) {
        Efficiency efficiency[2];
        double counts[2][2] = {}, seconds = 0;
        for (const auto& c : pairs) {
            if (c.backgroundHours <= 0) continue;
            seconds += c.backgroundHours * 3600;
            for (size_t r = 0; r < kRadii.size(); r++) {
                for (size_t w = 0; w < kWindows.size(); w++) counts[r][w] += c.noSelectionCounts[v][r][w];
            }
            if (!c.firstOfCalibration) continue;
            for (size_t w = 0; w < kEfficiencyWindows.size(); w++) {
                efficiency[w].total += c.noSelectionEfficiency[v][w].total;
                efficiency[w].passed += c.noSelectionEfficiency[v][w].passed;
            }
        }
        std::string line = Form("%-22s %13s %13s", v == 0 ? "No selection" : "Veto cut only",
                                EfficiencyCell(efficiency[0]).c_str(), EfficiencyCell(efficiency[1]).c_str());
        for (size_t r = 0; r < kRadii.size(); r++) {
            for (size_t w = 0; w < kWindows.size(); w++) {
                const auto k = MakeCounts(counts[r][w], seconds, AreaCm2(kRadii[r]),
                                          kWindows[w].second - kWindows[w].first);
                line += Form(" %22s", FinalCell(k).c_str());
            }
        }
        finalNumbers.push_back(line);
    }
    finalNumbers.push_back(
        "Background: counts and rate (c/keV/cm2/s); without counts, < the 68 % upper limit. Veto cut only: "
        "no");
    finalNumbers.push_back(
        "selection but the veto cut (no two veto peaks within 0.5 us at the trigger, none over 1400 ADC)");
    std::printf("\n");
    for (const auto& line : finalNumbers) std::printf("%s\n", line.c_str());

    // Plots
    TCanvas canvas("summary", "IAXO-D1 pairs", 1200, 800);
    canvas.Print((outputFileName + "[").c_str());
    std::vector<std::unique_ptr<TObject>> keep;  // objects drawn on the current page

    // 0. The final numbers, in a monospace font
    canvas.Clear();
    for (size_t i = 0; i < finalNumbers.size(); i++) {
        auto text = std::make_unique<TLatex>(0.02, 0.9 - 0.05 * i, finalNumbers[i].c_str());
        text->SetNDC();
        text->SetTextFont(82);
        text->SetTextSize(0.016);
        text->Draw();
        keep.push_back(std::move(text));
    }
    canvas.Print(outputFileName.c_str());
    keep.clear();

    // 1. Calibration spectra
    canvas.Clear();
    auto calibrationLegend = std::make_unique<TLegend>(0.12, 0.55, 0.42, 0.88);
    bool first = true;
    for (size_t c = 0; c < pairs.size(); c++) {
        if (!pairs[c].firstOfCalibration) continue;
        auto h = pairs[c].calibrationSpectrum.get();
        h->SetTitle("Calibrations (r < 1 cm);Energy (keV);Fraction of the events");
        h->SetLineColor(kColors[c % kColors.size()]);
        h->Draw(first ? "hist" : "hist same");
        first = false;
        calibrationLegend->AddEntry(h,
                                    Form("%s: %.2f keV, FWHM %.1f %%", pairs[c].name.c_str(),
                                         pairs[c].peakEnergy, pairs[c].fwhm),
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
        for (size_t c = 0; c < pairs.size(); c++) {
            if (!pairs[c].firstOfCalibration) continue;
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
        // Room at the top for the legend, a row of the calibrations
        const double yMax = TMath::MaxElement(all->GetN(), all->GetY());
        const double yMin = TMath::MinElement(all->GetN(), all->GetY());
        if (panel == 1) {
            all->SetMinimum(0);
            all->SetMaximum(1.5 * yMax);
        } else {
            all->SetMinimum(yMin - 0.1 * (yMax - yMin));
            all->SetMaximum(yMax + 0.5 * (yMax - yMin));
        }
        auto legend = std::make_unique<TLegend>(0.11, 0.78, 0.89, 0.88);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        for (size_t c = 0; c < pairs.size(); c++) {
            TGraph* g = panel == 0 ? static_cast<TGraph*>(gains[c].get()) : resolutions[c].get();
            if (g->GetN() == 0 || !pairs[c].firstOfCalibration) continue;
            g->SetMarkerStyle(20);
            g->SetMarkerColor(kColors[c % kColors.size()]);
            g->SetLineColor(kColors[c % kColors.size()]);
            g->Draw("P same");
            legend->AddEntry(g, pairs[c].name.c_str(), "p");
        }
        legend->SetNColumns(std::max(1, legend->GetListOfPrimitives()->GetSize()));
        legend->SetTextSize(0.06);
        legend->Draw();
        keep.push_back(std::move(all));
        keep.push_back(std::move(legend));
    }
    canvas.Print(outputFileName.c_str());
    keep.clear();

    // 3. The calibrations (r < 1 cm, each calibration once) before and after each selection, and the
    // efficiency against the energy (the background under the peaks not subtracted here). The events of each
    // method are its reference; drawn, those left scaled to the events of the log odds
    {
        std::vector<std::unique_ptr<TH1D>> allBy, passed;  // [method], [selection]
        for (size_t b = 0; b < kMethods.size(); b++) {
            allBy.push_back(
                std::make_unique<TH1D>(Form("calAll%zu", b), "", kCalibrationBins, 0, kCalibrationMax));
            allBy.back()->SetDirectory(nullptr);
        }
        for (size_t s = 0; s < kSelections.size(); s++) {
            passed.push_back(
                std::make_unique<TH1D>(Form("calPassed%zu", s), "", kCalibrationBins, 0, kCalibrationMax));
            passed.back()->SetDirectory(nullptr);
        }
        for (const auto& c : pairs) {
            if (!c.firstOfCalibration) continue;
            for (size_t b = 0; b < kMethods.size(); b++) {
                if (c.calibrationAll[b]) allBy[b]->Add(c.calibrationAll[b].get());
            }
            for (size_t s = 0; s < kSelections.size(); s++) {
                const auto& h = c.calibrationPassed[kSelections[s].bdt][kSelections[s].vetoCut];
                if (h) passed[s]->Add(h.get());
            }
        }
        // All the events: those of the log odds, or of the first method with events
        size_t reference = kMethods.size() - 1;
        for (size_t b = 0; b < kMethods.size() && allBy[reference]->GetEntries() == 0; b++) reference = b;
        TH1D* all = allBy[reference].get();
        std::vector<std::unique_ptr<TH1D>> shownPassed;  // [selection], scaled to all the events
        for (size_t s = 0; s < kSelections.size(); s++) {
            shownPassed.push_back(Detach(*passed[s], Form("calPassedShown%zu", s)));
            const double events = allBy[kSelections[s].bdt]->Integral();
            if (events > 0) shownPassed.back()->Scale(all->Integral() / events);
        }
        canvas.Clear();
        canvas.Divide(1, 2);
        canvas.cd(1);
        all->SetTitle("Calibrations (r < 1 cm) before and after the selections;Energy (keV);Events");
        all->SetLineColor(kBlack);
        all->SetLineWidth(2);
        all->Draw("hist");
        // Wide enough for the longest entry (the symbol in 12 % of the width), left of the 55Fe peak
        auto legend = std::make_unique<TLegend>(0.1, 0.45, 0.5, 0.88);
        legend->SetMargin(0.12);
        legend->AddEntry(all, "All", "l");
        // The selections whose datasets are missing are left out
        std::vector<size_t> shown;
        for (size_t s : shownSelections) {
            if (!std::isnan(allEfficiencies[s][0].Value())) shown.push_back(s);
        }
        for (size_t s : shown) {
            shownPassed[s]->SetLineColor(kSelectionColors[s]);
            shownPassed[s]->SetLineWidth(2);
            shownPassed[s]->Draw("hist same");
            legend->AddEntry(shownPassed[s].get(),
                             Form("%s: %s %s %%, %s %s %%", kSelections[s].name, kEfficiencyNames[0],
                                  EfficiencyCell(allEfficiencies[s][0]).c_str(), kEfficiencyNames[1],
                                  EfficiencyCell(allEfficiencies[s][1]).c_str()),
                             "l");
        }
        legend->SetTextSize(0.032);
        legend->Draw();
        canvas.cd(2);
        gPad->SetGridy();
        auto efficiencyLegend = std::make_unique<TLegend>(0.12, 0.7, 0.4, 0.88);
        for (size_t s : shown) {
            auto ratio = std::make_unique<TGraphAsymmErrors>();
            // The bins without events are skipped (a warning each time, not written)
            const int level = gErrorIgnoreLevel;
            gErrorIgnoreLevel = kError;
            ratio->Divide(passed[s].get(), allBy[kSelections[s].bdt].get(), "cl=0.683 b(1,1) mode");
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
    canvas.Divide(shownSelections.size(), kRadii.size());
    for (size_t r = 0; r < kRadii.size(); r++) {
        for (size_t i = 0; i < shownSelections.size(); i++) {
            const size_t s = shownSelections[i];
            const auto [b, v, name] = kSelections[s];
            canvas.cd(r * shownSelections.size() + i + 1);
            gPad->SetLogy();
            // All the pairs: their rates weighted by their time
            double seconds = 0;
            const std::string title =
                Form("%s, r < %.0f cm;Energy (keV);Rate (c/keV/cm^{2}/s)", name, kRadii[r] / 10);
            auto sum = std::make_unique<TH1D>(Form("sum_%zu_%zu", s, r), title.c_str(), nBins, 0, 14);
            sum->SetDirectory(nullptr);
            sum->Sumw2();
            for (const auto& c : pairs) {
                auto h = c.spectra[b][v][r].get();
                if (!h) continue;
                sum->Add(h, c.seconds[b]);
                seconds += c.seconds[b];
            }
            if (seconds > 0) sum->Scale(1 / seconds);
            sum->SetLineColor(kBlack);
            sum->SetLineWidth(2);
            sum->SetMaximum(10 * std::max(sum->GetMaximum(), 1e-8));
            // Below the lowest filled bin: the rate of one count scales as 1 / r^2, a fixed minimum hides
            // the single counts of the larger regions
            double lowest = 1e9;
            for (int bin = 1; bin <= sum->GetNbinsX(); bin++) {
                const double content = sum->GetBinContent(bin);
                if (content > 0) lowest = std::min(lowest, content);
            }
            sum->SetMinimum(lowest < 1e9 ? lowest / 3 : 1e-8);
            sum->Draw("hist");
            sum->Draw("E same");
            keep.push_back(std::move(sum));
        }
    }
    canvas.Print(outputFileName.c_str());
    keep.clear();

    // 5. Rate of each pair: a panel per energy window; per fiducial region, the selections of
    // kRateSelections
    canvas.Clear();
    canvas.Divide(2, 1);
    std::vector<std::unique_ptr<TGraphAsymmErrors>> graphs;
    for (size_t w = 0; w < kWindows.size(); w++) {
        canvas.cd(w + 1);
        gPad->SetLogy();
        double minimum = 1e9, maximum = 0;
        // Above the points: the frame up to 30 times the highest upper limit (logarithmic scale)
        auto legend = std::make_unique<TLegend>(0.35, 0.62, 0.89, 0.89);
        legend->SetMargin(0.1);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        const size_t firstGraph = graphs.size();
        int index = 0;
        for (size_t r = 0; r < kRadii.size(); r++) {
            for (size_t s : gVetoes ? std::vector<size_t>(kRateSelections.begin(), kRateSelections.end())
                                    : shownSelections) {
                const auto [b, v, name] = kSelections[s];
                auto graph = std::make_unique<TGraphAsymmErrors>();
                for (size_t c = 0; c < pairs.size(); c++) {
                    if (!pairs[c].selected[b]) continue;
                    const Counts& k = pairs[c].counts[b][v][r][w];
                    if (k.high <= 0) continue;
                    // A pair without counts at a tenth of its upper limit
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
                                            Form("Background in %.0f-%.0f keV;Pair;Rate (c/keV/cm^{2}/s)",
                                                 kWindows[w].first, kWindows[w].second),
                                            pairs.size(), -0.5, pairs.size() - 0.5);
        frame->SetDirectory(nullptr);
        for (size_t c = 0; c < pairs.size(); c++) {
            frame->GetXaxis()->SetBinLabel(c + 1, pairs[c].Label().c_str());
        }
        frame->SetMinimum(minimum < 1e9 ? minimum : 1e-8);
        frame->SetMaximum(maximum > 0 ? 30 * maximum : 1e-3);
        frame->Draw("AXIS");
        for (size_t g = firstGraph; g < graphs.size(); g++) graphs[g]->Draw("P same");
        legend->SetTextSize(0.028);
        legend->Draw();
        keep.push_back(std::move(frame));
        keep.push_back(std::move(legend));
    }
    canvas.Print(outputFileName.c_str());
    keep.clear();

    // 6. Hitmaps of all the runs (all the pairs summed), with the fiducial rings: the calibrations and
    // the background before the selections in the region of interest (a page each, logarithmic scale), and
    // the events left by each selection in the region of interest
    gStyle->SetPalette(kBird);
    const std::string roiName = Form("%.0f-%.0f keV", kWindows[0].first, kWindows[0].second);
    for (int panel = 0; panel < 2; panel++) {
        canvas.Clear();
        SquareFrame(1200, 800, 0.8, 0.2);
        auto h = std::make_unique<TH2D>(Form("hitmap%d", panel), "", kHitmapBins, -kReadoutHalfSize,
                                        kReadoutHalfSize, kHitmapBins, -kReadoutHalfSize, kReadoutHalfSize);
        h->SetDirectory(nullptr);
        for (const auto& c : pairs) {
            if (panel == 0 && !c.firstOfCalibration) continue;
            const TH2D* source = panel == 0 ? c.calibrationHitmap.get() : c.backgroundHitmap.get();
            if (source) h->Add(source);
        }
        h->SetTitle(panel == 0 ? "Calibrations, all the runs;X (mm);Y (mm);Events"
                               : Form("Background before the selections, %s, all the runs;X (mm);Y (mm);"
                                      "Events",
                                      roiName.c_str()));
        // The bin with the most events (e.g. a noisy spot of the background), in the log
        int binX = 0, binY = 0, binZ = 0;
        h->GetMaximumBin(binX, binY, binZ);
        std::printf("%s hitmap: the most events, %.0f of %.0f, in the bin at x = %.2f mm, y = %.2f mm\n",
                    panel == 0 ? "Calibration" : "Background", h->GetBinContent(binX, binY), h->Integral(),
                    h->GetXaxis()->GetBinCenter(binX), h->GetYaxis()->GetBinCenter(binY));
        h->GetZaxis()->SetTitleOffset(1.2);
        gPad->SetLogz();
        h->Draw("colz");
        DrawRings(keep, 0.03);
        canvas.Print(outputFileName.c_str());
        gPad->SetLogz(0);
        keep.push_back(std::move(h));
        keep.clear();
    }
    canvas.Clear();
    canvas.Divide(shownSelections.size(), 1);
    for (size_t i = 0; i < shownSelections.size(); i++) {
        const size_t s = shownSelections[i];
        const auto [b, v, name] = kSelections[s];
        canvas.cd(i + 1);
        SquareFrame(400, 800, 0.4, 0.17);
        auto frame = std::make_unique<TH2D>(Form("hitmapFrame%zu", s),
                                            Form("After %s, %s;X (mm);Y (mm)", name, roiName.c_str()), 1,
                                            -kReadoutHalfSize, kReadoutHalfSize, 1, -kReadoutHalfSize,
                                            kReadoutHalfSize);
        frame->SetDirectory(nullptr);
        frame->Draw("AXIS");
        DrawRings(keep, 0.04);
        // The events of all the pairs
        std::vector<double> x, y;
        for (const auto& c : pairs) {
            x.insert(x.end(), c.selectedX[b][v].begin(), c.selectedX[b][v].end());
            y.insert(y.end(), c.selectedY[b][v].begin(), c.selectedY[b][v].end());
        }
        if (!x.empty()) {
            auto points = std::make_unique<TGraph>(x.size(), x.data(), y.data());
            points->SetMarkerStyle(20);
            points->SetMarkerSize(0.6);
            points->SetMarkerColor(kBlue + 1);
            points->Draw("P same");
            keep.push_back(std::move(points));
        }
        auto events = std::make_unique<TLatex>(0.17, 0.2, Form("Events: %zu", x.size()));
        events->SetNDC();
        events->SetTextSize(0.05);
        events->Draw();
        keep.push_back(std::move(frame));
        keep.push_back(std::move(events));
    }
    canvas.Print(outputFileName.c_str());
    keep.clear();

    // 7. The observables of each BDT: their importance and separation, the most important on top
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
        // An empty row at the bottom for the legend (it hid the bars of the last observables)
        auto importance = std::make_unique<TH1D>(Form("importance%zu", b),
                                                 Form("%s;;Importance, separation", b == 0 ? "BDT MM+vetoes" :
                                                                                             "BDT MM only"),
                                                 n + 1, 0, n + 1);
        auto separation = std::make_unique<TH1D>(Form("separation%zu", b), "", n + 1, 0, n + 1);
        importance->SetDirectory(nullptr);
        separation->SetDirectory(nullptr);
        for (int i = 0; i < n; i++) {
            // The most important at the top of the horizontal bars, the first bin empty (the legend)
            const int bin = n + 1 - i;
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
        auto legend = std::make_unique<TLegend>(0.45, 0.11, 0.96, 0.15);
        legend->SetNColumns(2);
        legend->SetBorderSize(0);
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
