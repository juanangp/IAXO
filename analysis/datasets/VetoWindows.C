// Veto peaks out of the window of the veto cut (cuts.yaml: vetoes, the window of the trigger, -1 to 3 us):
// is there veto activity before or after the trigger correlated with the background left by the selection?
// For each pair of the file of pairs (format in ../ReadPairs.sh), the candidates of the background
// (Dataset_Background<B>_Combined_LogOddsSelected.root with the veto cut, 1-10 keV, r < 2 cm and the whole
// readout) with veto peaks in each window out of that of the trigger (before: -28 to -10 us, -10 to -1 us;
// delayed: 3 to 10 us, 10 to 30 us, 30 to 60 us), by three criteria: a peak, two peaks within 0.5 us, a peak
// over 1400 ADC. The expected number, if those peaks are only accidental (flat in time, from almost every
// veto, with a rate that differs from run to run), is the fraction of the X-rays of its calibration
// (Dataset_Calibration<N>_Combined_Calibrated.root, the veto cut, 1-10 keV, r < 2 cm) with such peaks; that
// fraction is also the loss of X-rays of a veto cut extended to that window. An excess of the candidates over
// the expected number (P: the Poisson probability of at least the observed number) is background that such a
// cut would reject. The events without veto data (vetoCombine_matched 0) are left out. Launched in the folder
// of the datasets (<output dir>/datasets of ../DataChain.sh), e.g.:
//   restRoot -l -b -q -e '.x <IAXO>/analysis/datasets/VetoWindows.C+("../pairs.txt")' 2>&1 | tee vw.log
// VetoWindowEvents lists the candidates (1-10 keV, the veto cut, the whole readout) of a sample flagged in a
// window by a criterion (0 a peak, 1 two within 0.5 us, 2 a peak over 1400 ADC; -1 all the candidates), with
// all their veto peaks (time, amplitude, the veto: side, layer and position from its physical channel,
// IAXO_D1_Vetoes). The sample: a background run (Dataset_Background<B>_Combined_LogOddsSelected.root) or a
// combined dataset (e.g. a simulation with the vetoes); vetoCut false: also the events rejected by the veto
// cut. E.g. the coincident pairs 10 to 30 us after the trigger in the background 346, or all the X-ray-like
// events of a simulation of neutrons:
//   restRoot -l -b -q -e '.L <IAXO>/analysis/datasets/VetoWindows.C+' -e 'VetoWindowEvents("346", 10, 30, 1)'
//   restRoot -l -b -q -e '.L <IAXO>/analysis/datasets/VetoWindows.C+' \
//       -e 'VetoWindowEvents("Dataset_NeutronsHENSA_Combined_LogOddsSelected.root", -40, 63, -1, false)'

#include <Math/ProbFuncMathCore.h>
#include <ROOT/RDataFrame.hxx>
#include <TRestDataSet.h>
#include <TString.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

struct Window {
    const char* name;
    double start, end;  // us from the trigger of the Micromegas
};
const std::vector<Window> kWindows = {{"-28 to -10 us", -28, -10},
                                      {"-10 to -1 us", -10, -1},
                                      {"3 to 10 us", 3, 10},
                                      {"10 to 30 us", 10, 30},
                                      {"30 to 60 us", 30, 60}};
const std::vector<std::string> kCriteria = {"a peak", "2 within 0.5 us", "a peak > 1400 ADC"};
const size_t kFlags = kWindows.size() * kCriteria.size();

const char* kVetoCut = "vetoCoincidentTrigger == 0 && vetoLargeTrigger == 0";
const char* kEnergy = "calib_Energy > 1 && calib_Energy < 10";
const char* kRadius2cm =
    "trackAnalysis_MaxTrack_XZ_MeanX * trackAnalysis_MaxTrack_XZ_MeanX + "
    "trackAnalysis_MaxTrack_YZ_MeanY * trackAnalysis_MaxTrack_YZ_MeanY < 400";

// 1 if the event has veto peaks in the window by the criterion, 0 otherwise (as the columns of
// VetoDataSet.yaml at the trigger)
std::string Flag(const Window& window, size_t criterion) {
    const std::string in =
        Form("vetoPeaks_PeaksTime >= %g && vetoPeaks_PeaksTime < %g", window.start, window.end);
    if (criterion == 0) return "double(Sum(" + in + ") > 0)";
    if (criterion == 2) return "double(Sum(" + in + " && vetoPeaks_PeaksAmplitude > 1400) > 0)";
    return "auto t = vetoPeaks_PeaksTime[" + in +
           "]; if (t.size() < 2) return 0.; auto pairs = ROOT::VecOps::Combinations(t, t); "
           "return double(Sum(pairs[0] < pairs[1] && abs(Take(t, pairs[0]) - Take(t, pairs[1])) < 0.5) > 0);";
}

// The events of a dataset passing a filter, and those of them flagged in each window by each criterion
struct Tally {
    double events = 0;
    std::vector<double> flagged = std::vector<double>(kFlags, 0);
};

Tally Count(const std::string& fileName, const std::string& filter) {
    Tally tally;
    if (gSystem->AccessPathName(fileName.c_str())) {
        std::printf("  No %s\n", fileName.c_str());
        return tally;
    }
    TRestDataSet dataSet(fileName);
    ROOT::RDF::RNode node = dataSet.GetDataFrame().Filter("vetoCombine_matched == 1").Filter(filter);
    for (size_t w = 0; w < kWindows.size(); w++) {
        for (size_t c = 0; c < kCriteria.size(); c++) {
            node = node.Define(Form("vetoWindowFlag%zu_%zu", w, c), Flag(kWindows[w], c));
        }
    }
    auto count = node.Count();
    std::vector<ROOT::RDF::RResultPtr<double>> sums;
    for (size_t w = 0; w < kWindows.size(); w++) {
        for (size_t c = 0; c < kCriteria.size(); c++) {
            sums.push_back(node.Sum<double>(Form("vetoWindowFlag%zu_%zu", w, c)));
        }
    }
    tally.events = *count;
    for (size_t f = 0; f < kFlags; f++) tally.flagged[f] = *sums[f];
    return tally;
}

// P(n >= observed) for a Poisson of mean expected
double AtLeast(double observed, double expected) {
    if (observed < 1) return 1;
    return ROOT::Math::poisson_cdf_c(static_cast<unsigned>(observed) - 1, expected);
}

// The observed and expected candidates of a region (r < 2 cm or the whole readout)
struct Comparison {
    std::vector<double> observed = std::vector<double>(kFlags, 0);
    std::vector<double> expected = std::vector<double>(kFlags, 0);
    double candidates = 0;
};

void PrintTable(const Tally& calibration, const Comparison regions[2]) {
    std::printf("  %-14s %-18s %14s   %-22s   %-22s\n", "window", "veto peaks", "X-rays lost %",
                "r < 2 cm: obs  exp  P", "readout: obs  exp  P");
    for (size_t w = 0; w < kWindows.size(); w++) {
        for (size_t c = 0; c < kCriteria.size(); c++) {
            const size_t f = w * kCriteria.size() + c;
            const double n = calibration.events, k = calibration.flagged[f];
            const double fraction = n > 0 ? k / n : NAN;
            const double error = n > 0 ? std::sqrt(fraction * (1 - fraction) / n) : NAN;
            std::printf("  %-14s %-18s %6.2f +- %4.2f", c == 0 ? kWindows[w].name : "", kCriteria[c].c_str(),
                        100 * fraction, 100 * error);
            for (size_t r = 0; r < 2; r++) {
                const double observed = regions[r].observed[f], expected = regions[r].expected[f];
                std::printf("   %5.0f %6.2f %7.3f  ", observed, expected, AtLeast(observed, expected));
            }
            std::printf("\n");
        }
    }
}

// The pairs <calibration>/<background> of a file of pairs (../ReadPairs.sh), those without background out
std::vector<std::pair<std::string, std::string>> ReadPairs(const std::string& pairsFile) {
    std::vector<std::pair<std::string, std::string>> pairs;
    std::ifstream file(pairsFile);
    if (!file) std::printf("Cannot open the file of pairs %s\n", pairsFile.c_str());
    for (std::string line; std::getline(file, line);) {
        std::istringstream words(line.substr(0, line.find('#')));
        std::string calibration, calibrationExcluded, background;
        if (!(words >> calibration)) continue;
        words >> calibrationExcluded >> background;
        if (background.empty() || background == "-") continue;
        pairs.emplace_back(std::to_string(std::stoi(calibration)), std::to_string(std::stoi(background)));
    }
    return pairs;
}

}  // namespace

void VetoWindows(const std::string& pairsFile = "../pairs.txt") {
    const std::string reference = std::string(kVetoCut) + " && " + kEnergy + " && " + kRadius2cm;
    const std::string candidates[2] = {reference, std::string(kVetoCut) + " && " + kEnergy};

    std::map<std::string, Tally> calibrations;  // a calibration once, even if on several pairs
    Tally allCalibrations;
    Comparison total[2];
    for (const auto& [calibration, background] : ReadPairs(pairsFile)) {
        std::printf("\nPair %s/%s\n", calibration.c_str(), background.c_str());
        const bool first = !calibrations.count(calibration);
        if (first) {
            calibrations[calibration] =
                Count("Dataset_Calibration" + calibration + "_Combined_Calibrated.root", reference);
        }
        const Tally& x = calibrations[calibration];
        if (x.events == 0) {
            std::printf("  No X-rays in the calibration: pair skipped\n");
            continue;
        }
        if (first) {
            allCalibrations.events += x.events;
            for (size_t f = 0; f < kFlags; f++) allCalibrations.flagged[f] += x.flagged[f];
        }
        Comparison pair[2];
        for (size_t r = 0; r < 2; r++) {
            const Tally b =
                Count("Dataset_Background" + background + "_Combined_LogOddsSelected.root", candidates[r]);
            pair[r].candidates = b.events;
            total[r].candidates += b.events;
            for (size_t f = 0; f < kFlags; f++) {
                pair[r].observed[f] = b.flagged[f];
                pair[r].expected[f] = b.events * x.flagged[f] / x.events;
                total[r].observed[f] += pair[r].observed[f];
                total[r].expected[f] += pair[r].expected[f];
            }
        }
        std::printf("  %.0f X-rays of the calibration (veto cut, 1-10 keV, r < 2 cm); %.0f candidates in r < "
                    "2 cm, %.0f in the readout (log odds, veto cut, 1-10 keV)\n",
                    x.events, pair[0].candidates, pair[1].candidates);
        PrintTable(x, pair);
    }
    std::printf("\nAll the pairs: %.0f X-rays of the calibrations; %.0f candidates in r < 2 cm, %.0f in the "
                "readout (the expected numbers summed over the pairs, each with its calibration)\n",
                allCalibrations.events, total[0].candidates, total[1].candidates);
    PrintTable(allCalibrations, total);
}

// The name of a veto from its physical channel (IAXO_D1_Vetoes: <side offset> + 10 * <layer> + <n>)
std::string VetoName(double channel) {
    static const char* sides[] = {"Top", "Bottom", "Right", "Left", "Back", "Front"};
    const int id = std::lround(channel);
    if (id < 0 || id >= 600) return "?";
    return Form("%s L%d V%d", sides[id / 100], (id % 100) / 10, id % 10);
}

void VetoWindowEvents(const std::string& sample = "346", double start = 10, double end = 30,
                      int criterion = 1, bool vetoCut = true) {
    const bool run = !sample.empty() && sample.find_first_not_of("0123456789") == std::string::npos;
    const std::string fileName =
        run ? "Dataset_Background" + sample + "_Combined_LogOddsSelected.root" : sample;
    if (gSystem->AccessPathName(fileName.c_str())) {
        std::printf("No %s\n", fileName.c_str());
        return;
    }
    if (criterion >= static_cast<int>(kCriteria.size())) {
        std::printf("criterion: -1 (all), 0, 1 or 2\n");
        return;
    }
    TRestDataSet dataSet(fileName);
    const std::string candidate = vetoCut ? std::string(kVetoCut) + " && " + kEnergy : std::string(kEnergy);
    auto candidates = dataSet.GetDataFrame().Filter(candidate);
    auto all = candidates.Count();
    auto withoutVetoes = candidates.Filter("vetoCombine_matched == 0").Count();
    // The physical channel of each peak, from the signals of vetoToSignal
    const char* channels =
        "ROOT::RVec<double> c(vetoPeaks_PeaksSignalID.size(), -1); "
        "for (size_t i = 0; i < c.size(); i++) for (size_t j = 0; j < vetoToSignal_SignalsID.size(); j++) "
        "if (vetoToSignal_SignalsID[j] == vetoPeaks_PeaksSignalID[i]) "
        "c[i] = vetoToSignal_SignalsPhysicalID[j]; "
        "return c;";
    auto events = candidates.Filter("vetoCombine_matched == 1")
                      .Define("vetoWindowFlag", criterion < 0 ? std::string("1.")
                                                     : Flag({"", start, end}, static_cast<size_t>(criterion)))
                      .Filter("vetoWindowFlag > 0")
                      .Define("vwEvent", "double(eventID)")
                      .Define("vwTime", "double(timeSeconds)")
                      .Define("vwEnergy", "double(calib_Energy)")
                      .Define("vwX", "double(trackAnalysis_MaxTrack_XZ_MeanX)")
                      .Define("vwY", "double(trackAnalysis_MaxTrack_YZ_MeanY)")
                      .Define("vwPeakTimes", "ROOT::RVec<double>(vetoPeaks_PeaksTime)")
                      .Define("vwPeakAmplitudes", "ROOT::RVec<double>(vetoPeaks_PeaksAmplitude)")
                      .Define("vwPeakChannels", channels);
    auto event = events.Take<double>("vwEvent");
    auto time = events.Take<double>("vwTime");
    auto energy = events.Take<double>("vwEnergy");
    auto x = events.Take<double>("vwX");
    auto y = events.Take<double>("vwY");
    auto times = events.Take<ROOT::RVec<double>>("vwPeakTimes");
    auto amplitudes = events.Take<ROOT::RVec<double>>("vwPeakAmplitudes");
    auto peakChannels = events.Take<ROOT::RVec<double>>("vwPeakChannels");

    std::printf("%s: %llu events of 1-10 keV%s in the whole readout, %llu of them without veto data; "
                "%zu with veto data",
                fileName.c_str(), *all, vetoCut ? " passing the veto cut" : "", *withoutVetoes,
                event->size());
    if (criterion >= 0) {
        std::printf(" and %s from %g to %g us (* the peaks in that window)", kCriteria[criterion].c_str(),
                    start, end);
    }
    std::printf(":\n");
    for (size_t e = 0; e < event->size(); e++) {
        const double r = std::hypot((*x)[e], (*y)[e]);
        std::printf("\nEvent %.0f, time %.0f s: %.2f keV, x %.1f mm, y %.1f mm, r %.1f mm%s\n", (*event)[e],
                    (*time)[e], (*energy)[e], (*x)[e], (*y)[e], r, r < 20 ? " (r < 2 cm)" : "");
        const auto& t = (*times)[e];
        std::vector<size_t> order(t.size());
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](size_t i, size_t j) { return t[i] < t[j]; });
        for (size_t i : order) {
            const double channel = (*peakChannels)[e][i];
            std::printf("  %s %8.2f us %7.0f ADC  %4.0f %s\n",
                        criterion >= 0 && t[i] >= start && t[i] < end ? "*" : " ", t[i],
                        (*amplitudes)[e][i], channel, VetoName(channel).c_str());
        }
    }
}
