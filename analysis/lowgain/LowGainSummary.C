// Summary of the LowGain runs of IAXO-D1 (LowGainChain.sh), as DataChainSummary.C of AlphaCAMM with the
// geometry of IAXO-D1: for each run (Dataset_LowGain<N>.root of DataSet.yaml), the alphas, the tracks of the
// line analysis with the cuts of AlphaPlots.yaml (origin in r < 25 mm, inside the readout, a square of 60 mm;
// energy over 1000 ADC; X/Y energy balance of the main track, trackAnalysis_EnergyBalance_XZ_YZ, within 0.5:
// the noisy events, the strips of a chip oscillating, rejected; no cut if the dataset has not the column),
// split by their direction along the drift axis (tckLineAna_Downwards):
//   - downwards (> 0): the origin farther from the readout than the end, e.g. an alpha from the cathode;
//   - upwards (< 0): towards the cathode, e.g. from the mesh;
// the tracks with an unknown direction (0) in neither. The cathode facing the gas is the aluminised mylar
// window in r < 15 mm (cathodeTeflonDiskHoleRadius, geometry/dimensions.xml) and the copper of its support
// out of it: the density of the downward alphas (per cm2 and hour) in the window and out of it (15-25 mm),
// their ratio and the excess of the window (alphas per hour from the whole window over the density out of it)
// test a contamination of the window, e.g. the radon progeny collected by the cathode or 210Pb.
// The reconstruction velocity of the alphas (recoDriftVelocity of RawToAlphas.yaml, the driftVelocity of
// the time projection stored in the dataset): the Z extent of the alphas, |OriginZ - EndZ|, ends at the
// drift length (30 mm, chamberHeight) for the tracks crossing the whole drift (from the cathode to the mesh
// or the reverse: the alphas of 6.0 and 7.7 MeV, longer than 30 mm at 1.4 bar; those of 5.3 MeV about it);
// the Z extent scales with the velocity, so the velocity that puts the edge of that distribution (the
// highest extent with half of its maximum) at 30 mm is the velocity used times 30 mm / edge, a first value
// to check with the plot (the false extent of the pulses included, as in AlphaCAMM). These velocities are
// written to RecoDriftVelocity.txt in the folder of the datasets, a file of options per run
// (`<run> --set recoDriftVelocity=<v>mm/us`, the runs with at least kMinExtentAlphas alphas with a
// direction), the VELOCITIES of LowGainChain.sh for the next pass; with the velocity right, the edge is at
// 30 mm and the file gives the same velocities again.
// A table (runs: files, start, length, events, alphas of each direction with their rate and statistical
// error, the window over out of it and its excess, the velocity used, the edge and the velocity for 30 mm;
// all the runs together) and LowGainSummary.pdf, with
//   1. the rate of each run, each direction;
//   2. all the runs: the origins of each direction (the window and the fiducial circles) and the density
//      of the alphas of each direction against the radius of their origin (a colour per run, all in black);
//   2b. the Z extent of the alphas of each run (normalized to its maximum) with the drift length and its
//      edge, the velocity of each run, and the X/Y energy balance of the tracks of the fiducial region
//      over minEnergy (all the runs; the cut, to tune it);
//   3. the energy spectra of each direction (rate per bin, a colour per run);
//   4. the rate against time of each direction (a colour per run);
//   5. a page per run: the origins of the alphas of each direction, their energy, length and angle, and the
//      length against the energy.
// Launched in the folder of the datasets (<output dir>/datasets of LowGainChain.sh), all the runs of the
// folder:
//   restRoot -l -b -q -e '.x <IAXO>/analysis/lowgain/LowGainSummary.C+'
// or the folder of the datasets and the runs (numbers separated by spaces) as arguments:
//   restRoot -l -b -q -e '.x <IAXO>/analysis/lowgain/LowGainSummary.C+(".", "794 795 1010")'
// The rates are per hour, over the time of the runs (the sum of the lengths of their files).
// A contamination of the window that would explain the central excess of the background of the IAXOLab
// (about 73 events of 1-10 keV in r < 2 cm in 1012.6 h, log odds; docs/Datasets.md), from the simulations
// Pb210Window and Po218Window: its alphas emitted into the gas (half of the decays), to compare with the
// excess of the window (the reconstruction and the cuts keep part of them):
//   - 210Pb (with 210Bi and 210Po), 0.18 mBq: 0.32 alphas per hour (210Po, 5.3 MeV), constant (22 years);
//   - 222Rn progeny (218Po until 210Pb), 1.0 mBq: 3.6 alphas per hour (218Po 6.0 MeV, 214Po 7.7 MeV), as
//     long as the radon in the gas stays the same.

#include <ROOT/RDataFrame.hxx>
#include <TAxis.h>
#include <TCanvas.h>
#include <TEllipse.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TList.h>
#include <TMath.h>
#include <TPad.h>
#include <TRestDataSet.h>
#include <TStyle.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

// The alphas (AlphaPlots.yaml: fiducial)
constexpr double kFiducialRadius = 25;  // mm
constexpr double kMinEnergy = 1000;     // ADC
// The noisy events: |EnergyBalance_XZ_YZ| of the main track over this (maxEnergyBalance of AlphaPlots.yaml)
constexpr double kMaxEnergyBalance = 0.5;
const std::string kEnergyBalance = "trackAnalysis_EnergyBalance_XZ_YZ";
constexpr int kBalanceBins = 40;
// The window of the cathode (geometry/dimensions.xml: cathodeTeflonDiskHoleRadius), a bin edge of the radius
constexpr double kWindowRadius = 15;  // mm
// The drift length (geometry/dimensions.xml: chamberHeight) and the histogram of the Z extent of the alphas
constexpr double kDriftLength = 30;  // mm
constexpr int kExtentBins = 90;   // 1 mm
constexpr double kExtentMax = 90;  // mm
// The alphas with a direction needed to tune the velocity of a run
constexpr double kMinExtentAlphas = 100;
// The window contamination that would explain the central excess of the background: alphas per hour
// emitted into the gas (header)
constexpr double kPb210Alphas = 0.32;
constexpr double kRadonProgenyAlphas = 3.6;
// The directions: the cut on tckLineAna_Downwards and the name
const std::array<std::pair<const char*, const char*>, 2> kDirections = {
    {{"tckLineAna_Downwards > 0", "Downwards"}, {"tckLineAna_Downwards < 0", "Upwards"}}};
// The histograms, as AlphaPlots.yaml
constexpr int kEnergyBins = 100;
constexpr double kEnergyMax = 1e6;  // ADC (maxEnergy of AlphaPlots.yaml)
constexpr int kLengthBins = 80;
constexpr double kLengthMax = 80;  // mm
constexpr int kAngleBins = 50;
constexpr double kHalfSize = 45;  // mm, the readout (corners at 42 mm) and a margin
constexpr int kHitmapBins = 90;   // 1 mm
constexpr int kRadiusBins = 10;   // 2.5 mm up to the fiducial radius
// The rate against time: about kTimeBins bins per run, at least an hour each
constexpr int kTimeBins = 20;
const std::vector<int> kColors = {kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2,
                                  kViolet + 1, kGray + 2, kYellow + 3, kPink + 1};

int Color(size_t i) { return kColors[i % kColors.size()]; }

// The tracks of the fiducial region over the minimum energy (the alphas, before the cut of the noise)
std::string Fiducial() {
    return "tckLineAna_OriginX * tckLineAna_OriginX + tckLineAna_OriginY * tckLineAna_OriginY < " +
           std::to_string(kFiducialRadius * kFiducialRadius) + " && tckLineAna_Energy > " +
           std::to_string(kMinEnergy);
}

// The cut of the noisy events
std::string NotNoisy() { return "std::abs(" + kEnergyBalance + ") < " + std::to_string(kMaxEnergyBalance); }

std::string Date(double unixSeconds) {
    const std::time_t t = static_cast<std::time_t>(unixSeconds);
    char text[32];
    std::strftime(text, sizeof(text), "%Y-%m-%d %H:%M", std::gmtime(&t));
    return text;
}

// A histogram of RDataFrame kept after the data frame (no directory)
template <class T>
std::unique_ptr<T> Detach(const T& h, const std::string& name) {
    auto copy = std::unique_ptr<T>(static_cast<T*>(h.Clone(name.c_str())));
    copy->SetDirectory(nullptr);
    return copy;
}

// The area (cm2) of the ring of a bin of a histogram of the radius (mm)
double RingArea(const TH1& h, int bin) {
    const double r0 = h.GetBinLowEdge(bin), r1 = r0 + h.GetBinWidth(bin);
    return TMath::Pi() * (r1 * r1 - r0 * r0) / 100;
}

// The density of the alphas against the radius of their origin (per cm2 and hour) from their counts
std::unique_ptr<TH1D> Density(const TH1D& radius, double hours, const std::string& name) {
    auto density = Detach(radius, name);
    for (int b = 1; b <= density->GetNbinsX(); b++) {
        const double scale = hours > 0 ? 1 / RingArea(radius, b) / hours : 0;
        density->SetBinContent(b, radius.GetBinContent(b) * scale);
        density->SetBinError(b, std::sqrt(radius.GetBinContent(b)) * scale);
    }
    return density;
}

// The downward alphas in the window and out of it (up to the fiducial radius), per cm2 and hour
struct WindowAlphas {
    double in = 0, out = 0, areaIn = 0, areaOut = 0, hours = 0;
    double DensityIn() const { return hours > 0 ? in / areaIn / hours : 0; }
    double DensityOut() const { return hours > 0 ? out / areaOut / hours : 0; }
    double ErrorIn() const { return hours > 0 ? std::sqrt(in) / areaIn / hours : 0; }
    double ErrorOut() const { return hours > 0 ? std::sqrt(out) / areaOut / hours : 0; }
    double Ratio() const { return DensityOut() > 0 ? DensityIn() / DensityOut() : 0; }
    // The excess of the whole window over the density out of it: alphas per hour
    double Excess() const { return (DensityIn() - DensityOut()) * areaIn; }
    double ExcessError() const { return std::hypot(ErrorIn(), ErrorOut()) * areaIn; }
};

WindowAlphas WindowOf(const TH1D& radius, double hours) {
    WindowAlphas window;
    window.hours = hours;
    for (int b = 1; b <= radius.GetNbinsX(); b++) {
        const bool inside = radius.GetBinLowEdge(b) + radius.GetBinWidth(b) <= kWindowRadius + 1e-9;
        (inside ? window.in : window.out) += radius.GetBinContent(b);
        (inside ? window.areaIn : window.areaOut) += RingArea(radius, b);
    }
    return window;
}

// The edge of the Z extent of the alphas: the highest extent with half of the maximum (over 5 mm, the short
// tracks out), 0 if empty
double ExtentEdge(const TH1D& extent) {
    double maximum = 0;
    for (int b = 1; b <= extent.GetNbinsX(); b++) {
        if (extent.GetBinCenter(b) > 5) maximum = std::max(maximum, extent.GetBinContent(b));
    }
    if (maximum <= 0) return 0;
    for (int b = extent.GetNbinsX(); b >= 1; b--) {
        if (extent.GetBinContent(b) >= maximum / 2) return extent.GetBinLowEdge(b) + extent.GetBinWidth(b);
    }
    return 0;
}

// The drift velocity (mm/us) of the time projection in the processing of a run of the dataset (written
// by TRestDetectorHitsTimeProjectionProcess, the one used), 0 if none
double UsedVelocity(const TRestDataSet& dataSet, size_t runIndex) {
    const YAML::Node processing = dataSet.GetProcessing(runIndex);
    for (const auto& manager : processing) {
        if (!manager.second.IsMap()) continue;
        for (const auto& process : manager.second) {
            const YAML::Node& node = process.second;
            if (!node.IsMap() || !node["class"] || !node["driftVelocity"]) continue;
            if (node["class"].as<std::string>() != "TRestDetectorHitsTimeProjectionProcess") continue;
            try {
                return node["driftVelocity"].as<double>();
            } catch (const YAML::Exception&) {
                return 0;
            }
        }
    }
    return 0;
}

// The alphas of a direction in a run
struct Direction {
    long long counts = 0;
    double rate = 0, error = 0;  // per hour
    std::unique_ptr<TH1D> energy, length, angle, time, radius;
    std::unique_ptr<TH2D> origin;
};

struct Run {
    int number = 0;
    std::string tag, type;
    size_t files = 0;
    double start = 0, end = 0, seconds = 0;
    long long events = 0, alphas = 0;
    std::array<Direction, 2> directions;
    std::unique_ptr<TH2D> lengthEnergy;  // all the alphas
    std::unique_ptr<TH1D> extent;        // |OriginZ - EndZ| of the alphas with a direction
    std::unique_ptr<TH1D> balance;       // X/Y energy balance of the fiducial tracks (empty without it)
    bool hasBalance = false;             // the dataset has the energy balance
    long long noisy = 0;                 // fiducial tracks rejected by the energy balance
    double velocity = 0;                 // mm/us, used (that of the first file; mixed if they differ)
    bool mixedVelocities = false;
    double edge = 0;                     // mm, ExtentEdge
    // The velocity that puts the edge at the drift length, 0 if unknown
    double TunedVelocity() const { return velocity > 0 && edge > 0 ? velocity * kDriftLength / edge : 0; }
};

// The runs of the folder: the numbers <N> of Dataset_LowGain<N>.root, in order
std::vector<int> FindRuns(const std::string& directory) {
    const std::string prefix = "Dataset_LowGain", suffix = ".root";
    std::vector<int> numbers;
    TSystemDirectory folder("datasets", directory.c_str());
    std::unique_ptr<TList> files(folder.GetListOfFiles());
    if (!files) return numbers;
    for (auto object : *files) {
        const std::string file = object->GetName();
        if (file.size() <= prefix.size() + suffix.size() || file.rfind(prefix, 0) != 0) continue;
        if (file.compare(file.size() - suffix.size(), suffix.size(), suffix) != 0) continue;
        const std::string number = file.substr(prefix.size(), file.size() - prefix.size() - suffix.size());
        if (number.empty() || number.find_first_not_of("0123456789") != std::string::npos) continue;
        numbers.push_back(std::stoi(number));
    }
    std::sort(numbers.begin(), numbers.end());
    return numbers;
}

Run ReadRun(const std::string& fileName, int number) {
    Run run;
    run.number = number;
    TRestDataSet dataSet(fileName);
    const auto& runs = dataSet.GetRuns();
    run.files = runs.size();
    if (!runs.empty()) {
        run.tag = runs[0].run->GetRunTag();
        run.type = runs[0].run->GetRunType();
        run.start = runs[0].run->GetStartTime();
        run.end = runs[0].run->GetEndTime();
        for (const auto& r : runs) {
            run.start = std::min(run.start, r.run->GetStartTime());
            run.end = std::max(run.end, r.run->GetEndTime());
        }
    }
    run.seconds = dataSet.GetTotalTime();
    for (size_t i = 0; i < runs.size(); i++) {
        const double velocity = UsedVelocity(dataSet, i);
        if (i == 0) run.velocity = velocity;
        if (std::abs(velocity - run.velocity) > 1e-6 * std::abs(run.velocity)) run.mixedVelocities = true;
    }
    const double hours = run.seconds / 3600;
    // The bins in time: about kTimeBins in the run, at least an hour each
    const double binSeconds = std::max(3600., (run.end - run.start) / kTimeBins);
    const int timeBins = std::max(1, static_cast<int>(std::ceil((run.end - run.start) / binSeconds)));

    auto frame = dataSet.GetDataFrame();
    auto all = frame.Count();
    run.hasBalance = frame.HasColumn(kEnergyBalance);
    auto fiducial = frame.Filter(Fiducial());
    auto nFiducial = fiducial.Count();
    ROOT::RDF::RResultPtr<TH1D> balance;
    if (run.hasBalance) {
        balance = fiducial.Define("balance", "double(" + kEnergyBalance + ")")
                      .Histo1D({"balance", "", kBalanceBins, -1, 1}, "balance");
    }
    ROOT::RDF::RNode selected =
        run.hasBalance ? ROOT::RDF::RNode(fiducial.Filter(NotNoisy())) : ROOT::RDF::RNode(fiducial);
    auto alphas = selected
                      .Define("time", "double(timeSeconds)")
                      .Define("energy", "double(tckLineAna_Energy)")
                      .Define("length", "double(tckLineAna_Length)")
                      .Define("angle", "double(tckLineAna_Angle)")
                      .Define("x", "double(tckLineAna_OriginX)")
                      .Define("y", "double(tckLineAna_OriginY)")
                      .Define("r", "sqrt(x * x + y * y)")
                      .Define("extent", "std::abs(double(tckLineAna_OriginZ) - double(tckLineAna_EndZ))");
    auto nAlphas = alphas.Count();
    auto lengthEnergy = alphas.Histo2D({"lengthEnergy", "", kLengthBins, 0, kLengthMax, kEnergyBins, 0,
                                        kEnergyMax},
                                       "length", "energy");
    auto extent = alphas.Filter("tckLineAna_Downwards != 0")
                      .Histo1D({"extent", "", kExtentBins, 0, kExtentMax}, "extent");
    std::array<ROOT::RDF::RResultPtr<ULong64_t>, 2> counts;
    std::array<ROOT::RDF::RResultPtr<TH1D>, 2> energy, length, angle, time, radius;
    std::array<ROOT::RDF::RResultPtr<TH2D>, 2> origin;
    for (size_t d = 0; d < kDirections.size(); d++) {
        auto selected = alphas.Filter(kDirections[d].first);
        counts[d] = selected.Count();
        energy[d] = selected.Histo1D({"energy", "", kEnergyBins, 0, kEnergyMax}, "energy");
        length[d] = selected.Histo1D({"length", "", kLengthBins, 0, kLengthMax}, "length");
        angle[d] = selected.Histo1D({"angle", "", kAngleBins, 0, TMath::Pi()}, "angle");
        const double timeEnd = run.start + timeBins * binSeconds;
        time[d] = selected.Histo1D({"time", "", timeBins, run.start, timeEnd}, "time");
        radius[d] = selected.Histo1D({"radius", "", kRadiusBins, 0, kFiducialRadius}, "r");
        origin[d] = selected.Histo2D(
            {"origin", "", kHitmapBins, -kHalfSize, kHalfSize, kHitmapBins, -kHalfSize, kHalfSize}, "x", "y");
    }
    run.events = static_cast<long long>(*all);
    run.alphas = static_cast<long long>(*nAlphas);
    run.noisy = static_cast<long long>(*nFiducial) - run.alphas;
    const std::string name = "run" + std::to_string(number);
    run.lengthEnergy = Detach(*lengthEnergy, name + "_lengthEnergy");
    run.extent = Detach(*extent, name + "_extent");
    if (run.hasBalance) {
        run.balance = Detach(*balance, name + "_balance");
    } else {
        run.balance = std::make_unique<TH1D>((name + "_balance").c_str(), "", kBalanceBins, -1, 1);
        run.balance->SetDirectory(nullptr);
        std::printf("%s: no %s, no cut of the noisy events\n", fileName.c_str(), kEnergyBalance.c_str());
    }
    run.edge = ExtentEdge(*run.extent);
    for (size_t d = 0; d < kDirections.size(); d++) {
        auto& direction = run.directions[d];
        const std::string tag = name + "_" + kDirections[d].second;
        direction.counts = static_cast<long long>(*counts[d]);
        if (hours > 0) {
            direction.rate = direction.counts / hours;
            direction.error = std::sqrt(static_cast<double>(direction.counts)) / hours;
        }
        direction.energy = Detach(*energy[d], tag + "_energy");
        direction.length = Detach(*length[d], tag + "_length");
        direction.angle = Detach(*angle[d], tag + "_angle");
        direction.time = Detach(*time[d], tag + "_time");
        direction.radius = Detach(*radius[d], tag + "_radius");
        direction.origin = Detach(*origin[d], tag + "_origin");
    }
    return run;
}

// A cell of the table: the counts and the rate per hour with its statistical error
std::string Cell(const Direction& d) { return Form("%lld  %.3g +- %.2g", d.counts, d.rate, d.error); }

// The cells of the window: the ratio of the densities and the excess (alphas per hour)
std::string WindowCell(const WindowAlphas& w) {
    return Form("%.2f  %+.3g +- %.2g", w.Ratio(), w.Excess(), w.ExcessError());
}

// The title of the current pad (a frame drawn with "axis" has none), kept in keep
void PadTitle(const std::string& text, std::vector<std::unique_ptr<TObject>>& keep) {
    auto title = std::make_unique<TLatex>(0.5, 0.95, text.c_str());
    title->SetNDC();
    title->SetTextAlign(22);
    title->SetTextSize(0.05);
    title->Draw();
    keep.push_back(std::move(title));
}

// The window (solid) and the fiducial (dashed) circles on the current pad, kept in keep
void DrawCircles(std::vector<std::unique_ptr<TObject>>& keep) {
    for (const double radius : {kWindowRadius, kFiducialRadius}) {
        auto ring = std::make_unique<TEllipse>(0, 0, radius, radius);
        ring->SetFillStyle(0);
        ring->SetLineColor(kBlack);
        ring->SetLineStyle(radius == kWindowRadius ? 1 : 2);
        ring->SetLineWidth(2);
        ring->Draw();
        keep.push_back(std::move(ring));
    }
}

// A histogram of a page: drawn with its axis titles and colour
void DrawHistogram(TH1& h, const char* xTitle, const char* yTitle, int color, const char* option) {
    h.SetLineColor(color);
    h.SetMarkerColor(color);
    h.SetLineWidth(2);
    h.GetXaxis()->SetTitle(xTitle);
    h.GetYaxis()->SetTitle(yTitle);
    h.Draw(option);
}

}  // namespace

void LowGainSummary(const std::string& directory = ".", const std::string& runList = "",
                    const std::string& outputFileName = "LowGainSummary.pdf") {
    gStyle->SetOptStat(0);
    gStyle->SetPalette(kBird);
    auto numbers = FindRuns(directory);
    // Only the runs of the list (numbers separated by spaces), if any
    std::vector<int> selected;
    std::istringstream list(runList);
    for (int number; list >> number;) selected.push_back(number);
    if (!selected.empty()) {
        numbers.erase(std::remove_if(numbers.begin(), numbers.end(),
                                     [&selected](int n) {
                                         return std::find(selected.begin(), selected.end(), n) ==
                                                selected.end();
                                     }),
                      numbers.end());
    }
    if (numbers.empty()) {
        std::printf("No Dataset_LowGain<N>.root of the runs in %s\n", directory.c_str());
        return;
    }
    std::vector<Run> runs;
    for (int number : numbers) {
        runs.push_back(ReadRun(directory + "/Dataset_LowGain" + std::to_string(number) + ".root", number));
    }

    // All the runs together: the time, the radius and the origins of each direction
    double totalSeconds = 0;
    std::array<std::unique_ptr<TH1D>, 2> totalRadius;
    std::array<std::unique_ptr<TH2D>, 2> totalOrigin;
    for (size_t d = 0; d < kDirections.size(); d++) {
        totalRadius[d] = Detach(*runs[0].directions[d].radius, Form("all_%s_radius", kDirections[d].second));
        totalRadius[d]->Reset();
        totalOrigin[d] = Detach(*runs[0].directions[d].origin, Form("all_%s_origin", kDirections[d].second));
        totalOrigin[d]->Reset();
    }
    for (const auto& run : runs) {
        totalSeconds += run.seconds;
        for (size_t d = 0; d < kDirections.size(); d++) {
            totalRadius[d]->Add(run.directions[d].radius.get());
            totalOrigin[d]->Add(run.directions[d].origin.get());
        }
    }
    const double totalHours = totalSeconds / 3600;

    // Table
    std::printf("\nAlphas: origin in r < %.0f mm, energy > %.0f ADC (AlphaPlots.yaml); downwards: the\n"
                "origin farther from the readout than the end (e.g. from the cathode), upwards: towards the\n"
                "cathode. Rates per hour with their statistical error. Window: the downward alphas in\n"
                "r < %.0f mm (the mylar window of the cathode) over those in %.0f-%.0f mm (its copper), per\n"
                "cm2, and the excess of the window (alphas per hour). Noisy: the tracks of the fiducial\n"
                "region rejected by |X/Y energy balance| > %.2f.\n\n",
                kFiducialRadius, kMinEnergy, kWindowRadius, kWindowRadius, kFiducialRadius,
                kMaxEnergyBalance);
    std::printf("%5s  %-14s %-8s %5s  %-16s %7s %9s %6s %7s  %-24s %-24s %-24s\n", "Run", "Tag", "Type",
                "Files", "Start (UTC)", "Hours", "Events", "Noisy", "Alphas", "Downwards (N, rate/h)",
                "Upwards (N, rate/h)", "Window (ratio, excess/h)");
    for (const auto& run : runs) {
        const WindowAlphas window = WindowOf(*run.directions[0].radius, run.seconds / 3600);
        std::printf("%5d  %-14s %-8s %5zu  %-16s %7.2f %9lld %6s %7lld  %-24s %-24s %-24s\n", run.number,
                    run.tag.c_str(), run.type.c_str(), run.files, Date(run.start).c_str(), run.seconds / 3600,
                    run.events, run.hasBalance ? std::to_string(run.noisy).c_str() : "-", run.alphas,
                    Cell(run.directions[0]).c_str(), Cell(run.directions[1]).c_str(),
                    WindowCell(window).c_str());
    }
    const WindowAlphas total = WindowOf(*totalRadius[0], totalHours);
    std::printf("\nAll the runs, %.2f h: downward alphas in the window %.4f +- %.4f per cm2 and hour,\n"
                "out of it %.4f +- %.4f; ratio %.2f, excess of the window %.3g +- %.2g alphas per hour\n"
                "(%.2f cm2).\n",
                totalHours, total.DensityIn(), total.ErrorIn(), total.DensityOut(), total.ErrorOut(),
                total.Ratio(), total.Excess(), total.ExcessError(), total.areaIn);
    std::printf("A window contamination explaining the central excess of the background would emit into the\n"
                "gas %.2g alphas per hour (210Pb, 0.18 mBq) or %.2g (222Rn progeny, 1.0 mBq), part of them\n"
                "kept by the reconstruction and the cuts.\n",
                kPb210Alphas, kRadonProgenyAlphas);

    // Table of the reconstruction velocity
    std::printf("\nReconstruction velocity (driftVelocity of the time projection, * if the files of the run\n"
                "differ: that of the first one); edge of the Z extent of the alphas and the velocity that\n"
                "puts it at the drift length (%.0f mm), for recoDriftVelocity of RawToAlphas.yaml:\n\n",
                kDriftLength);
    std::printf("%5s  %14s %14s %18s %8s\n", "Run", "Used (mm/us)", "Edge (mm)", "For 30 mm (mm/us)",
                "Alphas");
    for (const auto& run : runs) {
        std::printf("%5d  %13.2f%1s %14.1f %18.2f %8.0f\n", run.number, run.velocity,
                    run.mixedVelocities ? "*" : "", run.edge, run.TunedVelocity(), run.extent->GetEntries());
    }
    // The velocities for the next pass (VELOCITIES of LowGainChain.sh)
    const std::string velocitiesFile = directory + "/RecoDriftVelocity.txt";
    if (FILE* file = std::fopen(velocitiesFile.c_str(), "w")) {
        std::fprintf(file,
                     "# Reconstruction velocity of the alphas of each run (LowGainSummary.C): the velocity\n"
                     "# used times %.0f mm over the edge of the Z extent of the alphas; options per run of\n"
                     "# RawToAlphas.yaml (VELOCITIES of LowGainChain.sh)\n",
                     kDriftLength);
        for (const auto& run : runs) {
            const double alphas = run.extent->GetEntries();
            if (run.TunedVelocity() > 0 && alphas >= kMinExtentAlphas) {
                std::fprintf(file, "%-6d --set recoDriftVelocity=%.2fmm/us", run.number, run.TunedVelocity());
                std::fprintf(file, "   # edge %.1f mm at %.2f mm/us, %.0f alphas\n", run.edge, run.velocity,
                             alphas);
            } else {
                std::fprintf(file, "# %d: not tuned (velocity used %.2f mm/us, edge %.1f mm, %.0f alphas)\n",
                             run.number, run.velocity, run.edge, alphas);
            }
        }
        std::fclose(file);
        std::printf("\nVelocities for the next pass in %s\n", velocitiesFile.c_str());
    } else {
        std::printf("\nCannot write %s\n", velocitiesFile.c_str());
    }

    TCanvas canvas("canvas", "", 1600, 1000);
    const std::string pdf = outputFileName;
    canvas.Print((pdf + "[").c_str());
    std::vector<std::unique_ptr<TObject>> keep;

    // 1. The rate of each run, each direction
    {
        canvas.Clear();
        canvas.SetGrid();
        std::array<std::unique_ptr<TGraphErrors>, 2> graphs;
        double maximum = 0;
        for (size_t d = 0; d < kDirections.size(); d++) {
            graphs[d] = std::make_unique<TGraphErrors>();
            for (size_t i = 0; i < runs.size(); i++) {
                const auto& direction = runs[i].directions[d];
                graphs[d]->SetPoint(i, i + 1 + (d == 0 ? -0.1 : 0.1), direction.rate);
                graphs[d]->SetPointError(i, 0, direction.error);
                maximum = std::max(maximum, direction.rate + direction.error);
            }
            graphs[d]->SetMarkerStyle(20 + d);
            graphs[d]->SetMarkerColor(d == 0 ? kBlue + 1 : kRed + 1);
            graphs[d]->SetLineColor(d == 0 ? kBlue + 1 : kRed + 1);
        }
        auto frame = std::make_unique<TH1D>("rateFrame", "Rate of the alphas;Run;Alphas per hour",
                                            static_cast<int>(runs.size()), 0.5, runs.size() + 0.5);
        frame->SetDirectory(nullptr);
        for (size_t i = 0; i < runs.size(); i++) {
            frame->GetXaxis()->SetBinLabel(i + 1, std::to_string(runs[i].number).c_str());
        }
        frame->SetMaximum(maximum > 0 ? 1.2 * maximum : 1);
        frame->SetMinimum(0);
        frame->Draw("axis");
        PadTitle("Rate of the alphas", keep);
        auto legend = std::make_unique<TLegend>(0.75, 0.8, 0.9, 0.9);
        for (size_t d = 0; d < kDirections.size(); d++) {
            graphs[d]->Draw("P");
            legend->AddEntry(graphs[d].get(), kDirections[d].second, "lp");
        }
        legend->Draw();
        canvas.Print(pdf.c_str());
        keep.push_back(std::move(frame));
        keep.push_back(std::move(legend));
        for (auto& g : graphs) keep.push_back(std::move(g));
        canvas.SetGrid(0, 0);
    }

    // 2. All the runs: the origins and the density against the radius of each direction
    {
        canvas.Clear();
        canvas.Divide(2, 2);
        for (size_t d = 0; d < kDirections.size(); d++) {
            canvas.cd(1 + d);
            gPad->SetLeftMargin(0.12);
            gPad->SetRightMargin(0.14);
            totalOrigin[d]->SetTitle(Form("Origin, %s, all the runs (%.1f h);X (mm);Y (mm)",
                                          kDirections[d].second, totalHours));
            totalOrigin[d]->Draw("colz");
            DrawCircles(keep);

            canvas.cd(3 + d);
            gPad->SetGrid();
            auto legend = std::make_unique<TLegend>(0.7, 0.6, 0.88, 0.88);
            std::vector<std::unique_ptr<TH1D>> densities;
            for (const auto& run : runs) {
                densities.push_back(Density(*run.directions[d].radius, run.seconds / 3600,
                                            Form("density_%s_%d", kDirections[d].second, run.number)));
            }
            densities.push_back(Density(*totalRadius[d], totalHours, Form("density_%s_all",
                                                                          kDirections[d].second)));
            double maximum = 0;
            for (const auto& h : densities) maximum = std::max(maximum, h->GetMaximum() + h->GetBinError(1));
            for (size_t i = 0; i < densities.size(); i++) {
                auto& h = *densities[i];
                const bool all = i + 1 == densities.size();
                h.SetTitle(Form("%s: density against the radius of the origin", kDirections[d].second));
                h.SetMinimum(0);
                h.SetMaximum(maximum > 0 ? 1.2 * maximum : 1);
                DrawHistogram(h, "Radius of the origin (mm)", "Alphas per cm^{2} and hour",
                              all ? kBlack : Color(i), i == 0 ? "e1" : "e1 same");
                if (all) h.SetLineWidth(3);
                legend->AddEntry(&h, all ? "All the runs" : Form("Run %d", runs[i].number), "l");
            }
            // The edge of the window
            const double top = maximum > 0 ? 1.2 * maximum : 1;
            auto line = std::make_unique<TLine>(kWindowRadius, 0, kWindowRadius, top);
            line->SetLineStyle(2);
            line->Draw();
            legend->Draw();
            keep.push_back(std::move(line));
            keep.push_back(std::move(legend));
            for (auto& h : densities) keep.push_back(std::move(h));
        }
        canvas.Print(pdf.c_str());
    }

    // 2b. The Z extent of the alphas of each run (normalized to its maximum), the velocity of each run and
    // the X/Y energy balance of the fiducial tracks
    {
        canvas.Clear();
        canvas.Divide(3, 1);
        canvas.cd(1);
        gPad->SetGrid();
        auto legend = std::make_unique<TLegend>(0.5, 0.6, 0.88, 0.88);
        legend->SetTextSize(0.03);
        std::vector<std::unique_ptr<TH1D>> extents;
        for (size_t i = 0; i < runs.size(); i++) {
            auto h = Detach(*runs[i].extent, Form("extentNorm%zu", i));
            if (h->GetMaximum() > 0) h->Scale(1 / h->GetMaximum());
            h->SetTitle("Z extent of the alphas, |OriginZ - EndZ|");
            h->SetMinimum(0);
            h->SetMaximum(1.2);
            DrawHistogram(*h, "Z extent (mm)", "Alphas (maximum 1)", Color(i), i == 0 ? "hist" : "hist same");
            legend->AddEntry(h.get(), Form("Run %d: edge %.1f mm, %.2f mm/us", runs[i].number, runs[i].edge,
                                           runs[i].velocity),
                             "l");
            extents.push_back(std::move(h));
        }
        auto drift = std::make_unique<TLine>(kDriftLength, 0, kDriftLength, 1.2);
        drift->SetLineStyle(2);
        drift->SetLineWidth(2);
        drift->Draw();
        legend->Draw();
        keep.push_back(std::move(drift));
        keep.push_back(std::move(legend));
        for (auto& h : extents) keep.push_back(std::move(h));

        canvas.cd(2);
        gPad->SetGrid();
        std::array<std::unique_ptr<TGraphErrors>, 2> graphs = {std::make_unique<TGraphErrors>(),
                                                               std::make_unique<TGraphErrors>()};
        double maximum = 0;
        for (size_t i = 0; i < runs.size(); i++) {
            graphs[0]->SetPoint(i, i + 1, runs[i].velocity);
            graphs[1]->SetPoint(i, i + 1, runs[i].TunedVelocity());
            maximum = std::max({maximum, runs[i].velocity, runs[i].TunedVelocity()});
        }
        auto frame = std::make_unique<TH1D>("velocityFrame", ";Run;Velocity (mm/us)",
                                            static_cast<int>(runs.size()), 0.5, runs.size() + 0.5);
        frame->SetDirectory(nullptr);
        for (size_t i = 0; i < runs.size(); i++) {
            frame->GetXaxis()->SetBinLabel(i + 1, std::to_string(runs[i].number).c_str());
        }
        frame->SetMinimum(0);
        frame->SetMaximum(maximum > 0 ? 1.2 * maximum : 1);
        frame->Draw("axis");
        PadTitle("Reconstruction velocity", keep);
        auto velocityLegend = std::make_unique<TLegend>(0.6, 0.8, 0.88, 0.88);
        const std::array<const char*, 2> names = {"Used", "Edge at 30 mm"};
        for (size_t k = 0; k < graphs.size(); k++) {
            graphs[k]->SetMarkerStyle(20 + k);
            graphs[k]->SetMarkerColor(k == 0 ? kBlue + 1 : kRed + 1);
            graphs[k]->Draw("P");
            velocityLegend->AddEntry(graphs[k].get(), names[k], "p");
        }
        velocityLegend->Draw();
        keep.push_back(std::move(velocityLegend));
        keep.push_back(std::move(frame));
        for (auto& g : graphs) keep.push_back(std::move(g));

        // The X/Y energy balance of the tracks of the fiducial region over minEnergy, all the runs, and the
        // cut of the noisy events
        canvas.cd(3);
        gPad->SetGrid();
        auto balance = Detach(*runs[0].balance, "balanceAll");
        balance->Reset();
        for (const auto& run : runs) balance->Add(run.balance.get());
        balance->SetTitle(Form("X/Y energy balance of the main track, all the runs (cut |balance| < %.2f)",
                               kMaxEnergyBalance));
        balance->SetMinimum(0);
        DrawHistogram(*balance, "(E_{X} - E_{Y}) / (E_{X} + E_{Y})", "Tracks", kBlack, "hist");
        for (const double edge : {-kMaxEnergyBalance, kMaxEnergyBalance}) {
            auto cut = std::make_unique<TLine>(edge, 0, edge, 1.05 * balance->GetMaximum());
            cut->SetLineStyle(2);
            cut->SetLineColor(kRed + 1);
            cut->SetLineWidth(2);
            cut->Draw();
            keep.push_back(std::move(cut));
        }
        keep.push_back(std::move(balance));
        canvas.Print(pdf.c_str());
    }

    // 3. The energy spectra of each direction (rate per bin)
    {
        canvas.Clear();
        canvas.Divide(2, 1);
        for (size_t d = 0; d < kDirections.size(); d++) {
            canvas.cd(d + 1);
            gPad->SetLogy();
            auto legend = std::make_unique<TLegend>(0.65, 0.65, 0.88, 0.88);
            double maximum = 0;
            std::vector<std::unique_ptr<TH1D>> spectra;
            for (size_t i = 0; i < runs.size(); i++) {
                auto h = Detach(*runs[i].directions[d].energy, Form("spectrum%zu_%zu", d, i));
                if (runs[i].seconds > 0) h->Scale(3600 / runs[i].seconds);
                maximum = std::max(maximum, h->GetMaximum());
                spectra.push_back(std::move(h));
            }
            for (size_t i = 0; i < runs.size(); i++) {
                auto& h = *spectra[i];
                h.SetTitle(Form("%s;Energy (ADC);Alphas per hour per bin", kDirections[d].second));
                h.SetMaximum(maximum > 0 ? 3 * maximum : 1);
                h.SetMinimum(maximum > 0 ? maximum * 1e-4 : 0.1);
                DrawHistogram(h, "Energy (ADC)", "Alphas per hour per bin", Color(i),
                              i == 0 ? "hist" : "hist same");
                legend->AddEntry(&h, Form("Run %d", runs[i].number), "l");
            }
            legend->Draw();
            keep.push_back(std::move(legend));
            for (auto& h : spectra) keep.push_back(std::move(h));
        }
        canvas.Print(pdf.c_str());
    }

    // 4. The rate against time of each direction
    {
        canvas.Clear();
        canvas.Divide(1, 2);
        double first = runs[0].start, last = runs[0].end;
        for (const auto& run : runs) {
            first = std::min(first, run.start);
            last = std::max(last, run.end);
        }
        for (size_t d = 0; d < kDirections.size(); d++) {
            canvas.cd(d + 1);
            gPad->SetGrid();
            gPad->SetRightMargin(0.1);  // the legend of the runs
            std::vector<std::unique_ptr<TGraphErrors>> graphs;
            double maximum = 0;
            for (size_t i = 0; i < runs.size(); i++) {
                const auto& h = *runs[i].directions[d].time;
                auto graph = std::make_unique<TGraphErrors>();
                const double hours = h.GetBinWidth(1) / 3600;
                for (int b = 1; b <= h.GetNbinsX(); b++) {
                    // Only the bins inside the run (the last one may end after it)
                    const double lo = h.GetBinLowEdge(b), hi = std::min(lo + h.GetBinWidth(b), runs[i].end);
                    if (hi <= lo) continue;
                    const double binHours = std::min(hours, (hi - lo) / 3600);
                    const int n = graph->GetN();
                    graph->SetPoint(n, (lo + hi) / 2, h.GetBinContent(b) / binHours);
                    graph->SetPointError(n, (hi - lo) / 2, std::sqrt(h.GetBinContent(b)) / binHours);
                    const double content = h.GetBinContent(b);
                    maximum = std::max(maximum, (content + std::sqrt(content)) / binHours);
                }
                graph->SetMarkerStyle(20);
                graph->SetMarkerSize(0.6);
                graph->SetMarkerColor(Color(i));
                graph->SetLineColor(Color(i));
                graphs.push_back(std::move(graph));
            }
            const double margin = 0.02 * (last - first);
            const std::string frameTitle = std::string(kDirections[d].second) + ";Date (UTC);Alphas per hour";
            auto frame = std::make_unique<TH1D>(Form("timeFrame%zu", d), frameTitle.c_str(), 100,
                                                first - margin, last + margin);
            frame->SetDirectory(nullptr);
            frame->GetXaxis()->SetTimeDisplay(1);
            frame->GetXaxis()->SetTimeFormat("%d/%m %H:%M%F1970-01-01 00:00:00");
            frame->GetXaxis()->SetTimeOffset(0, "gmt");
            frame->SetMinimum(0);
            frame->SetMaximum(maximum > 0 ? 1.2 * maximum : 1);
            frame->Draw("axis");
            PadTitle(kDirections[d].second, keep);
            auto legend = std::make_unique<TLegend>(0.91, 0.1, 0.99, 0.9);
            for (size_t i = 0; i < graphs.size(); i++) {
                graphs[i]->Draw("P");
                legend->AddEntry(graphs[i].get(), Form("Run %d", runs[i].number), "lp");
            }
            legend->Draw();
            keep.push_back(std::move(legend));
            keep.push_back(std::move(frame));
            for (auto& g : graphs) keep.push_back(std::move(g));
        }
        canvas.Print(pdf.c_str());
    }

    // 5. A page per run
    for (size_t i = 0; i < runs.size(); i++) {
        auto& run = runs[i];
        const WindowAlphas window = WindowOf(*run.directions[0].radius, run.seconds / 3600);
        canvas.Clear();
        auto title = std::make_unique<TLatex>(
            0.01, 0.975,
            Form("Run %d  %s  %s  %zu files  %s  %.2f h  %lld events  %lld alphas  window/out %.2f",
                 run.number, run.tag.c_str(), run.type.c_str(), run.files, Date(run.start).c_str(),
                 run.seconds / 3600, run.events, run.alphas, window.Ratio()));
        title->SetNDC();
        title->SetTextSize(0.022);
        title->Draw();
        // The pad of the panels, deleted by the canvas when it is cleared (as those of Divide)
        auto* pad = new TPad(Form("pad%zu", i), "", 0, 0, 1, 0.95);
        pad->SetBit(kCanDelete);
        pad->Draw();
        pad->cd();
        pad->Divide(3, 2);
        for (size_t d = 0; d < kDirections.size(); d++) {
            auto& direction = run.directions[d];
            pad->cd(1 + d);
            gPad->SetLeftMargin(0.14);
            gPad->SetRightMargin(0.14);
            direction.origin->SetTitle(Form("Origin, %s: %lld alphas, %.3g +- %.2g per hour;X (mm);Y (mm)",
                                            kDirections[d].second, direction.counts, direction.rate,
                                            direction.error));
            direction.origin->Draw("colz");
            DrawCircles(keep);
        }
        pad->cd(3);
        gPad->SetLeftMargin(0.14);
        gPad->SetRightMargin(0.14);
        gPad->SetLogz();
        run.lengthEnergy->SetTitle("All the alphas;Length (mm);Energy (ADC)");
        run.lengthEnergy->Draw("colz");
        // Energy, length and angle of each direction
        const std::array<const char*, 3> xTitles = {"Energy (ADC)", "Length (mm)", "Angle (rad)"};
        for (size_t k = 0; k < xTitles.size(); k++) {
            pad->cd(4 + k);
            auto histogram = [k](Direction& direction) {
                if (k == 0) return direction.energy.get();
                return k == 1 ? direction.length.get() : direction.angle.get();
            };
            auto legend = std::make_unique<TLegend>(0.6, 0.75, 0.88, 0.88);
            double maximum = 0;
            for (auto& direction : run.directions) {
                maximum = std::max(maximum, histogram(direction)->GetMaximum());
            }
            for (size_t d = 0; d < kDirections.size(); d++) {
                TH1D* h = histogram(run.directions[d]);
                h->SetTitle("");
                h->SetMaximum(maximum > 0 ? 1.15 * maximum : 1);
                DrawHistogram(*h, xTitles[k], "Alphas", d == 0 ? kBlue + 1 : kRed + 1,
                              d == 0 ? "hist" : "hist same");
                legend->AddEntry(h, kDirections[d].second, "l");
            }
            legend->Draw();
            keep.push_back(std::move(legend));
        }
        canvas.cd();
        canvas.Print(pdf.c_str());
        keep.push_back(std::move(title));
    }
    canvas.Print((pdf + "]").c_str());
    std::printf("\n%s written\n", pdf.c_str());
}
