// Contamination of the window of the cathode of IAXO-D1 (the aluminised mylar in r < 15 mm,
// cathodeTeflonDiskHoleRadius of geometry/dimensions.xml): the excess of the downward alphas of the LowGain
// runs in the window, against the simulations of a contamination of the window (cathodeWindowAluminiumVolume,
// ../../simulations/Contamination.yaml), and the background of 1-10 keV that this contamination gives in
// regions of the readout plane, against the background data.
// The alphas of the data (the datasets of LowGainChain.sh, Dataset_LowGain<N>.root): the cuts of
// LowGainSummary.C (origin in r < 25 mm, |X/Y energy balance| < 0.5 if the dataset has it), downwards
// (tckLineAna_Downwards > 0), with the energy over minDataEnergy (ADC) instead of 1000 ADC: the threshold of
// the simulations in the units of the data; in the window (origin in r < 15 mm) and out of it (15-25 mm,
// the Teflon and copper of the cathode).
// The alphas of the simulations, from the Geant4 truth (no reconstruction, no cut of the noise nor of the
// direction): each alpha track with more than minAlphaEnergy (keV) in the gas above the readout (only that
// gas is seen), its origin and end the first and last of its hits there; all go downwards.
// Both with Lxy (below) of at least minLxy: the short tracks of the data in the window (Lxy < 5 mm, about
// 0.7 MeV and the false Z extent of the pulses, 2.5 times denser in the window than out of it in the runs
// 237-271) are not alphas of the simulations of the window (a bulged mylar or tracks badly reconstructed),
// excluded for now (counted in the output). Samples (in
// <simulations>: Run00001_<sample>_IAXO.root, the restG4 file, and datasets/Dataset_<sample>_MM_*.root, its
// datasets of SimulationChain.sh):
//   - Pb210Window: 210Pb with 210Bi and 210Po (secular equilibrium), an alpha of 5.3 MeV per decay;
//   - Po218Window: the 222Rn progeny collected by the cathode, from 218Po to 210Pb (stopIsotope), alphas of
//     6.0 (218Po) and 7.7 MeV (214Po).
// The rates of the simulations are per hour and mBq (the exposure and the activity of the restG4 file).
// The excess of the window: the downward alphas in the window minus those out of it scaled to the area of the
// window (the density out of it as the background of the window), for the data and the simulations.
// The composition: the length of the alphas in the readout plane, Lxy = |Origin - End| in X and Y, which does
// not depend on the drift velocity: those of 210Po stop in the gas (range about 31 mm at 1.4 bar), those of
// 214Po cross the drift and are longer. A Poisson likelihood fit of the Lxy of the data in the window and out
// of it: in the window b_i + H * (a_Pb T_Pb,i + a_Rn T_Rn,i), out of it b_i / s + H * (a_Pb U_Pb,i +
// a_Rn U_Rn,i), with H the hours of the runs, T and U the alphas of the simulations per hour and mBq in and
// out of the window, s the area of the window over that out of it, and a background b_i per bin (free); a_Pb
// and a_Rn the activities (mBq). Three fits: both, only 210Pb, only the radon progeny (-2 ln L of each, the
// difference against both tells whether the shape needs the mixture).
// The background, in regions of the readout plane (annuli between the radii of `regions`, mm, of the main
// track; within 25 mm by default, no edge effects): the background data (the datasets of DataChain.sh
// selected by the log odds, Dataset_Background<B>_Combined_LogOddsSelected.root of <output dir>/datasets/All,
// copied to <backgroundDir>) of 1-10 keV with the veto cut (cuts.yaml:vetoes), their hours the total time of
// the datasets; the selected events of the simulations (LogOddsSelection.yaml, the log odds of the data; the
// BDT also printed) per mBq in those hours, times the activities of each fit. The cathode out of the window
// (15-25 mm), not simulated, estimated from the alphas of the data out of the window as 210Pb on its surface:
// the background per alpha of Pb210Window (its background in the readout over its alphas in the window, both
// with the cuts above) times the density of the alphas out of the window, in the part of each region out of
// the window (the electrons drift straight to the readout). The rest of the data (data - window - cathode),
// per cm2 in each region: flat if the rest of the background is uniform. The activity of each sample alone
// that leaves that rest flat (least squares of the counts of the regions with a common density): a measure
// of the window from the background alone, independent of the alphas. 39Ar and the rest of the simulated
// backgrounds are not subtracted (docs/Datasets.md).
// Launched where all are, e.g. in ~/IAXO_restv2 with the datasets of the LowGain runs copied from the data
// machine (<output dir>/datasets of LowGainChain.sh) to lowgain/ and the background ones to background/:
//   restRoot -l -b -q -e '.x IAXO/analysis/lowgain/WindowContamination.C+("lowgain", "237 238 239 271",
//       "simulations-centred", "background", "0 10 25")' 2>&1 | tee window_contamination.log
// Arguments: the folder of the LowGain datasets, the runs (numbers separated by spaces, all of the folder if
// empty), the folder of the simulations, the folder of the background datasets, the radii of the regions
// (mm, increasing, separated by spaces: "0 10 25" gives r < 10 mm and 10-25 mm), the output PDF,
// minAlphaEnergy (keV, 1000 by default), minDataEnergy (ADC, 160000 by default: 1 MeV, the alphas of 210Po
// from the window, 4.8 MeV in the gas, at about 800000 ADC in the runs 237-271, none from 250000 to 350000
// ADC) and minLxy (mm, 5 by default; a multiple of the bins of 5 mm).
// The reconstruction efficiency of the alphas (the cut of the noise, the direction) is not included: the
// activities are lower limits, and the background predicted from them too.

#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <ROOT/RDataFrame.hxx>
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <THStack.h>
#include <TLegend.h>
#include <TList.h>
#include <TMath.h>
#include <TRestDataSet.h>
#include <TRestRun.h>
#include <TStyle.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

// The alphas of the data, as LowGainSummary.C (AlphaPlots.yaml)
constexpr double kFiducialRadius = 25;  // mm
constexpr double kMaxEnergyBalance = 0.5;
const std::string kEnergyBalance = "trackAnalysis_EnergyBalance_XZ_YZ";
// The window of the cathode
constexpr double kWindowRadius = 15;  // mm
// The area of the window over that out of it, up to the fiducial radius
const double kWindowScale =
    kWindowRadius * kWindowRadius / (kFiducialRadius * kFiducialRadius - kWindowRadius * kWindowRadius);
// The length in the readout plane of the alphas
constexpr int kLxyBins = 12;
constexpr double kLxyMax = 60;  // mm
// The simulations: the sample and its title (the first one, 210Pb, gives the background per alpha of the
// cathode out of the window)
const std::array<std::pair<const char*, const char*>, 2> kSamples = {
    {{"Pb210Window", "210Pb (210Bi, 210Po)"}, {"Po218Window", "222Rn progeny (218Po to 210Pb)"}}};
constexpr int kAlphaID = 1000020040;  // PDG
const std::string kGasVolume = "gasVolumeAboveReadout";
// The selections of the simulations: the suffix of the dataset and its name
const std::array<std::pair<const char*, const char*>, 2> kSelections = {
    {{"_MM_LogOddsSelected", "log odds"}, {"_MM_BDTMM_Selected", "BDT"}}};
// The background: the energy window, the veto cut of the data (cuts.yaml:vetoes), the position of the main
// track (mm2), the datasets of the data
const std::string kEnergyWindow = "calib_Energy > 1 && calib_Energy < 10";
const std::string kVetoCut = "vetoCoincidentTrigger == 0 && vetoLargeTrigger == 0";
const std::string kRadius2 =
    "trackAnalysis_MaxTrack_XZ_MeanX * trackAnalysis_MaxTrack_XZ_MeanX + "
    "trackAnalysis_MaxTrack_YZ_MeanY * trackAnalysis_MaxTrack_YZ_MeanY";
const std::string kBackgroundPrefix = "Dataset_Background";
const std::string kBackgroundSuffix = "_Combined_LogOddsSelected.root";
constexpr int kSpectrumBins = 18;

std::string ValueError(double value, double error) { return Form("%.3g +- %.2g", value, error); }

// The regions: annuli of the readout plane between consecutive radii (mm)
struct Regions {
    std::vector<double> radii;
    size_t Size() const { return radii.size() < 2 ? 0 : radii.size() - 1; }
    // Areas in cm2
    static double AreaBetween(double r0, double r1) { return TMath::Pi() * (r1 * r1 - r0 * r0) / 100; }
    double Area(size_t j) const { return AreaBetween(radii[j], radii[j + 1]); }
    double AreaBeyond(size_t j, double radius) const {
        return AreaBetween(std::max(radii[j], radius), std::max(radii[j + 1], radius));
    }
    std::string Name(size_t j) const {
        return radii[j] > 0 ? Form("%g-%g mm", radii[j], radii[j + 1]) : Form("r < %g mm", radii[j + 1]);
    }
    // On the column r2 (mm2)
    std::string Cut(size_t j) const {
        std::string cut = "r2 < " + std::to_string(radii[j + 1] * radii[j + 1]);
        if (radii[j] > 0) cut += " && r2 >= " + std::to_string(radii[j] * radii[j]);
        return cut;
    }
};

Regions ParseRegions(const std::string& text) {
    Regions regions;
    std::istringstream list(text);
    for (double r; list >> r;) {
        if (r < 0 || (!regions.radii.empty() && r <= regions.radii.back())) return {};
        regions.radii.push_back(r);
    }
    return regions;
}

std::unique_ptr<TH1D> NewHistogram(const std::string& name, int bins, double min, double max) {
    auto h = std::make_unique<TH1D>(name.c_str(), "", bins, min, max);
    h->SetDirectory(nullptr);
    h->Sumw2();
    return h;
}

std::unique_ptr<TH1D> NewHistogram(const std::string& name, const std::vector<double>& edges) {
    auto h = std::make_unique<TH1D>(name.c_str(), "", edges.size() - 1, edges.data());
    h->SetDirectory(nullptr);
    return h;
}

// The files of a folder with a prefix and a suffix, sorted
std::vector<std::string> FindFiles(const std::string& directory, const std::string& prefix,
                                   const std::string& suffix) {
    std::vector<std::string> names;
    TSystemDirectory folder("files", directory.c_str());
    std::unique_ptr<TList> files(folder.GetListOfFiles());
    if (!files) return names;
    for (auto object : *files) {
        const std::string file = object->GetName();
        if (file.size() <= prefix.size() + suffix.size() || file.rfind(prefix, 0) != 0) continue;
        if (file.compare(file.size() - suffix.size(), suffix.size(), suffix) != 0) continue;
        names.push_back(file);
    }
    std::sort(names.begin(), names.end());
    return names;
}

// The downward alphas in the window and out of it: counts and their Lxy
struct Alphas {
    double in = 0, out = 0;
    std::unique_ptr<TH1D> lxyIn, lxyOut;
    // The excess of the window (in units of the counts)
    double Excess() const { return in - kWindowScale * out; }
    double ExcessError() const { return std::sqrt(in + kWindowScale * kWindowScale * out); }
};

// A simulated sample: its alphas (counts) and its background per selection
struct Sample {
    std::string name, title;
    double hours = 0, activity = 0;  // exposure of the restG4 file, its activity (mBq)
    long long alphasInGas = 0;       // all the alphas over minAlphaEnergy in the gas above the readout
    Alphas alphas;
    std::unique_ptr<TH1D> energy, extent;  // the alphas of the window (MeV, |dZ| in mm)
    // Per selection, counts in the hours of the background data per mBq: in the regions, in the readout
    std::array<std::vector<double>, 2> regions;
    std::array<double, 2> readout = {0, 0};
    std::unique_ptr<TH1D> spectrum;  // log odds, the first region, counts in those hours per mBq
    // Per hour and mBq
    double Scale() const { return hours > 0 && activity > 0 ? 1 / (hours * activity) : 0; }
};

void ReadTruth(Sample& sample, const std::string& file, double minAlphaEnergy, double minLxy) {
    TRestRun run(file);
    sample.hours = run.GetExposureTime() / 3600;
    const YAML::Node geant4 = run.GetMetadata("geant4Metadata");
    // The activity of the generator, primaries per us: 1 mBq = 1e-9 per us
    sample.activity = geant4["generator"]["activity"].as<double>() * 1e9;
    int gasID = -1;
    for (const auto& volume : geant4["volumeNameMap"]) {
        if (volume.second.as<std::string>().find(kGasVolume) != std::string::npos) {
            gasID = volume.first.as<int>();
        }
    }
    std::printf("%s: exposure %.4g h, activity %.3g mBq, %s ID %d\n", sample.name.c_str(), sample.hours,
                sample.activity, kGasVolume.c_str(), gasID);
    sample.alphas.lxyIn = NewHistogram(sample.name + "_lxyIn", kLxyBins, 0, kLxyMax);
    sample.alphas.lxyOut = NewHistogram(sample.name + "_lxyOut", kLxyBins, 0, kLxyMax);
    sample.energy = NewHistogram(sample.name + "_energy", 90, 0, 9);
    sample.extent = NewHistogram(sample.name + "_extent", 32, 0, 32);

    TFile input(file.c_str());
    TTreeReader reader("TRestGeant4Event", &input);
    TTreeReaderArray<int> particle(reader, "fTrackParticleIDs"), start(reader, "fTrackStartIndices");
    TTreeReaderArray<int> nHits(reader, "fTrackNHits"), volume(reader, "fHitVolumeID");
    TTreeReaderArray<float> x(reader, "fHitX"), y(reader, "fHitY"), z(reader, "fHitZ");
    TTreeReaderArray<float> energy(reader, "fHitEnergy");
    while (reader.Next()) {
        for (size_t t = 0; t < particle.GetSize(); t++) {
            if (particle[t] != kAlphaID) continue;
            int first = -1, last = -1;
            double deposit = 0;
            for (int k = start[t]; k < start[t] + nHits[t]; k++) {
                if (volume[k] != gasID) continue;
                if (first < 0) first = k;
                last = k;
                deposit += energy[k];
            }
            if (first < 0 || deposit <= minAlphaEnergy) continue;
            sample.alphasInGas++;
            const double r = std::hypot(x[first], y[first]);
            if (r >= kFiducialRadius) continue;
            const double lxy = std::hypot(x[last] - x[first], y[last] - y[first]);
            if (lxy < minLxy) continue;
            if (r < kWindowRadius) {
                sample.alphas.in++;
                sample.alphas.lxyIn->Fill(lxy);
                sample.energy->Fill(deposit / 1000);
                sample.extent->Fill(std::abs(z[last] - z[first]));
            } else {
                sample.alphas.out++;
                sample.alphas.lxyOut->Fill(lxy);
            }
        }
    }
}

// The background of the simulations in the regions, per mBq in the hours of the background data
void ReadBackground(Sample& sample, const std::string& folder, const Regions& regions, double dataHours) {
    for (size_t s = 0; s < kSelections.size(); s++) {
        const std::string file = folder + "/datasets/Dataset_" + sample.name + kSelections[s].first + ".root";
        TRestDataSet dataSet(file);
        const double hours = dataSet.GetTotalExposureTime() / 3600;
        const double scale = hours > 0 && sample.activity > 0 ? dataHours / (hours * sample.activity) : 0;
        auto frame = dataSet.GetDataFrame().Filter(kEnergyWindow).Define("r2", kRadius2);
        auto readout = frame.Count();
        std::vector<ROOT::RDF::RResultPtr<ULong64_t>> counts;
        for (size_t j = 0; j < regions.Size(); j++) counts.push_back(frame.Filter(regions.Cut(j)).Count());
        ROOT::RDF::RResultPtr<TH1D> spectrum;
        if (s == 0) {
            spectrum = frame.Filter(regions.Cut(0))
                           .Define("energy", "double(calib_Energy)")
                           .Histo1D({"spectrum", "", kSpectrumBins, 1, 10}, "energy");
        }
        sample.readout[s] = *readout * scale;
        for (auto& count : counts) sample.regions[s].push_back(*count * scale);
        if (s == 0) {
            sample.spectrum.reset(static_cast<TH1D*>(spectrum->Clone((sample.name + "_spectrum").c_str())));
            sample.spectrum->SetDirectory(nullptr);
            sample.spectrum->Scale(scale);
        }
    }
}

// The background data: 1-10 keV with the veto cut, counts in the regions and the spectrum of the first one
struct Measured {
    double hours = 0;
    std::string runs;
    std::vector<double> counts;
    std::unique_ptr<TH1D> spectrum;
    double Density(size_t j, const Regions& regions) const { return counts[j] / regions.Area(j); }
};

Measured ReadMeasured(const std::string& directory, const Regions& regions) {
    Measured measured;
    measured.counts.assign(regions.Size(), 0);
    measured.spectrum = NewHistogram("data_spectrum", kSpectrumBins, 1, 10);
    for (const auto& file : FindFiles(directory, kBackgroundPrefix, kBackgroundSuffix)) {
        const std::string run = file.substr(
            kBackgroundPrefix.size(), file.size() - kBackgroundPrefix.size() - kBackgroundSuffix.size());
        measured.runs += (measured.runs.empty() ? "" : " ") + run;
        TRestDataSet dataSet(directory + "/" + file);
        measured.hours += dataSet.GetTotalTime() / 3600;
        auto frame = dataSet.GetDataFrame();
        std::string cut = kEnergyWindow;
        if (frame.HasColumn("vetoCoincidentTrigger") && frame.HasColumn("vetoLargeTrigger")) {
            cut += " && " + kVetoCut;
        } else {
            std::printf("Background %s: no columns of the vetoes, no veto cut\n", run.c_str());
        }
        auto selected = frame.Filter(cut).Define("r2", kRadius2);
        std::vector<ROOT::RDF::RResultPtr<ULong64_t>> counts;
        for (size_t j = 0; j < regions.Size(); j++) counts.push_back(selected.Filter(regions.Cut(j)).Count());
        auto spectrum = selected.Filter(regions.Cut(0))
                            .Define("energy", "double(calib_Energy)")
                            .Histo1D({"spectrum", "", kSpectrumBins, 1, 10}, "energy");
        for (size_t j = 0; j < regions.Size(); j++) measured.counts[j] += *counts[j];
        measured.spectrum->Add(spectrum.GetPtr());
    }
    return measured;
}

// The LowGain runs of the folder (Dataset_LowGain<N>.root), those of the list if any
std::vector<int> FindRuns(const std::string& directory, const std::string& runList) {
    const std::string prefix = "Dataset_LowGain", suffix = ".root";
    std::vector<int> numbers, selected;
    std::istringstream list(runList);
    for (int number; list >> number;) selected.push_back(number);
    for (const auto& file : FindFiles(directory, prefix, suffix)) {
        const std::string number = file.substr(prefix.size(), file.size() - prefix.size() - suffix.size());
        if (number.empty() || number.find_first_not_of("0123456789") != std::string::npos) continue;
        const int n = std::stoi(number);
        if (selected.empty() || std::find(selected.begin(), selected.end(), n) != selected.end()) {
            numbers.push_back(n);
        }
    }
    std::sort(numbers.begin(), numbers.end());
    return numbers;
}

// The downward alphas of the data in the window and out of it with Lxy >= minLxy (those below in short); the
// hours of the runs
double ReadData(Alphas& alphas, Alphas& short_, const std::string& directory, const std::vector<int>& runs,
                double minDataEnergy, double minLxy) {
    alphas.lxyIn = NewHistogram("data_lxyIn", kLxyBins, 0, kLxyMax);
    alphas.lxyOut = NewHistogram("data_lxyOut", kLxyBins, 0, kLxyMax);
    double seconds = 0;
    for (int number : runs) {
        TRestDataSet dataSet(directory + "/Dataset_LowGain" + std::to_string(number) + ".root");
        seconds += dataSet.GetTotalTime();
        auto frame = dataSet.GetDataFrame();
        std::string cut = "tckLineAna_OriginX * tckLineAna_OriginX + tckLineAna_OriginY * tckLineAna_OriginY";
        cut += " < " + std::to_string(kFiducialRadius * kFiducialRadius) + " && tckLineAna_Energy > " +
               std::to_string(minDataEnergy) + " && tckLineAna_Downwards > 0";
        if (frame.HasColumn(kEnergyBalance)) {
            cut += " && std::abs(" + kEnergyBalance + ") < " + std::to_string(kMaxEnergyBalance);
        } else {
            std::printf("Run %d: no %s, no cut of the noisy events\n", number, kEnergyBalance.c_str());
        }
        auto downwards =
            frame.Filter(cut)
                .Define("r", "std::hypot(double(tckLineAna_OriginX), double(tckLineAna_OriginY))")
                .Define("lxy",
                        "std::hypot(double(tckLineAna_EndX - tckLineAna_OriginX), "
                        "double(tckLineAna_EndY - tckLineAna_OriginY))");
        const std::string window = "r < " + std::to_string(kWindowRadius);
        const std::string isShort = "lxy < " + std::to_string(minLxy);
        auto kept = downwards.Filter("!(" + isShort + ")");
        auto in = kept.Filter(window).Histo1D({"in", "", kLxyBins, 0, kLxyMax}, "lxy");
        auto out = kept.Filter("!(" + window + ")").Histo1D({"out", "", kLxyBins, 0, kLxyMax}, "lxy");
        auto nIn = kept.Filter(window).Count();
        auto nOut = kept.Filter("!(" + window + ")").Count();
        auto shortIn = downwards.Filter(isShort).Filter(window).Count();
        auto shortOut = downwards.Filter(isShort).Filter("!(" + window + ")").Count();
        alphas.lxyIn->Add(in.GetPtr());
        alphas.lxyOut->Add(out.GetPtr());
        alphas.in += *nIn;
        alphas.out += *nOut;
        short_.in += *shortIn;
        short_.out += *shortOut;
    }
    return seconds / 3600;
}

// A fit of the activities (mBq) of the samples to the Lxy of the data
struct Fit {
    std::string name;
    std::array<double, 2> activity = {0, 0};
    std::array<std::array<double, 2>, 2> covariance = {{{0, 0}, {0, 0}}};
    double nll = 0;
    int status = -1;
    std::vector<double> background;  // b_i, the background of the window per bin
    double Error(size_t k) const { return std::sqrt(std::max(0., covariance[k][k])); }
};

// Fit with the samples free (true) or fixed at 0 (false)
Fit FitActivities(const std::string& name, const Alphas& data, double hours,
                  const std::vector<Sample>& samples, const std::array<bool, 2>& free) {
    const int n = kLxyBins;
    std::array<std::vector<double>, 2> in, out;
    for (size_t k = 0; k < samples.size(); k++) {
        for (int i = 1; i <= n; i++) {
            in[k].push_back(hours * samples[k].alphas.lxyIn->GetBinContent(i) * samples[k].Scale());
            out[k].push_back(hours * samples[k].alphas.lxyOut->GetBinContent(i) * samples[k].Scale());
        }
    }
    auto nll = [&](const double* p) {
        double sum = 0;
        for (int i = 0; i < n; i++) {
            const double b = p[2 + i];
            const double muIn = std::max(1e-12, b + p[0] * in[0][i] + p[1] * in[1][i]);
            const double muOut = std::max(1e-12, b / kWindowScale + p[0] * out[0][i] + p[1] * out[1][i]);
            sum += muIn - data.lxyIn->GetBinContent(i + 1) * std::log(muIn);
            sum += muOut - data.lxyOut->GetBinContent(i + 1) * std::log(muOut);
        }
        return sum;
    };
    std::unique_ptr<ROOT::Math::Minimizer> minimizer(
        ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    ROOT::Math::Functor function(nll, 2 + n);
    minimizer->SetFunction(function);
    minimizer->SetErrorDef(0.5);
    minimizer->SetPrintLevel(0);
    minimizer->SetMaxFunctionCalls(100000);
    for (size_t k = 0; k < 2; k++) {
        const std::string parameter = std::string("a_") + samples[k].name;
        if (free[k]) {
            minimizer->SetLowerLimitedVariable(k, parameter, 0.1, 0.01, 0);
        } else {
            minimizer->SetFixedVariable(k, parameter, 0);
        }
    }
    for (int i = 0; i < n; i++) {
        const double start = kWindowScale * data.lxyOut->GetBinContent(i + 1) + 0.1;
        minimizer->SetLowerLimitedVariable(2 + i, "b" + std::to_string(i), start, 0.1, 0);
    }
    Fit fit;
    fit.name = name;
    minimizer->Minimize();
    minimizer->Hesse();
    fit.status = minimizer->Status();
    fit.nll = minimizer->MinValue();
    for (size_t k = 0; k < 2; k++) {
        fit.activity[k] = minimizer->X()[k];
        for (size_t l = 0; l < 2; l++) {
            fit.covariance[k][l] = free[k] && free[l] ? minimizer->CovMatrix(k, l) : 0;
        }
    }
    for (int i = 0; i < n; i++) fit.background.push_back(minimizer->X()[2 + i]);
    return fit;
}

// The prediction of the fit for a quantity of the samples (its value per mBq of each), and its error
double Predict(const Fit& fit, const std::array<double, 2>& perMBq) {
    return fit.activity[0] * perMBq[0] + fit.activity[1] * perMBq[1];
}

double PredictError(const Fit& fit, const std::array<double, 2>& perMBq) {
    double variance = 0;
    for (size_t k = 0; k < 2; k++) {
        for (size_t l = 0; l < 2; l++) variance += perMBq[k] * perMBq[l] * fit.covariance[k][l];
    }
    return std::sqrt(std::max(0., variance));
}

// The log odds background of the samples in a region, per mBq
std::array<double, 2> PerMBq(const std::vector<Sample>& samples, size_t j) {
    return {samples[0].regions[0][j], samples[1].regions[0][j]};
}

// The activity of one sample (per mBq in the regions: perMBq) that leaves the rest of the data flat: least
// squares of counts = fixed + a * perMBq + density * area, the variances those of the data and of fixed
struct Flat {
    double activity = 0, activityError = 0, density = 0, densityError = 0, chi2 = 0;
    int ndf = -1;
};

Flat FitFlat(const Measured& measured, const std::vector<double>& fixed,
             const std::vector<double>& fixedErrors, const std::vector<double>& perMBq,
             const Regions& regions) {
    Flat flat;
    double sss = 0, ssa = 0, saa = 0, ssy = 0, say = 0;
    for (size_t j = 0; j < regions.Size(); j++) {
        const double variance = std::max(1., measured.counts[j]) + fixedErrors[j] * fixedErrors[j];
        const double y = measured.counts[j] - fixed[j], s = perMBq[j], a = regions.Area(j);
        sss += s * s / variance;
        ssa += s * a / variance;
        saa += a * a / variance;
        ssy += s * y / variance;
        say += a * y / variance;
    }
    const double determinant = sss * saa - ssa * ssa;
    if (regions.Size() < 2 || determinant <= 0) return flat;
    flat.activity = (saa * ssy - ssa * say) / determinant;
    flat.density = (sss * say - ssa * ssy) / determinant;
    flat.activityError = std::sqrt(saa / determinant);
    flat.densityError = std::sqrt(sss / determinant);
    for (size_t j = 0; j < regions.Size(); j++) {
        const double variance = std::max(1., measured.counts[j]) + fixedErrors[j] * fixedErrors[j];
        const double residual =
            measured.counts[j] - fixed[j] - flat.activity * perMBq[j] - flat.density * regions.Area(j);
        flat.chi2 += residual * residual / variance;
    }
    flat.ndf = regions.Size() - 2;
    return flat;
}

void Style(TH1& h, int color, const char* title) {
    h.SetLineColor(color);
    h.SetMarkerColor(color);
    h.SetLineWidth(2);
    h.SetTitle(title);
}

}  // namespace

void WindowContamination(const std::string& lowGainDir = "lowgain", const std::string& runList = "",
                         const std::string& simulationDir = "simulations-centred",
                         const std::string& backgroundDir = "background",
                         const std::string& regionList = "0 10 25",
                         const std::string& outputFileName = "WindowContamination.pdf",
                         double minAlphaEnergy = 1000, double minDataEnergy = 160000, double minLxy = 5) {
    gStyle->SetOptStat(0);
    const Regions regions = ParseRegions(regionList);
    if (regions.Size() == 0) {
        std::printf("Wrong regions \"%s\": at least two increasing radii (mm), e.g. \"0 10 25\"\n",
                    regionList.c_str());
        return;
    }
    // The background data
    const Measured measured = ReadMeasured(backgroundDir, regions);
    if (measured.runs.empty()) {
        std::printf("No %s<B>%s in %s\n", kBackgroundPrefix.c_str(), kBackgroundSuffix.c_str(),
                    backgroundDir.c_str());
        return;
    }
    // The simulations
    std::vector<Sample> samples;
    for (const auto& [name, title] : kSamples) {
        Sample sample;
        sample.name = name;
        sample.title = title;
        ReadTruth(sample, simulationDir + "/Run00001_" + sample.name + "_IAXO.root", minAlphaEnergy, minLxy);
        ReadBackground(sample, simulationDir, regions, measured.hours);
        samples.push_back(std::move(sample));
    }
    // The alphas of the data
    const auto runs = FindRuns(lowGainDir, runList);
    if (runs.empty()) {
        std::printf("No Dataset_LowGain<N>.root of the runs in %s\n", lowGainDir.c_str());
        return;
    }
    Alphas data;
    Alphas shortTracks;
    const double hours = ReadData(data, shortTracks, lowGainDir, runs, minDataEnergy, minLxy);
    std::string runNames;
    for (int run : runs) runNames += (runNames.empty() ? "" : " ") + std::to_string(run);

    // The alphas
    std::printf("\nAlphas over %.0f keV in the gas above the readout (simulations, Geant4 truth; in the\n"
                "gas: all of them) and downward alphas over %.0f ADC (data), with Lxy >= %.0f mm, the\n"
                "origin in the window (r < %.0f mm) and out of it (%.0f-%.0f mm); the excess of the window\n"
                "over the density out of it. Simulations per hour and mBq:\n\n",
                minAlphaEnergy, minDataEnergy, minLxy, kWindowRadius, kWindowRadius, kFiducialRadius);
    std::printf("%-12s %-32s %12s %12s %12s %14s\n", "Sample", "", "In the gas", "Window", "Out", "Excess");
    for (const auto& s : samples) {
        std::printf("%-12s %-32s %12.4g %12.4g %12.4g %14.4g\n", s.name.c_str(), s.title.c_str(),
                    s.alphasInGas * s.Scale(), s.alphas.in * s.Scale(), s.alphas.out * s.Scale(),
                    s.alphas.Excess() * s.Scale());
    }
    std::printf("\nData, runs %s (%.2f h): %.0f downward alphas in the window, %.0f out of it;\n"
                "excess %.4g +- %.2g per hour.\n",
                runNames.c_str(), hours, data.in, data.out, data.Excess() / hours,
                data.ExcessError() / hours);
    std::printf("Excluded, Lxy < %.0f mm: %.0f in the window, %.0f out of it; excess %.4g +- %.2g per\n"
                "hour.\n",
                minLxy, shortTracks.in, shortTracks.out, shortTracks.Excess() / hours,
                shortTracks.ExcessError() / hours);

    // The background of the simulations per mBq and the data, in the regions
    std::printf("\nBackground of 1-10 keV in the regions (main track): the selected simulations per mBq and\n"
                "the data (log odds and veto cut, backgrounds %s: %.1f h):\n\n",
                measured.runs.c_str(), measured.hours);
    std::printf("%-32s", "");
    for (size_t j = 0; j < regions.Size(); j++) std::printf(" %18s", regions.Name(j).c_str());
    std::printf(" %18s\n", "Readout");
    for (const auto& s : samples) {
        for (size_t k = 0; k < kSelections.size(); k++) {
            std::printf("%-32s", Form("%s, %s", s.name.c_str(), kSelections[k].second));
            for (const double v : s.regions[k]) std::printf(" %18.4g", v);
            std::printf(" %18.4g\n", s.readout[k]);
        }
    }
    std::printf("%-32s", "Data");
    for (const double v : measured.counts) std::printf(" %18.4g", v);
    std::printf("\n%-32s", "Area (cm2)");
    for (size_t j = 0; j < regions.Size(); j++) std::printf(" %18.4g", regions.Area(j));
    std::printf("\n%-32s", "Data per cm2");
    for (size_t j = 0; j < regions.Size(); j++) {
        std::printf(" %18s", ValueError(measured.Density(j, regions),
                                        std::sqrt(measured.counts[j]) / regions.Area(j))
                                 .c_str());
    }
    std::printf("\n");

    // The activities: from the excess alone (each sample) and the fits of the Lxy
    std::printf("\nActivities (mBq) from the excess of the alphas alone, each sample explaining all of\n"
                "it:\n");
    for (size_t k = 0; k < samples.size(); k++) {
        const double perMBq = samples[k].alphas.Excess() * samples[k].Scale();
        const double a = perMBq > 0 ? data.Excess() / hours / perMBq : 0;
        const double error = perMBq > 0 ? data.ExcessError() / hours / perMBq : 0;
        std::printf("  %-12s %.3g +- %.2g mBq\n", samples[k].name.c_str(), a, error);
    }
    std::vector<Fit> fits;
    fits.push_back(FitActivities("Both", data, hours, samples, {true, true}));
    fits.push_back(FitActivities("Only " + samples[0].name, data, hours, samples, {true, false}));
    fits.push_back(FitActivities("Only " + samples[1].name, data, hours, samples, {false, true}));
    std::printf("\nFits of the Lxy of the alphas in and out of the window (%d bins, %.0f-%.0f mm; Poisson\n"
                "likelihood, a free background per bin; -2 ln L relative to the fit with both):\n\n",
                kLxyBins, 0., kLxyMax);
    std::printf("%-20s %22s %22s %12s %8s\n", "Fit", Form("a_%s (mBq)", samples[0].name.c_str()),
                Form("a_%s (mBq)", samples[1].name.c_str()), "-2 Delta lnL", "Status");
    for (const auto& fit : fits) {
        std::printf("%-20s %22s %22s %12.2f %8d\n", fit.name.c_str(),
                    ValueError(fit.activity[0], fit.Error(0)).c_str(),
                    ValueError(fit.activity[1], fit.Error(1)).c_str(), 2 * (fit.nll - fits[0].nll),
                    fit.status);
    }
    const double correlation = fits[0].Error(0) > 0 && fits[0].Error(1) > 0
                                   ? fits[0].covariance[0][1] / (fits[0].Error(0) * fits[0].Error(1))
                                   : 0;
    std::printf("Correlation of the activities of the fit with both: %.2f\n", correlation);

    // The cathode out of the window, from its alphas as 210Pb on its surface
    const double alphaDensity = data.out / (hours * Regions::AreaBetween(kWindowRadius, kFiducialRadius));
    const double windowAlphas = samples[0].alphas.in * samples[0].Scale();
    const double yield = windowAlphas > 0 ? samples[0].readout[0] / (windowAlphas * measured.hours) : 0;
    std::vector<double> cathode, cathodeErrors;
    for (size_t j = 0; j < regions.Size(); j++) {
        cathode.push_back(alphaDensity * measured.hours * yield * regions.AreaBeyond(j, kWindowRadius));
        cathodeErrors.push_back(data.out > 0 ? cathode.back() / std::sqrt(data.out) : 0);
    }
    std::printf("\nThe cathode out of the window (%.0f-%.0f mm), as 210Pb on its surface: %.0f alphas,\n"
                "%.3g per hour and cm2 (those of the gas included); %.3g events of 1-10 keV per alpha\n"
                "(%s, log odds: the readout over its alphas of the window).\n",
                kWindowRadius, kFiducialRadius, data.out, alphaDensity, yield, samples[0].name.c_str());

    // The background predicted in the regions and the rest of the data
    std::printf("\nBackground of 1-10 keV predicted in the regions in %.1f h (log odds) by the activities\n"
                "of each fit (the window) and by the cathode out of the window; the rest of the data per\n"
                "cm2 (data - window - cathode):\n\n",
                measured.hours);
    std::printf("%-32s", "");
    for (size_t j = 0; j < regions.Size(); j++) std::printf(" %18s", regions.Name(j).c_str());
    std::printf("\n");
    for (const auto& fit : fits) {
        std::printf("%-32s", ("Window, " + fit.name).c_str());
        for (size_t j = 0; j < regions.Size(); j++) {
            const auto perMBq = PerMBq(samples, j);
            std::printf(" %18s", ValueError(Predict(fit, perMBq), PredictError(fit, perMBq)).c_str());
        }
        std::printf("\n");
    }
    std::printf("%-32s", "Cathode out of the window");
    for (size_t j = 0; j < regions.Size(); j++) {
        std::printf(" %18s", ValueError(cathode[j], cathodeErrors[j]).c_str());
    }
    std::printf("\n%-32s", "Data");
    for (const double v : measured.counts) std::printf(" %18.4g", v);
    std::printf("\n");
    // The rest per cm2 of each fit (residual) and its error
    auto rest = [&](const Fit* fit, size_t j) -> std::pair<double, double> {
        const auto perMBq = PerMBq(samples, j);
        const double window = fit ? Predict(*fit, perMBq) : 0;
        const double windowError = fit ? PredictError(*fit, perMBq) : 0;
        const double value = measured.counts[j] - window - cathode[j];
        const double error = std::sqrt(measured.counts[j] + windowError * windowError +
                                       cathodeErrors[j] * cathodeErrors[j]);
        return {value / regions.Area(j), error / regions.Area(j)};
    };
    std::printf("%-32s", "Rest per cm2, no window");
    for (size_t j = 0; j < regions.Size(); j++) {
        const auto [value, error] = rest(nullptr, j);
        std::printf(" %18s", ValueError(value, error).c_str());
    }
    std::printf("\n");
    for (const auto& fit : fits) {
        std::printf("%-32s", ("Rest per cm2, " + fit.name).c_str());
        for (size_t j = 0; j < regions.Size(); j++) {
            const auto [value, error] = rest(&fit, j);
            std::printf(" %18s", ValueError(value, error).c_str());
        }
        std::printf("\n");
    }

    // The activity of each sample alone that leaves the rest flat
    std::printf("\nActivity of each sample alone that leaves the rest of the data (data - window - cathode)\n"
                "flat in the regions (least squares with a common density; from the background alone):\n\n");
    for (size_t k = 0; k < samples.size(); k++) {
        std::vector<double> perMBq;
        for (size_t j = 0; j < regions.Size(); j++) perMBq.push_back(samples[k].regions[0][j]);
        const Flat flat = FitFlat(measured, cathode, cathodeErrors, perMBq, regions);
        if (flat.ndf < 0) {
            std::printf("  %-12s no solution\n", samples[k].name.c_str());
            continue;
        }
        std::printf("  %-12s %s mBq, rest %s per cm2, chi2 %.2f for %d degrees of freedom%s\n",
                    samples[k].name.c_str(), ValueError(flat.activity, flat.activityError).c_str(),
                    ValueError(flat.density, flat.densityError).c_str(), flat.chi2, flat.ndf,
                    flat.ndf == 0 ? " (exact)" : "");
    }
    std::printf("\nThe activities of the alphas are those of the LowGain runs (%s), the background data\n"
                "another period: the radon progeny follows the radon in the gas, 210Pb is constant (22\n"
                "years).\n",
                runNames.c_str());

    // The plots
    TCanvas canvas("canvas", "", 1600, 1000);
    const std::string pdf = outputFileName;
    canvas.Print((pdf + "[").c_str());
    std::vector<std::unique_ptr<TObject>> keep;
    const std::array<int, 2> colors = {kBlue + 1, kRed + 1};

    // 1. The Lxy of the data in the window with the fit with both, the excess, the templates
    {
        canvas.Clear();
        canvas.Divide(2, 2);
        const Fit& fit = fits[0];
        canvas.cd(1);
        const std::string stackTitle =
            "Downward alphas in the window, runs " + runNames + ";L_{xy} (mm);Alphas";
        auto stack = std::make_unique<THStack>("fitStack", stackTitle.c_str());
        auto background = NewHistogram("fitBackground", kLxyBins, 0, kLxyMax);
        for (int i = 0; i < kLxyBins; i++) background->SetBinContent(i + 1, fit.background[i]);
        background->SetFillColor(kGray);
        stack->Add(background.get());
        std::vector<std::unique_ptr<TH1D>> parts;
        for (size_t k = 0; k < samples.size(); k++) {
            auto h = NewHistogram("fitPart" + std::to_string(k), kLxyBins, 0, kLxyMax);
            h->Add(samples[k].alphas.lxyIn.get(), hours * samples[k].Scale() * fit.activity[k]);
            h->SetFillColor(colors[k]);
            h->SetLineColor(colors[k]);
            stack->Add(h.get());
            parts.push_back(std::move(h));
        }
        stack->SetMaximum(1.3 * std::max(stack->GetMaximum(), data.lxyIn->GetMaximum() + 3));
        stack->Draw("hist");
        data.lxyIn->SetMarkerStyle(20);
        data.lxyIn->Draw("e1 same");
        auto legend = std::make_unique<TLegend>(0.5, 0.65, 0.88, 0.88);
        legend->AddEntry(data.lxyIn.get(), "Data", "lp");
        legend->AddEntry(background.get(), "Background (fit)", "f");
        for (size_t k = 0; k < samples.size(); k++) {
            legend->AddEntry(parts[k].get(), Form("%s, %.3g mBq", samples[k].name.c_str(), fit.activity[k]),
                             "f");
        }
        legend->Draw();

        // The excess per bin: the window minus out of it scaled
        canvas.cd(2);
        auto excess = NewHistogram("dataExcess", kLxyBins, 0, kLxyMax);
        excess->Add(data.lxyIn.get(), data.lxyOut.get(), 1, -kWindowScale);
        Style(*excess, kBlack, "Excess of the window (in - s * out);L_{xy} (mm);Alphas");
        excess->SetMarkerStyle(20);
        excess->Draw("e1");
        for (auto& h : parts) h->Draw("hist same");
        excess->Draw("e1 same");

        // The templates per hour and mBq
        canvas.cd(3);
        double maximum = 0;
        std::vector<std::unique_ptr<TH1D>> templates;
        for (size_t k = 0; k < samples.size(); k++) {
            auto h = NewHistogram("template" + std::to_string(k), kLxyBins, 0, kLxyMax);
            h->Add(samples[k].alphas.lxyIn.get(), samples[k].Scale());
            Style(*h, colors[k], "Simulations, alphas in the window;L_{xy} (mm);Alphas per hour and mBq");
            maximum = std::max(maximum, h->GetMaximum());
            templates.push_back(std::move(h));
        }
        auto templateLegend = std::make_unique<TLegend>(0.55, 0.75, 0.88, 0.88);
        for (size_t k = 0; k < templates.size(); k++) {
            templates[k]->SetMaximum(1.2 * maximum);
            templates[k]->Draw(k == 0 ? "hist" : "hist same");
            templateLegend->AddEntry(templates[k].get(), samples[k].title.c_str(), "l");
        }
        templateLegend->Draw();

        // The energy in the gas of the alphas of the simulations
        canvas.cd(4);
        maximum = 0;
        std::vector<std::unique_ptr<TH1D>> energies;
        for (size_t k = 0; k < samples.size(); k++) {
            auto h = NewHistogram("energy" + std::to_string(k), 90, 0, 9);
            h->Add(samples[k].energy.get(), samples[k].Scale());
            Style(*h, colors[k],
                  "Simulations, alphas in the window;Energy in the gas (MeV);Alphas per hour and mBq");
            maximum = std::max(maximum, h->GetMaximum());
            energies.push_back(std::move(h));
        }
        for (size_t k = 0; k < energies.size(); k++) {
            energies[k]->SetMaximum(1.2 * maximum);
            energies[k]->Draw(k == 0 ? "hist" : "hist same");
        }
        templateLegend->Draw();
        canvas.Print(pdf.c_str());
        keep.push_back(std::move(stack));
        keep.push_back(std::move(background));
        keep.push_back(std::move(legend));
        keep.push_back(std::move(excess));
        keep.push_back(std::move(templateLegend));
        for (auto* list : {&parts, &templates, &energies}) {
            for (auto& h : *list) keep.push_back(std::move(h));
        }
    }

    // 2. The Z extent of the alphas of the simulations and the background they give in the first region
    // against the data (log odds)
    {
        canvas.Clear();
        canvas.Divide(2, 1);
        canvas.cd(1);
        double maximum = 0;
        std::vector<std::unique_ptr<TH1D>> extents;
        for (size_t k = 0; k < samples.size(); k++) {
            auto h = NewHistogram("extent" + std::to_string(k), 32, 0, 32);
            h->Add(samples[k].extent.get(), samples[k].Scale());
            Style(*h, colors[k], "Simulations, alphas in the window;|#DeltaZ| (mm);Alphas per hour and mBq");
            maximum = std::max(maximum, h->GetMaximum());
            extents.push_back(std::move(h));
        }
        auto legend = std::make_unique<TLegend>(0.15, 0.75, 0.5, 0.88);
        for (size_t k = 0; k < extents.size(); k++) {
            extents[k]->SetMaximum(1.2 * maximum);
            extents[k]->Draw(k == 0 ? "hist" : "hist same");
            legend->AddEntry(extents[k].get(), samples[k].title.c_str(), "l");
        }
        legend->Draw();

        canvas.cd(2);
        const std::string spectrumTitle =
            Form("Background predicted (fit with both) and data, log odds, %s, %.1f h;Energy (keV);Counts",
                 regions.Name(0).c_str(), measured.hours);
        auto stack = std::make_unique<THStack>("spectrumStack", spectrumTitle.c_str());
        std::vector<std::unique_ptr<TH1D>> spectra;
        for (size_t k = 0; k < samples.size(); k++) {
            auto h = std::unique_ptr<TH1D>(
                static_cast<TH1D*>(samples[k].spectrum->Clone(Form("predicted%zu", k))));
            h->SetDirectory(nullptr);
            h->Scale(fits[0].activity[k]);
            h->SetFillColor(colors[k]);
            h->SetLineColor(colors[k]);
            stack->Add(h.get());
            spectra.push_back(std::move(h));
        }
        const double top = measured.spectrum->GetBinContent(measured.spectrum->GetMaximumBin()) +
                           measured.spectrum->GetBinError(measured.spectrum->GetMaximumBin());
        stack->SetMaximum(1.3 * std::max(stack->GetMaximum(), top));
        stack->Draw("hist");
        measured.spectrum->SetMarkerStyle(20);
        measured.spectrum->SetLineColor(kBlack);
        measured.spectrum->SetMarkerColor(kBlack);
        measured.spectrum->Draw("e1 same");
        auto spectrumLegend = std::make_unique<TLegend>(0.5, 0.75, 0.88, 0.88);
        spectrumLegend->AddEntry(measured.spectrum.get(), "Data", "lp");
        for (size_t k = 0; k < samples.size(); k++) {
            spectrumLegend->AddEntry(spectra[k].get(), samples[k].title.c_str(), "f");
        }
        spectrumLegend->Draw();
        canvas.Print(pdf.c_str());
        keep.push_back(std::move(stack));
        keep.push_back(std::move(legend));
        keep.push_back(std::move(spectrumLegend));
        for (auto* list : {&extents, &spectra}) {
            for (auto& h : *list) keep.push_back(std::move(h));
        }
    }

    // 3. The background per cm2 in the regions: the data against the window (fit with both) and the cathode
    // out of the window; the rest of the data of each fit
    {
        canvas.Clear();
        canvas.Divide(2, 1);
        canvas.cd(1);
        auto dataDensity = NewHistogram("dataDensity", regions.radii);
        auto cathodeDensity = NewHistogram("cathodeDensity", regions.radii);
        std::vector<std::unique_ptr<TH1D>> windowDensity;
        for (size_t k = 0; k < samples.size(); k++) {
            windowDensity.push_back(NewHistogram("windowDensity" + std::to_string(k), regions.radii));
        }
        for (size_t j = 0; j < regions.Size(); j++) {
            dataDensity->SetBinContent(j + 1, measured.Density(j, regions));
            dataDensity->SetBinError(j + 1, std::sqrt(measured.counts[j]) / regions.Area(j));
            cathodeDensity->SetBinContent(j + 1, cathode[j] / regions.Area(j));
            for (size_t k = 0; k < samples.size(); k++) {
                windowDensity[k]->SetBinContent(
                    j + 1, fits[0].activity[k] * samples[k].regions[0][j] / regions.Area(j));
            }
        }
        const std::string densityTitle =
            Form("Background of 1-10 keV, log odds, %.1f h;r of the main track (mm);Counts per cm^{2}",
                 measured.hours);
        auto stack = std::make_unique<THStack>("densityStack", densityTitle.c_str());
        cathodeDensity->SetFillColor(kGray);
        stack->Add(cathodeDensity.get());
        for (size_t k = 0; k < samples.size(); k++) {
            windowDensity[k]->SetFillColor(colors[k]);
            windowDensity[k]->SetLineColor(colors[k]);
            stack->Add(windowDensity[k].get());
        }
        double top = 0;
        for (size_t j = 0; j < regions.Size(); j++) {
            top = std::max(top, dataDensity->GetBinContent(j + 1) + dataDensity->GetBinError(j + 1));
        }
        stack->SetMaximum(1.3 * std::max(stack->GetMaximum(), top));
        stack->Draw("hist");
        dataDensity->SetMarkerStyle(20);
        dataDensity->SetLineColor(kBlack);
        dataDensity->Draw("e1 same");
        auto legend = std::make_unique<TLegend>(0.45, 0.72, 0.88, 0.88);
        legend->AddEntry(dataDensity.get(), "Data", "lp");
        for (size_t k = 0; k < samples.size(); k++) {
            legend->AddEntry(windowDensity[k].get(),
                             Form("Window, %s, %.3g mBq", samples[k].name.c_str(), fits[0].activity[k]), "f");
        }
        legend->AddEntry(cathodeDensity.get(), "Cathode out of the window (its alphas)", "f");
        legend->Draw();

        canvas.cd(2);
        const std::array<int, 3> restColors = {kBlack, kBlue + 1, kRed + 1};
        const std::array<int, 3> markers = {20, 21, 22};
        std::vector<std::unique_ptr<TH1D>> rests;
        double low = 0, high = 0;
        for (size_t f = 0; f < fits.size(); f++) {
            auto h = NewHistogram("rest" + std::to_string(f), regions.radii);
            for (size_t j = 0; j < regions.Size(); j++) {
                const auto [value, error] = rest(&fits[f], j);
                h->SetBinContent(j + 1, value);
                h->SetBinError(j + 1, error);
                low = std::min(low, value - error);
                high = std::max(high, value + error);
            }
            Style(*h, restColors[f],
                  "Rest of the data (data - window - cathode);r of the main track (mm);Counts per cm^{2}");
            h->SetMarkerStyle(markers[f]);
            rests.push_back(std::move(h));
        }
        auto restLegend = std::make_unique<TLegend>(0.5, 0.75, 0.88, 0.88);
        for (size_t f = 0; f < rests.size(); f++) {
            rests[f]->SetMinimum(low < 0 ? 1.2 * low : 0);
            rests[f]->SetMaximum(1.3 * high);
            rests[f]->Draw(f == 0 ? "e1" : "e1 same");
            restLegend->AddEntry(rests[f].get(), ("Window of the fit: " + fits[f].name).c_str(), "lp");
        }
        restLegend->Draw();
        canvas.Print(pdf.c_str());
        keep.push_back(std::move(dataDensity));
        keep.push_back(std::move(cathodeDensity));
        keep.push_back(std::move(stack));
        keep.push_back(std::move(legend));
        keep.push_back(std::move(restLegend));
        for (auto* list : {&windowDensity, &rests}) {
            for (auto& h : *list) keep.push_back(std::move(h));
        }
    }
    canvas.Print((pdf + "]").c_str());
    std::printf("\n%s written\n", pdf.c_str());
}
