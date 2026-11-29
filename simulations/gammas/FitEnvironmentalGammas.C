// Flux of the gammas of the laboratory from the spectra of the 3" x 3" NaI measured in the IAXOLab (forward
// folding): each measured spectrum is fitted by the spectra simulated for the sources of the gammas (the
// templates, ../NaI.yaml with a flux of 1 gamma / s / cm2: the lines of K40, U238 and Th232 and the
// continuum of the formula EnvironmentalGammas), with the resolution of the NaI folded, plus the
// intrinsic background of the detector (the spectrum measured inside the closed lead shielding, fixed).
//
// Templates (sphere of 10 cm, flux 1; spectrum formula is the default, its file Run00001_gamma_sphere_NaI):
//   restG4 IAXO/simulations/NaI.yaml --set spectrum=K40 --set sphereRadius="10 cm" --set flux=1 \
//       -e 1000000 -t 64          (and spectrum=U238, Th232, formula)
// Measured spectra: Merged_Background_<position>_900V_500Shaping.root of the directory of the
// measurements, written by its GammaAnalysis.C (CalibratedSpectrum: counts / s per channel, the energy
// axis of the calibration of the campaign; RawSpectrum: the counts, for the errors and the live time).
// launched from the folder of IAXO, with the directory of the measurements (gammas-measurement by default):
//   restRoot -l -b -q -e '.x IAXO/simulations/gammas/FitEnvironmentalGammas.C+("gammas-measurement")'
// or some positions only, e.g. ("gammas-measurement", "Position1,High").
//
// Model of the counts per second of a channel: intrinsic + sum_k flux_k * template_k, the templates folded
// with a Gaussian of sigma(E) = sqrt(s1^2 E + s2^2 E^2) and read at the energy g * E_channel + o (a gain
// and an offset correcting the calibration of the campaign, started from its K40 and Tl208 lines; the
// intrinsic background is moved to the true energy by its own Bi214 and K40 lines). The templates: the
// lines of K40, U238 and Th232 (gammas / s / cm2 of each source, all its lines) and the continuum in bands
// of the energy of the incident gamma (kContinuumBands, the events of the continuum template by their
// primary energy, its shape EnvironmentalGammas within each band; the flux of each band free: the shape of
// the continuum, the gammas scattered by the surroundings, is fitted). Free: the fluxes, s1, s2, g, o.
// Fitted in [eMin, eMax] (300 to 2800 keV by default), chi2 with the errors of the counts of the
// measurement and of the intrinsic background.
//
// Output (outputFileName): a directory per position with the measured spectrum, the model and its
// components (counts / s per channel, against the energy) and the source spectrum fitted,
// EnvironmentalGammas (bins of 1 keV up to 10 MeV, counts / s / cm2 per bin: the lines with the fluxes of
// their sources and the bands of the continuum), for Environmental.yaml; a canvas per position
// (<position>.pdf) and tables of the results. Environmental.yaml reads the source spectrum of a position
// (--set spectrum=<position>) with its total flux (--set flux=<total>).

#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TPad.h>
#include <TRestGeant4Metadata.h>
#include <TRestRun.h>
#include <TTree.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace {

constexpr int kTemplateBins = 3500;  // 1 keV bins of the deposited energy, 0 to 3.5 MeV
const std::vector<std::string> kLineSources = {"K40", "U238", "Th232"};
// Bands of the energy of the incident gammas of the continuum (keV), the range of EnvironmentalGammas
const std::vector<double> kContinuumBands = {250, 600, 1000, 1500, 2000, 2700, 10000};

// The formula EnvironmentalGammas of restG4 (shape), E^-1.5 exp(-E / 1.5 MeV), and its integral in [lo, hi]
double ContinuumShape(double e) { return std::pow(e / 1000, -1.5) * std::exp(-e / 1500); }
double ContinuumIntegral(double lo, double hi) {
    double sum = 0;
    for (double e = lo + 0.5; e < hi; e += 1) sum += ContinuumShape(e);
    return sum;
}

// Measured spectrum: counts / s per channel, the energy edges of the channels (calibration of the campaign),
// the variance of each channel ((counts / s)^2) and the cumulative rate at each edge
struct Spectrum {
    std::vector<double> rate, variance, edges, cumulative;
    double liveTime = 0;
};

// Cumulative sums of a content per bin, at the edges of the bins (one more value)
std::vector<double> CumulativeSums(const std::vector<double>& content) {
    std::vector<double> sums(content.size() + 1, 0);
    for (size_t i = 0; i < content.size(); i++) sums[i + 1] = sums[i] + content[i];
    return sums;
}

// Integral of a spectrum from its first edge to the energy e (its cumulative sums at the edges), the content
// of a bin spread uniformly over it
double Cumulative(const std::vector<double>& sums, const std::vector<double>& edges, double e) {
    if (e <= edges.front()) return 0;
    if (e >= edges.back()) return sums.back();
    const size_t i = std::upper_bound(edges.begin(), edges.end(), e) - edges.begin() - 1;
    return sums[i] + (sums[i + 1] - sums[i]) * (e - edges[i]) / (edges[i + 1] - edges[i]);
}

Spectrum ReadMeasured(const std::string& fileName) {
    Spectrum spectrum;
    std::unique_ptr<TFile> file(TFile::Open(fileName.c_str()));
    if (!file || file->IsZombie()) return spectrum;
    auto calibrated = file->Get<TH1>("CalibratedSpectrum");
    auto raw = file->Get<TH1>("RawSpectrum");
    if (!calibrated || !raw || calibrated->Integral() <= 0) return spectrum;
    spectrum.liveTime = raw->Integral() / calibrated->Integral();
    const int n = calibrated->GetNbinsX();
    for (int i = 1; i <= n; i++) {
        spectrum.rate.push_back(calibrated->GetBinContent(i));
        // At least one count: the channels without counts keep a finite error
        spectrum.variance.push_back(std::max(raw->GetBinContent(i), 1.) / std::pow(spectrum.liveTime, 2));
        spectrum.edges.push_back(calibrated->GetXaxis()->GetBinLowEdge(i));
    }
    spectrum.edges.push_back(calibrated->GetXaxis()->GetBinUpEdge(n));
    spectrum.cumulative = CumulativeSums(spectrum.rate);
    return spectrum;
}

// A gamma line (keV) and the window of the calibrated energy where its peak is searched
struct Line {
    double energy, lo, hi;
};
const Line kK40 = {1460.8, 1300, 1650}, kTl208 = {2614.5, 2400, 2850}, kBi214 = {1120.3, 1050, 1250};

// Gain and offset (true energy = g * calibrated energy + o) from two lines, their peaks the channels of the
// largest rate in their windows of the calibration of the campaign: it is not linear far from its sources
// (Co60, Na22), its offsets differ by up to 100 keV
std::pair<double, double> PeakCalibration(const Spectrum& spectrum, const Line& first, const Line& second) {
    // The channel of the largest rate above the straight line between the rates at the edges of the
    // window (the falling continuum otherwise puts the maximum at the lower edge)
    const auto peak = [&spectrum](double lo, double hi) {
        std::vector<std::pair<double, double>> window;  // (energy, rate)
        for (size_t i = 0; i < spectrum.rate.size(); i++) {
            const double center = (spectrum.edges[i] + spectrum.edges[i + 1]) / 2;
            if (center >= lo && center <= hi) window.emplace_back(center, spectrum.rate[i]);
        }
        if (window.size() < 3) return (lo + hi) / 2;
        const auto [e0, r0] = window.front();
        const auto [e1, r1] = window.back();
        double best = 0, energy = (lo + hi) / 2;
        for (const auto& [e, r] : window) {
            const double excess = r - (r0 + (r1 - r0) * (e - e0) / (e1 - e0));
            if (excess > best) {
                best = excess;
                energy = e;
            }
        }
        return energy;
    };
    const double low = peak(first.lo, first.hi), high = peak(second.lo, second.hi);
    const double g = (second.energy - first.energy) / (high - low);
    return {g, first.energy - g * low};
}

// The cumulative distribution of a standard Gaussian, tabulated (steps of 0.001 from -6 to 6) and
// interpolated: the folding of the templates calls it millions of times, std::erf is slower
double GaussianCDF(double z) {
    constexpr double kMax = 6, kStep = 0.001;
    static const std::vector<double> table = [] {
        std::vector<double> values;
        for (int i = 0; i <= static_cast<int>(2 * kMax / kStep); i++) {
            values.push_back((1 + std::erf((-kMax + i * kStep) / std::sqrt(2.))) / 2);
        }
        return values;
    }();
    if (z <= -kMax) return 0;
    if (z >= kMax) return 1;
    const double x = (z + kMax) / kStep;
    const size_t i = static_cast<size_t>(x);
    if (i + 1 >= table.size()) return 1;
    return table[i] + (table[i + 1] - table[i]) * (x - i);
}

// Templates: counts / s per 1 keV bin of deposited energy for a flux of 1 gamma / s / cm2. With bands, one
// per band of the primary energy, for a flux of 1 gamma / s / cm2 in the band (the events of the band over
// its fraction of the flux of the formula); without, one
std::vector<std::vector<double>> ReadTemplates(const std::string& fileName,
                                               const std::vector<double>& bands = {}) {
    TRestRun run(fileName);
    const auto metadata = run.GetMetadataOfType<TRestGeant4Metadata>();
    const double exposure = metadata.empty() ? 0 : metadata.front()->GetEquivalentExposureTime() / 1e6;
    std::unique_ptr<TFile> file(TFile::Open(fileName.c_str()));
    auto tree = file ? file->Get<TTree>("TRestGeant4Event") : nullptr;
    if (exposure <= 0 || !tree) {
        std::printf("%s: no exposure (simulated with --set flux=1?) or no events\n", fileName.c_str());
        return {};
    }
    const size_t nBands = bands.empty() ? 1 : bands.size() - 1;
    std::vector<double> weights(nBands, 1 / exposure);
    if (!bands.empty()) {
        const double total = ContinuumIntegral(bands.front(), bands.back());
        for (size_t b = 0; b < nBands; b++) {
            weights[b] /= ContinuumIntegral(bands[b], bands[b + 1]) / total;
        }
    }
    std::vector<std::vector<double>> rates(nBands, std::vector<double>(kTemplateBins, 0));
    double energy = 0;
    std::vector<double>* primaryEnergies = nullptr;
    tree->SetBranchStatus("*", false);
    tree->SetBranchStatus("fSensitiveVolumeEnergy", true);
    tree->SetBranchAddress("fSensitiveVolumeEnergy", &energy);
    if (!bands.empty()) {
        tree->SetBranchStatus("fPrimaryEnergies", true);
        tree->SetBranchAddress("fPrimaryEnergies", &primaryEnergies);
    }
    for (Long64_t i = 0; i < tree->GetEntries(); i++) {
        tree->GetEntry(i);
        const int bin = static_cast<int>(energy);
        if (energy <= 0 || bin >= kTemplateBins) continue;
        size_t band = 0;
        if (!bands.empty()) {
            if (!primaryEnergies || primaryEnergies->empty()) continue;
            const double primary = primaryEnergies->front();
            band = std::upper_bound(bands.begin(), bands.end(), primary) - bands.begin() - 1;
            if (primary < bands.front() || band >= nBands) continue;
        }
        rates[band][bin] += weights[band];
    }
    tree->ResetBranchAddresses();
    delete primaryEnergies;
    std::printf("%s: %lld events, exposure %.4g s\n", fileName.c_str(), tree->GetEntries(), exposure);
    return rates;
}

// The templates folded with the resolution (their cumulative sums), kept while s1 and s2 do not change
struct Folder {
    std::vector<std::vector<double>> templates;
    std::vector<std::vector<double>> folded;
    std::vector<double> edges;  // 0, 1, ... kTemplateBins keV
    double s1 = -1, s2 = -1;

    void Fold(double newS1, double newS2) {
        if (newS1 == s1 && newS2 == s2) return;
        s1 = newS1;
        s2 = newS2;
        folded.resize(templates.size());
        for (size_t k = 0; k < templates.size(); k++) {
            std::vector<double> rate(kTemplateBins, 0);
            for (int j = 0; j < kTemplateBins; j++) {
                const double content = templates[k][j];
                if (content <= 0) continue;
                const double e = j + 0.5;
                const double sigma = std::sqrt(s1 * s1 * e + s2 * s2 * e * e);
                const int first = std::max(0, static_cast<int>(e - 5 * sigma));
                const int last = std::min(kTemplateBins - 1, static_cast<int>(e + 5 * sigma));
                // Fraction of the Gaussian in each 1 keV bin
                double previous = GaussianCDF((first - e) / sigma);
                for (int b = first; b <= last; b++) {
                    const double next = GaussianCDF((b + 1 - e) / sigma);
                    rate[b] += content * (next - previous);
                    previous = next;
                }
            }
            folded[k] = CumulativeSums(rate);
        }
    }
};

}  // namespace

void FitEnvironmentalGammas(const std::string& dataDirectory = "gammas-measurement",
                            const std::string& selectedPositions = "",
                            const std::string& outputFileName =
                                "IAXO/simulations/gammas/EnvironmentalGammasFit.root",
                            double eMin = 300, double eMax = 2800,
                            const std::string& templateK40 = "Run00001_gamma_K40_sphere_NaI.root",
                            const std::string& templateU238 = "Run00001_gamma_U238_sphere_NaI.root",
                            const std::string& templateTh232 = "Run00001_gamma_Th232_sphere_NaI.root",
                            const std::string& templateContinuum = "Run00001_gamma_sphere_NaI.root",
                            const std::string& linesFileName =
                                "IAXO/simulations/gammas/EnvironmentalLines.root") {
    // Not Position2: its peaks are shifted irregularly (577, 935, 1150, 1478, 1773 and 2576 keV for about
    // 600, 940, 1120, 1460, 1764 and 2614 keV; campaigns of different calibrations merged?), no gain and
    // offset correct them
    std::vector<std::string> positions = {"OpenedShielding", "ClosedShielding_Reverse", "NextToShielding",
                                          "Position1",       "Position3",               "Position4",
                                          "High",            "Outside"};
    // Only the positions selected (separated by commas), all without selection
    if (!selectedPositions.empty()) {
        std::vector<std::string> selected;
        for (const auto& position : positions) {
            if (("," + selectedPositions + ",").find("," + position + ",") != std::string::npos) {
                selected.push_back(position);
            }
        }
        positions = selected;
    }
    const auto measuredFile = [&dataDirectory](const std::string& position) {
        return dataDirectory + "/Merged_Background_" + position + "_900V_500Shaping.root";
    };

    // Templates: the lines of each source, the continuum in bands
    Folder folder;
    std::vector<std::string> names = kLineSources;
    for (const auto& fileName : {templateK40, templateU238, templateTh232}) {
        const auto rates = ReadTemplates(fileName);
        if (rates.empty()) return;
        folder.templates.push_back(rates.front());
    }
    const auto bands = ReadTemplates(templateContinuum, kContinuumBands);
    if (bands.empty()) return;
    for (size_t b = 0; b < bands.size(); b++) {
        folder.templates.push_back(bands[b]);
        names.push_back(Form("C%.0f-%.0f", kContinuumBands[b], kContinuumBands[b + 1]));
    }
    const int nTemplates = folder.templates.size();
    const int nLines = kLineSources.size();
    // Parameters: the fluxes of the templates, then s1, s2, g, o
    const int iS1 = nTemplates, iS2 = nTemplates + 1, iG = nTemplates + 2, iO = nTemplates + 3;
    const int nParameters = nTemplates + 4;
    for (int j = 0; j <= kTemplateBins; j++) folder.edges.push_back(j);

    auto intrinsic = ReadMeasured(measuredFile("ClosedShielding"));
    if (intrinsic.rate.empty()) {
        std::printf("No intrinsic background %s\n", measuredFile("ClosedShielding").c_str());
        return;
    }
    // The intrinsic background against the true energy, fixed: its Bi214 (1120 keV) and K40 lines (no Tl208
    // line inside the lead shielding)
    const auto [intrinsicGain, intrinsicOffset] = PeakCalibration(intrinsic, kBi214, kK40);
    for (auto& e : intrinsic.edges) e = intrinsicGain * e + intrinsicOffset;
    std::printf("Intrinsic background (ClosedShielding): g %.4f, o %.1f keV\n", intrinsicGain,
                intrinsicOffset);
    // Lines of the sources (gammas per decay), for the source spectrum
    std::unique_ptr<TFile> linesFile(TFile::Open(linesFileName.c_str()));
    if (!linesFile || linesFile->IsZombie()) {
        std::printf("No lines file %s (EnvironmentalLines.C)\n", linesFileName.c_str());
        return;
    }

    TFile output(outputFileName.c_str(), "RECREATE");
    std::vector<std::string> table, bandTable;
    for (const auto& position : positions) {
        const auto start = std::chrono::steady_clock::now();
        const auto measured = ReadMeasured(measuredFile(position));
        if (measured.rate.empty()) {
            std::printf("%s: no spectrum, skipped\n", position.c_str());
            continue;
        }
        const size_t nChannels = measured.rate.size();
        const auto intrinsicRate = [&intrinsic](double lo, double hi) {
            return Cumulative(intrinsic.cumulative, intrinsic.edges, hi) -
                   Cumulative(intrinsic.cumulative, intrinsic.edges, lo);
        };
        // Expected counts / s of each template (index k) and of the intrinsic background (nTemplates) in
        // each channel i: out[i * (nTemplates + 1) + k]
        const int stride = nTemplates + 1;
        const auto components = [&](const double* p, std::vector<double>& out) {
            folder.Fold(p[iS1], p[iS2]);
            out.assign(nChannels * stride, 0);
            for (size_t i = 0; i < nChannels; i++) {
                const double lo = p[iG] * measured.edges[i] + p[iO];
                const double hi = p[iG] * measured.edges[i + 1] + p[iO];
                for (int k = 0; k < nTemplates; k++) {
                    out[i * stride + k] = p[k] * (Cumulative(folder.folded[k], folder.edges, hi) -
                                                  Cumulative(folder.folded[k], folder.edges, lo));
                }
                out[i * stride + nTemplates] = intrinsicRate(lo, hi);
            }
        };
        std::vector<size_t> fitted;
        for (size_t i = 0; i < nChannels; i++) {
            const double center = (measured.edges[i] + measured.edges[i + 1]) / 2;
            if (center >= eMin && center <= eMax) fitted.push_back(i);
        }
        std::vector<double> expected;
        const auto chi2 = [&](const double* p) {
            components(p, expected);
            double sum = 0;
            for (const size_t i : fitted) {
                double model = 0;
                for (int k = 0; k <= nTemplates; k++) model += expected[i * stride + k];
                // The variance of the intrinsic background: its counts / s over its live time
                const double variance =
                    measured.variance[i] + expected[i * stride + nTemplates] / intrinsic.liveTime;
                sum += std::pow(measured.rate[i] - model, 2) / variance;
            }
            return sum;
        };

        std::unique_ptr<ROOT::Math::Minimizer> minimizer(
            ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
        ROOT::Math::Functor function(chi2, nParameters);
        minimizer->SetFunction(function);
        minimizer->SetMaxFunctionCalls(50000);
        minimizer->SetPrintLevel(0);
        // Strategy 0: fewer gradients (each change of s1 or s2 folds the templates again); the errors from
        // Hesse
        minimizer->SetStrategy(0);
        for (int k = 0; k < nTemplates; k++) {
            minimizer->SetLowerLimitedVariable(k, names[k], k < nLines ? 0.1 : 0.2, 0.01, 0);
        }
        // NaI: FWHM about 7 % at 662 keV, sigma 0.77 sqrt(E) (keV)
        minimizer->SetLimitedVariable(iS1, "s1", 0.77, 0.05, 0.1, 3);
        minimizer->SetLimitedVariable(iS2, "s2", 0.005, 0.001, 0, 0.1);
        // Gain and offset from the K40 and Tl208 lines, refined by the fit (a start at g = 1, o = 0 may
        // match the lines of other sources)
        const auto [gain, offset] = PeakCalibration(measured, kK40, kTl208);
        minimizer->SetLimitedVariable(iG, "g", gain, 0.002, gain - 0.05, gain + 0.05);
        minimizer->SetLimitedVariable(iO, "o", offset, 1, offset - 50, offset + 50);
        minimizer->Minimize();
        minimizer->Hesse();
        const double* p = minimizer->X();
        const double* errors = minimizer->Errors();
        const double chi2Value = chi2(p);
        const int ndf = static_cast<int>(fitted.size()) - nParameters;
        components(p, expected);

        // Sum of the fluxes of the templates [first, last) and its error (covariance of the fit)
        const auto sumFluxes = [&](int first, int last) {
            double sum = 0, variance = 0;
            for (int k = first; k < last; k++) {
                sum += p[k];
                for (int l = first; l < last; l++) variance += minimizer->CovMatrix(k, l);
            }
            return std::make_pair(sum, std::sqrt(std::max(variance, 0.)));
        };

        // Spectra against the corrected energy (keV)
        std::vector<double> energyEdges;
        for (const double e : measured.edges) energyEdges.push_back(p[iG] * e + p[iO]);
        auto directory = output.mkdir(position.c_str());
        directory->cd();
        const auto makeHistogram = [&](const std::string& name, const std::string& title) {
            auto h = new TH1D(name.c_str(), title.c_str(), nChannels, energyEdges.data());
            h->GetXaxis()->SetTitle("Energy (keV)");
            h->GetYaxis()->SetTitle("Counts / s per channel");
            return h;
        };
        auto data = makeHistogram("Measured", (position + ": measured").c_str());
        auto model = makeHistogram("Model", "Model");
        // A histogram per template, the continuum (sum of its bands) and the intrinsic background
        std::vector<TH1D*> parts;
        for (int k = 0; k < nTemplates; k++) parts.push_back(makeHistogram(names[k], names[k]));
        auto continuum = makeHistogram("Continuum", "Continuum");
        auto intrinsicPart = makeHistogram("Intrinsic", "Intrinsic");
        for (size_t i = 0; i < nChannels; i++) {
            data->SetBinContent(i + 1, measured.rate[i]);
            data->SetBinError(i + 1, std::sqrt(measured.variance[i]));
            double sum = 0;
            for (int k = 0; k <= nTemplates; k++) {
                const double value = expected[i * stride + k];
                if (k < nTemplates) parts[k]->SetBinContent(i + 1, value);
                if (k >= nLines && k < nTemplates) continuum->AddBinContent(i + 1, value);
                sum += value;
            }
            intrinsicPart->SetBinContent(i + 1, expected[i * stride + nTemplates]);
            model->SetBinContent(i + 1, sum);
        }

        // Source spectrum: the lines of each source with its flux, each band of the continuum with its flux
        // and the shape of EnvironmentalGammas
        auto source = new TH1D("EnvironmentalGammas", (position + ": gammas of the laboratory").c_str(),
                               10000, 0, 10000);
        source->GetXaxis()->SetTitle("Energy (keV)");
        source->GetYaxis()->SetTitle("counts / s / cm2");
        for (int k = 0; k < nLines; k++) {
            auto lines = linesFile->Get<TH1>(kLineSources[k].c_str());
            if (!lines) continue;
            const double total = lines->Integral();
            for (int b = 1; b <= lines->GetNbinsX(); b++) {
                const double content = lines->GetBinContent(b);
                if (content > 0) source->Fill(lines->GetBinCenter(b), p[k] * content / total);
            }
        }
        for (int k = nLines; k < nTemplates; k++) {
            const double lo = kContinuumBands[k - nLines], hi = kContinuumBands[k - nLines + 1];
            const double integral = ContinuumIntegral(lo, hi);
            for (int b = static_cast<int>(lo) + 1; b <= static_cast<int>(hi); b++) {
                source->AddBinContent(b, p[k] * ContinuumShape(b - 0.5) / integral);
            }
        }
        output.cd();

        TCanvas canvas(("c_" + position).c_str(), position.c_str(), 1000, 800);
        TPad top("top", "", 0, 0.3, 1, 1), bottom("bottom", "", 0, 0, 1, 0.3);
        top.Draw();
        bottom.Draw();
        top.cd();
        top.SetLogy();
        data->SetStats(false);
        data->GetXaxis()->SetRangeUser(eMin - 100, eMax + 200);
        data->SetMarkerStyle(20);
        data->SetMarkerSize(0.4);
        data->Draw("E");
        model->SetLineColor(kRed);
        model->SetLineWidth(2);
        model->Draw("hist same");
        TLegend legend(0.6, 0.6, 0.88, 0.88);
        legend.AddEntry(data, "Measured", "pe");
        legend.AddEntry(model, Form("Model, chi2/ndf %.0f/%d", chi2Value, ndf), "l");
        const std::vector<std::pair<TH1D*, int>> drawn = {{parts[0], kMagenta + 1}, {parts[1], kGreen + 2},
                                                          {parts[2], kBlue},        {continuum, kOrange + 7},
                                                          {intrinsicPart, kGray + 2}};
        for (const auto& [h, color] : drawn) {
            h->SetLineColor(color);
            h->Draw("hist same");
            legend.AddEntry(h, h->GetTitle(), "l");
        }
        // The bands of the continuum, dotted
        for (int k = nLines; k < nTemplates; k++) {
            parts[k]->SetLineColor(kOrange + 7);
            parts[k]->SetLineStyle(3);
            parts[k]->Draw("hist same");
        }
        legend.Draw();
        bottom.cd();
        auto residual = static_cast<TH1D*>(data->Clone("Residual"));
        residual->SetDirectory(nullptr);
        residual->SetTitle("");
        for (size_t i = 0; i < nChannels; i++) {
            const double error = data->GetBinError(i + 1);
            const double difference = measured.rate[i] - model->GetBinContent(i + 1);
            residual->SetBinContent(i + 1, error > 0 ? difference / error : 0);
            residual->SetBinError(i + 1, 1);
        }
        residual->GetYaxis()->SetTitle("(data - model) / error");
        residual->GetYaxis()->SetRangeUser(-10, 10);
        residual->Draw("E");
        canvas.SaveAs((position + ".pdf").c_str());
        delete residual;
        directory->Write();

        const auto [continuumFlux, continuumError] = sumFluxes(nLines, nTemplates);
        const auto [total, totalError] = sumFluxes(0, nTemplates);
        const double fwhm662 =
            2.355 * std::sqrt(p[iS1] * p[iS1] * 662 + p[iS2] * p[iS2] * 662 * 662) / 662 * 100;
        const char* format =
            "%-24s %6.1f %8.0f/%-4d %7.4f %7.4f %7.4f %7.4f +- %-6.4f %7.4f +- %-6.4f %5.1f %6.4f %6.1f";
        table.push_back(Form(format, position.c_str(), measured.liveTime / 3600, chi2Value, ndf, p[0], p[1],
                             p[2], continuumFlux, continuumError, total, totalError, fwhm662, p[iG], p[iO]));
        std::string bandLine = Form("%-24s", position.c_str());
        for (int k = nLines; k < nTemplates; k++) bandLine += Form(" %7.4f +- %-6.4f", p[k], errors[k]);
        bandTable.push_back(bandLine);
        const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
        std::printf("%s: fitted in %.0f s (%u calls), chi2/ndf %.0f/%d\n", position.c_str(), elapsed.count(),
                    minimizer->NCalls(), chi2Value, ndf);
    }
    output.Close();

    std::printf("\nFluxes in gammas / s / cm2 (fit %.0f to %.0f keV); FWHM at 662 keV in %%, gain g, "
                "offset o (keV)\n",
                eMin, eMax);
    std::printf("%-24s %6s %13s %7s %7s %7s %17s %17s %5s %6s %6s\n", "Position", "Live h", "chi2/ndf", "K40",
                "U238", "Th232", "Continuum", "Total", "FWHM", "g", "o");
    for (const auto& line : table) std::printf("%s\n", line.c_str());
    std::printf("\nContinuum: flux in each band of the energy of the incident gammas (gammas / s / cm2)\n");
    std::string header = Form("%-24s", "Position");
    for (int k = nLines; k < nTemplates; k++) header += Form(" %17s", names[k].c_str());
    std::printf("%s\n", header.c_str());
    for (const auto& line : bandTable) std::printf("%s\n", line.c_str());
    std::printf("Written %s\n", outputFileName.c_str());
}
