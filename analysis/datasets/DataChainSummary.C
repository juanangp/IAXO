// Summary of the datasets of the data of IAXO-D1 by campaigns (../DataChain.sh): for each campaign
// (Dataset_Calibration<N>-Vetoes_Calibrated.root and its background, <N> the first calibration run), the
// calibration (55Fe peak of the main track in ADC and in keV, resolution, the gain of each file of the
// calibration in time) and the background after each BDT (Selection.yaml): that of the Micromegas and the
// vetoes (TMVA.yaml, datasets <sample>-Vetoes) and that of the Micromegas alone (TMVA.yaml vetoes=false,
// datasets <sample>-Vetoes-MMBDT, as for the simulations), without and with the simple veto cut (no veto peak
// at the trigger, cuts.yaml:vetoes), in the fiducial regions r < 1 cm and r < 2 cm and in the energy windows
// 1-7 keV and 1-10 keV: tables and DataChainSummary.pdf, with
//   1. the calibrated spectra of the calibrations (r < 1 cm, normalized), one per campaign;
//   2. the 55Fe peak in ADC of each file of the calibrations against time (the gain);
//   3. for each BDT, the background spectra after it in each fiducial region, without and with the veto cut
//      (rate, all the campaigns and their sum);
//   4. the rate of each campaign in each energy window and fiducial region: the BDT with the vetoes, and the
//      BDT of the Micromegas with the veto cut.
// Launched in the folder of the datasets (<output dir>/datasets of DataChain.sh):
//   restRoot -l -b -q -e '.x <IAXO>/analysis/datasets/DataChainSummary.C+'
//   restRoot -l -b -q -e '.x <IAXO>/analysis/datasets/DataChainSummary.C+("/scratch/iaxo-d1/datasets")'
// The fiducial region is the position of the main track (its mean in the XZ and YZ projections, the centre of
// the readout at 0), as cuts.yaml:fiducial; the calibration peak in 4-8 keV; the rates over the area of the
// fiducial region (pi r^2) and the time of the runs (sum of their lengths). A BDT whose datasets are missing
// is left out.

#include <ROOT/RDataFrame.hxx>
#include <TAxis.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1D.h>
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
#include <memory>
#include <string>
#include <tuple>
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
const char* kRadius2 =
    "trackAnalysis_MaxTrack_XZ_MeanX * trackAnalysis_MaxTrack_XZ_MeanX + "
    "trackAnalysis_MaxTrack_YZ_MeanY * trackAnalysis_MaxTrack_YZ_MeanY";
const char* kPeak = "calib_Energy > 4 && calib_Energy < 8";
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

struct Campaign {
    std::string name;
    double calibrationHours = 0, backgroundHours = 0;
    long long calibrationEntries = 0;
    double peakADC = 0, peakEnergy = 0, fwhm = 0;
    double bdtCut[2] = {NAN, NAN};  // [BDT]
    bool selected[2] = {false, false};
    Counts counts[2][2][2][2];               // [BDT][radius][window][veto cut]
    std::unique_ptr<TH1D> spectra[2][2][2];  // [BDT][radius][veto cut], rate per keV and cm2
    std::unique_ptr<TH1D> calibrationSpectrum;
};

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
    const int nBins = static_cast<int>(14 / kBinWidth);

    for (size_t c = 0; c < names.size(); c++) {
        Campaign campaign;
        campaign.name = names[c];
        const std::string base = directory + "/Dataset_";
        const std::string calibrationFile = base + "Calibration" + campaign.name + "-Vetoes_Calibrated.root";
        const std::string backgroundFile = base + "Background" + campaign.name + "-Vetoes_Calibrated.root";

        // Calibration: the peak in ADC and in keV in the fiducial region r < 1 cm, the gain of each file
        auto gain = std::make_unique<TGraphErrors>();
        {
            TRestDataSet calibration(calibrationFile);
            campaign.calibrationHours = calibration.GetTotalTime() / 3600;
            auto fiducial = calibration.GetDataFrame().Filter(Fiducial(kRadii[0]));
            auto entries = calibration.GetDataFrame().Count();
            auto raw = fiducial.Histo1D({"raw", "", 400, 0, 20000}, "trackAnalysis_MaxTrackEnergy");
            auto energy = fiducial.Histo1D({"energy", "", 280, 0, 14}, "calib_Energy");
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
            for (size_t i = 0; i < runs.size(); i++) {
                if (perRun[i]->GetEntries() < 100) continue;
                const auto [peak, width] = FitPeak(*perRun[i], 0, 20000);
                const double time = (runs[i].run->GetStartTime() + runs[i].run->GetEndTime()) / 2;
                const int n = gain->GetN();
                gain->SetPoint(n, time, peak);
                gain->SetPointError(n, 0, width / std::sqrt(perRun[i]->GetEntries()));
            }
        }
        gains.push_back(std::move(gain));
        // The time of the background (of the runs, the same in the selected datasets)
        double seconds = 0;
        if (Exists(backgroundFile)) seconds = TRestDataSet(backgroundFile).GetTotalTime();
        campaign.backgroundHours = seconds / 3600;

        // Each BDT: its cut, and the background after it, counts in each region and window, without and with
        // the veto cut, and the spectra of each region
        for (size_t b = 0; b < kBDTs.size(); b++) {
            const std::string tmvaFile = base + "Calibration" + campaign.name + kBDTs[b].first + "_TMVA.root";
            const std::string selectedFile =
                base + "Background" + campaign.name + kBDTs[b].first + "_Selected.root";
            if (Exists(tmvaFile)) campaign.bdtCut[b] = BDTCut(tmvaFile);
            if (!Exists(selectedFile)) continue;
            campaign.selected[b] = true;
            TRestDataSet selected(selectedFile);
            auto frame = selected.GetDataFrame();
            ROOT::RDF::RResultPtr<ULong64_t> counts[2][2][2];
            ROOT::RDF::RResultPtr<TH1D> spectra[2][2];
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
    std::printf("\nCalibrations of %s (r < 1 cm); BDT cuts at 80 %% of the calibration\n", directory.c_str());
    std::printf("%-9s %7s %8s %8s %7s %6s %12s %12s %7s\n", "Campaign", "Cal h", "Cal ev", "Peak ADC",
                "E keV", "FWHM%", "Cut BDT MM+V", "Cut BDT MM", "Bkg h");
    for (const auto& c : campaigns) {
        std::printf("%-9s %7.1f %8lld %8.0f %7.2f %6.1f %12.3f %12.3f %7.1f\n", c.name.c_str(),
                    c.calibrationHours, c.calibrationEntries, c.peakADC, c.peakEnergy, c.fwhm, c.bdtCut[0],
                    c.bdtCut[1], c.backgroundHours);
    }

    // Background: a table per fiducial region and energy window, a column per selection (counts and rate)
    std::printf("\nBackground selections (each BDT trained per campaign, cut at 80 %% of its calibration):\n"
                "  BDT MM+V            BDT of the observables of the Micromegas and of the vetoes\n"
                "  BDT MM              BDT of the observables of the Micromegas only\n"
                "  ..., veto cut       and no veto peak at the trigger (vetoPeaksTrigger == 0)\n"
                "Each cell: counts and rate (c/keV/cm2/s); - the selection is missing (no Dataset_Background"
                "<N><suffix>_Selected.root)\n");
    for (size_t r = 0; r < kRadii.size(); r++) {
        for (size_t w = 0; w < kWindows.size(); w++) {
            const double area = AreaCm2(kRadii[r]);
            const double width = kWindows[w].second - kWindows[w].first;
            std::printf("\nBackground in r < %.0f cm (%.2f cm2), %.0f-%.0f keV\n", kRadii[r] / 10, area,
                        kWindows[w].first, kWindows[w].second);
            std::printf("%-9s %7s", "Campaign", "Bkg h");
            for (size_t b = 0; b < kBDTs.size(); b++) {
                for (int v = 0; v < 2; v++) std::printf(" %19s", SelectionName(b, v).c_str());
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
                            std::printf(" %19s", "-");
                            continue;
                        }
                        const auto& k = c.counts[b][r][w][v];
                        std::printf(" %19s", Form("%.0f  %8.2e", k.counts, k.rate));
                        totals[b][v] += k.counts;
                    }
                }
                std::printf("\n");
            }
            // All the campaigns with each selection, and the 68 % Poisson interval of the rate
            std::printf("%-9s %7.1f", "All", hours);
            for (size_t b = 0; b < kBDTs.size(); b++) {
                for (int v = 0; v < 2; v++) {
                    const auto t = MakeCounts(totals[b][v], seconds[b], area, width);
                    std::printf(" %19s", seconds[b] > 0 ? Form("%.0f  %8.2e", t.counts, t.rate) : "-");
                }
            }
            std::printf("\n%-17s", "  68 % interval");
            for (size_t b = 0; b < kBDTs.size(); b++) {
                for (int v = 0; v < 2; v++) {
                    const auto t = MakeCounts(totals[b][v], seconds[b], area, width);
                    std::printf(" %19s", seconds[b] > 0 ? Form("%.2e-%.2e", t.low, t.high) : "-");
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

    // 2. Gain of each file of the calibrations
    canvas.Clear();
    auto all = std::make_unique<TGraphErrors>();
    for (const auto& g : gains) {
        for (int i = 0; i < g->GetN(); i++) all->SetPoint(all->GetN(), g->GetPointX(i), g->GetPointY(i));
    }
    if (all->GetN() > 0) {
        all->SetTitle("55Fe peak of each calibration file;Date;Peak (ADC)");
        all->SetMarkerStyle(1);
        all->Draw("AP");
        all->GetXaxis()->SetTimeDisplay(1);
        all->GetXaxis()->SetTimeFormat("#splitline{%d/%m}{%H:%M}%F1970-01-01 00:00:00");
        all->GetXaxis()->SetLabelOffset(0.02);
        auto gainLegend = std::make_unique<TLegend>(0.12, 0.7, 0.3, 0.88);
        for (size_t c = 0; c < campaigns.size(); c++) {
            if (gains[c]->GetN() == 0) continue;
            gains[c]->SetMarkerStyle(20);
            gains[c]->SetMarkerColor(kColors[c % kColors.size()]);
            gains[c]->SetLineColor(kColors[c % kColors.size()]);
            gains[c]->Draw("P same");
            gainLegend->AddEntry(gains[c].get(), campaigns[c].name.c_str(), "p");
        }
        gainLegend->SetTextSize(0.03);
        gainLegend->Draw();
        keep.push_back(std::move(gainLegend));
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
    // (BDT, veto cut, color)
    const std::vector<std::tuple<int, int, int>> series = {{0, 0, kBlue + 1}, {1, 1, kRed + 1}};
    for (size_t w = 0; w < kWindows.size(); w++) {
        canvas.cd(w + 1);
        gPad->SetLogy();
        double minimum = 1e9, maximum = 0;
        auto legend = std::make_unique<TLegend>(0.45, 0.75, 0.88, 0.88);
        const size_t firstGraph = graphs.size();
        int index = 0;
        for (size_t r = 0; r < kRadii.size(); r++) {
            for (const auto& [b, v, color] : series) {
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

    canvas.Print((outputFileName + "]").c_str());
    std::printf("Written %s\n", outputFileName.c_str());
}
