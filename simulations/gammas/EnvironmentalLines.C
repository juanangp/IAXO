// The gamma lines of the natural radioactivity of the laboratory (K40 and the chains of U238 and Th232 in
// secular equilibrium), the sources of the templates of the NaI (../NaI.yaml --set spectrum=K40, U238 or
// Th232) fitted to its measured spectra by FitEnvironmentalGammas.C. Written to EnvironmentalLines.root:
// a TH1D per source, bins of 1 keV from 0 to 3 MeV, the content of a line the gammas per decay of the
// parent (K40, U238 or Th232), the lines above 180 keV with an intensity of about 1 % or more (ENSDF,
// rounded; Tl208 with the 35.94 % of the branch of Bi212). One gamma per event: the sources are far from
// the crystal, there is no coincidence summing.
// Launched from the folder of IAXO:
//   restRoot -l -b -q -e '.x IAXO/simulations/gammas/EnvironmentalLines.C'

#include <TFile.h>
#include <TH1D.h>

#include <cstdio>
#include <string>
#include <utility>
#include <vector>

void EnvironmentalLines(
    const std::string& outputFileName = "IAXO/simulations/gammas/EnvironmentalLines.root") {
    // (energy in keV, gammas per decay of the parent in %)
    const std::vector<std::pair<std::string, std::vector<std::pair<double, double>>>> sources = {
        {"K40", {{1460.82, 10.66}}},
        {"U238",
         {// Ra226
          {186.21, 3.64},
          // Pb214
          {241.997, 7.27},
          {295.224, 18.42},
          {351.932, 35.60},
          // Bi214
          {609.312, 45.49},
          {665.453, 1.53},
          {768.356, 4.89},
          {806.174, 1.26},
          {934.061, 3.10},
          {1120.287, 14.91},
          {1155.19, 1.63},
          {1238.111, 5.83},
          {1280.96, 1.43},
          {1377.669, 3.99},
          {1401.50, 1.33},
          {1407.98, 2.39},
          {1509.228, 2.13},
          {1729.595, 2.84},
          {1764.494, 15.31},
          {1847.420, 2.03},
          {2118.55, 1.16},
          {2204.21, 4.91},
          {2447.86, 1.55}}},
        {"Th232",
         {// Ac228
          {209.253, 3.89},
          {270.245, 3.46},
          {328.000, 2.95},
          {338.320, 11.27},
          {409.462, 1.92},
          {463.004, 4.40},
          {794.947, 4.25},
          {835.710, 1.61},
          {911.204, 25.8},
          {964.766, 4.99},
          {968.971, 15.8},
          {1588.19, 3.22},
          {1630.627, 1.51},
          // Ra224
          {240.986, 4.10},
          // Pb212
          {238.632, 43.6},
          {300.087, 3.18},
          // Bi212
          {727.330, 6.67},
          {785.37, 1.10},
          {1620.50, 1.47},
          // Tl208 (35.94 % of the decays of Bi212)
          {277.371, 2.37},
          {510.77, 8.12},
          {583.187, 30.5},
          {860.557, 4.49},
          {2614.511, 35.85}}}};

    TFile file(outputFileName.c_str(), "RECREATE");
    for (const auto& [name, lines] : sources) {
        TH1D histogram(name.c_str(), (name + " gamma lines").c_str(), 3000, 0, 3000);
        histogram.GetXaxis()->SetTitle("Energy (keV)");
        // No unit of a flux: the histogram is sampled per bin (restG4)
        histogram.GetYaxis()->SetTitle("Gammas per decay of the parent");
        for (const auto& [energy, intensity] : lines) histogram.Fill(energy, intensity / 100);
        histogram.Write();
        std::printf("%-6s %2zu lines, %.3f gammas per decay\n", name.c_str(), lines.size(),
                    histogram.Integral());
    }
    file.Close();
    std::printf("Written %s\n", outputFileName.c_str());
}
