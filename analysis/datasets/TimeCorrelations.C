// Time correlations of the background (are the candidates close in time to other events?): for each
// background (Dataset_Background<B>_Combined_Calibrated.root, all its events), the consecutive events closer
// than 1, 10 and 100 ms against those expected at random (the rate of the background), then the candidates
// (Dataset_Background<B>_Combined_LogOddsSelected.root with the veto cut, r < 2 cm, 1-10 keV) with the time
// to the previous and to the next event and their energies. Correlated events (noise bursts, sparks, the
// products of a muon missing the vetoes) would be much closer in time than the random ones. Launched in the
// folder of the datasets (<output dir>/datasets of ../DataChain.sh), e.g.:
//   restRoot -l -b -q -e '.x <IAXO>/analysis/datasets/TimeCorrelations.C+("318 334 339+342 346")'

#include <ROOT/RDataFrame.hxx>
#include <TRestDataSet.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

void TimeCorrelations(const std::string& backgrounds = "318 334 339+342 346") {
    const char* time = "double(timeSeconds) + 1e-9 * double(timeNanoSecs)";
    const char* candidate =
        "vetoCoincidentTrigger == 0 && vetoLargeTrigger == 0 && calib_Energy > 1 && calib_Energy < 10 && "
        "trackAnalysis_MaxTrack_XZ_MeanX * trackAnalysis_MaxTrack_XZ_MeanX + "
        "trackAnalysis_MaxTrack_YZ_MeanY * trackAnalysis_MaxTrack_YZ_MeanY < 400";
    std::istringstream list(backgrounds);
    for (std::string b; list >> b;) {
        const std::string base = "Dataset_Background" + b + "_Combined_";
        // All the events of the background in time order, with their energies
        TRestDataSet all(base + "Calibrated.root");
        auto frame = all.GetDataFrame().Define("t", time).Define("E", "double(calib_Energy)");
        auto times = frame.Take<double>("t");
        auto energies = frame.Take<double>("E");
        const size_t n = times->size();
        std::vector<size_t> order(n);
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(),
                         [&](size_t i, size_t j) { return (*times)[i] < (*times)[j]; });
        std::vector<double> t(n), e(n);
        for (size_t k = 0; k < n; k++) {
            t[k] = (*times)[order[k]];
            e[k] = (*energies)[order[k]];
        }

        // The rate: the delays below 1000 s (the gaps between runs and files left out)
        double live = 0;
        size_t counted = 0;
        for (size_t k = 1; k < n; k++) {
            if (t[k] - t[k - 1] < 1000) {
                live += t[k] - t[k - 1];
                counted++;
            }
        }
        const double rate = live > 0 ? counted / live : 0;
        std::printf("\nBackground %s: %zu events, %.1f h, rate %.4f Hz\n", b.c_str(), n, live / 3600, rate);
        std::printf("  delay to the previous event   observed   expected at random\n");
        for (double limit : {1e-3, 1e-2, 1e-1}) {
            size_t close = 0;
            for (size_t k = 1; k < n; k++) close += t[k] - t[k - 1] < limit;
            std::printf("  < %4.0f ms %27zu %20.1f\n", limit * 1e3, close,
                        n > 0 ? (n - 1) * (1 - std::exp(-rate * limit)) : 0.);
        }

        // The candidates and their neighbours in time
        TRestDataSet selected(base + "LogOddsSelected.root");
        auto candidates =
            selected.GetDataFrame().Filter(candidate).Define("t", time).Define("E", "double(calib_Energy)");
        auto ct = candidates.Take<double>("t");
        auto ce = candidates.Take<double>("E");
        std::printf("  %zu candidates (log odds, veto cut, r < 2 cm, 1-10 keV); delays in s, energies in "
                    "keV\n",
                    ct->size());
        std::printf("  %8s %12s %8s %12s %8s\n", "E", "to previous", "E prev", "to next", "E next");
        for (size_t c = 0; c < ct->size(); c++) {
            const size_t k = std::lower_bound(t.begin(), t.end(), (*ct)[c]) - t.begin();
            const bool previous = k > 0 && k < n, next = k + 1 < n;
            const double before = previous ? t[k] - t[k - 1] : NAN, after = next ? t[k + 1] - t[k] : NAN;
            const bool close = (previous && before < 0.1) || (next && after < 0.1);
            std::printf("  %8.2f %12.4f %8.2f %12.4f %8.2f%s\n", (*ce)[c], before, previous ? e[k - 1] : NAN,
                        after, next ? e[k + 1] : NAN, close ? "  <-- < 100 ms" : "");
        }
    }
}
