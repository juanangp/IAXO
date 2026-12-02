// Check of the log odds (LogOdds.yaml) against the background it leaves: for each observable of the log
// odds, the quantiles 0.5 %, 50 % and 99.5 % of its value in the calibration (r < 1 cm, 4-8 keV: the range
// holding 99 % of the X-rays, a candidate for its `range` in LogOdds.yaml, out of which an entry gets 1000),
// the fraction of the background left by the log odds selection (r < 1 cm, 1-7 keV) out of that range, and
// the mean log odds of the observable in the calibration and in that background (an observable whose mean is
// not higher in the background does not reject it). Launched in the folder of the datasets
// (<output dir>/datasets of ../DataChain.sh), e.g.:
//   restRoot -l -b -q -e '.x <IAXO>/analysis/datasets/LogOddsCheck.C+(
//       "Dataset_Calibration344_Combined_LogOdds.root",
//       "Dataset_Background346_Combined_LogOddsSelected.root")'

#include <ROOT/RDataFrame.hxx>
#include <TRestDataSet.h>

#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

void LogOddsCheck(const std::string& calibrationFile, const std::string& backgroundFile) {
    const std::string fiducial =
        "trackAnalysis_MaxTrack_XZ_MeanX * trackAnalysis_MaxTrack_XZ_MeanX + "
        "trackAnalysis_MaxTrack_YZ_MeanY * trackAnalysis_MaxTrack_YZ_MeanY < 100";
    TRestDataSet calibrationDataSet(calibrationFile);
    TRestDataSet backgroundDataSet(backgroundFile);
    auto calibration =
        calibrationDataSet.GetDataFrame().Filter(fiducial).Filter("calib_Energy > 4 && calib_Energy < 8");
    auto background =
        backgroundDataSet.GetDataFrame().Filter(fiducial).Filter("calib_Energy > 1 && calib_Energy < 7");
    std::printf("Calibration (r < 1 cm, 4-8 keV): %llu entries; background left (r < 1 cm, 1-7 keV): %llu\n",
                *calibration.Count(), *background.Count());
    std::printf("%-36s %10s %10s %10s %9s %9s %9s\n", "Observable", "0.5 %", "50 %", "99.5 %", "Bkg out",
                "LO cal", "LO bkg");
    const std::string prefix = "logOdds_";
    for (const auto& column : calibration.GetColumnNames()) {
        if (column.rfind(prefix, 0) != 0) continue;
        const std::string observable = column.substr(prefix.size());
        const bool total = observable == "total";
        double low = 0, median = 0, high = 0, out = 0;
        if (!total) {
            auto values = *calibration.Define("value", "double(" + observable + ")").Take<double>("value");
            std::sort(values.begin(), values.end());
            if (values.empty()) continue;
            auto quantile = [&](double q) { return values[static_cast<size_t>(q * (values.size() - 1))]; };
            low = quantile(0.005);
            median = quantile(0.5);
            high = quantile(0.995);
            const std::string value = "double(" + observable + ")";
            const std::string inside =
                value + " >= " + std::to_string(low) + " && " + value + " <= " + std::to_string(high);
            const double all = *background.Count();
            out = all > 0 ? 1 - *background.Filter(inside).Count() / all : 0;
        }
        const double meanCalibration = *calibration.Mean(column);
        const double meanBackground = *background.Mean(column);
        if (total) {
            std::printf("%-36s %10s %10s %10s %9s %9.2f %9.2f\n", observable.c_str(), "", "", "", "",
                        meanCalibration, meanBackground);
        } else {
            std::printf("%-36s %10.4f %10.4f %10.4f %8.1f%% %9.2f %9.2f\n", observable.c_str(), low, median,
                        high, 100 * out, meanCalibration, meanBackground);
        }
    }
}
