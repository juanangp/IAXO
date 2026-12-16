// Puts the spectra of HENSA of this folder (the histograms neutron_energy_zenith of the cosmic generator,
// Cosmics.yaml --set generator=cosmic) in the convention of restG4 and of the spectra of CRY: the content of
// each bin is the flux through a horizontal surface, "Counts / s / cm2" (title of the z axis).
// The cosmic generator divides each bin by cos(zenith) (the flux through the disk normal to the direction)
// and takes the sum as the flux of the exposure. The legacy files of HENSA have instead the omnidirectional
// flux of the HENSA unfolding (cm-2 h-1 divided by 3600; counts / s / cm2 of the cross section of a sphere,
// HENSA measures no angle) with an assumed zenith law, so read as they are their exposure is too short (1.5
// times with sincos2, 1.6 with cryangle) and their zenith law too inclined. Converted, the generator gets
// back the omnidirectional flux and the zenith law of the file:
//   sincos2: the omnidirectional law sin(theta) cos^2(theta): each bin times the cos of its zenith;
//   cryangle: the zenith of the neutrons of CRY through a horizontal surface (neutron_zenith of the legacy
//     cry/cosmics.root): scaled so that the sum of the bins over cos(zenith) is the omnidirectional flux.
// neutron_energy and neutron_zenith (not used by restG4) become the projections of the converted histogram.
// A converted histogram has "horizontal surface" in its title and is not changed again; the files are
// updated in place:
//   restRoot -l -b -q -e '.x IAXO/simulations/cosmics/SetFluxUnits.C'   (from the parent of the repository)

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TMath.h>
#include <TRestTools.h>

#include <cmath>
#include <iostream>
#include <string>

namespace {
const char* kConverted = "horizontal surface";

// The sum of the bins over the cos of their zenith (the flux of the cosmic generator)
double GeneratorFlux(const TH2& histogram) {
    double flux = 0;
    for (int j = 1; j <= histogram.GetNbinsY(); j++) {
        const double zenith = histogram.GetYaxis()->GetBinCenter(j) * TMath::DegToRad();
        const double cosZenith = std::abs(std::cos(zenith));
        if (cosZenith <= 1e-6) continue;
        for (int i = 1; i <= histogram.GetNbinsX(); i++) flux += histogram.GetBinContent(i, j) / cosZenith;
    }
    return flux;
}
}  // namespace

void SetFluxUnits(const std::string& pattern = "IAXO/simulations/cosmics/hensa_*.root") {
    for (const auto& fileName : TRestTools::GetFilesMatchingPattern(pattern)) {
        const bool sinCos2 = fileName.find("_sincos2") != std::string::npos;
        const bool cryAngle = fileName.find("_cryangle") != std::string::npos;
        if (!sinCos2 && !cryAngle) {
            std::cout << fileName << ": zenith law unknown (no _sincos2 or _cryangle)" << std::endl;
            continue;
        }
        TFile file(fileName.c_str(), "UPDATE");
        if (file.IsZombie()) {
            std::cout << fileName << ": cannot be opened" << std::endl;
            continue;
        }
        auto* histogram = file.Get<TH2>("neutron_energy_zenith");
        if (!histogram) {
            std::cout << fileName << ": no neutron_energy_zenith" << std::endl;
            continue;
        }
        if (std::string(histogram->GetTitle()).find(kConverted) != std::string::npos) {
            std::cout << fileName << ": already converted" << std::endl;
            continue;
        }

        // The omnidirectional flux of the file (its sum)
        const double omnidirectional = histogram->Integral();
        const double before = GeneratorFlux(*histogram);
        const double scale = before > 0 ? omnidirectional / before : 0;
        for (int j = 1; j <= histogram->GetNbinsY(); j++) {
            const double zenith = histogram->GetYaxis()->GetBinCenter(j) * TMath::DegToRad();
            const double factor = sinCos2 ? std::abs(std::cos(zenith)) : scale;
            for (int i = 1; i <= histogram->GetNbinsX(); i++) {
                histogram->SetBinContent(i, j, histogram->GetBinContent(i, j) * factor);
            }
        }
        histogram->SetTitle(Form("Neutron flux through a %s (omnidirectional %.4g counts / s / cm2, %s)",
                                 kConverted, omnidirectional,
                                 sinCos2 ? "sin cos^2 zenith" : "zenith of CRY"));
        histogram->GetZaxis()->SetTitle("Counts / s / cm2");
        histogram->Write("neutron_energy_zenith", TObject::kOverwrite);

        auto* energy = histogram->ProjectionX("neutron_energy");
        energy->SetTitle(histogram->GetTitle());
        energy->Write("neutron_energy", TObject::kOverwrite);
        auto* zenith = histogram->ProjectionY("neutron_zenith");
        zenith->SetTitle(histogram->GetTitle());
        zenith->Write("neutron_zenith", TObject::kOverwrite);

        std::cout << fileName << ": omnidirectional " << omnidirectional << ", generator flux " << before
                  << " -> " << GeneratorFlux(*histogram) << ", through a horizontal surface "
                  << histogram->Integral() << " counts / s / cm2" << std::endl;
        file.Close();
    }
}
