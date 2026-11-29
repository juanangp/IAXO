// Sets the units of the spectra of HENSA of this folder (the histograms neutron_energy_zenith of the cosmic
// generator, Cosmics.yaml --set generator=cosmic): the title of their z axis, "Counts / s / cm2" (the
// omnidirectional flux of each bin, the HENSA unfolding in cm-2 h-1 divided by 3600 in the legacy
// iaxo-simulations; the zenith law is assumed, HENSA measures no angle), where it is empty.
// restG4 reads the units of the content from that title (a content per energy, e.g. "Counts / keV / s /
// cm2", is weighted by the width of each bin) and computes the flux and the exposure of the simulation only
// with them; the legacy files have no title:
//   restRoot -l -b -q -e '.x IAXO/simulations/cosmics/SetFluxUnits.C'   (from the parent of the repository)
// The histograms with a title are not changed; the files are updated in place.

#include <TFile.h>
#include <TH2.h>
#include <TKey.h>
#include <TRestTools.h>

#include <iostream>
#include <string>
#include <vector>

void SetFluxUnits(const std::string& pattern = "IAXO/simulations/cosmics/hensa_*.root") {
    for (const auto& fileName : TRestTools::GetFilesMatchingPattern(pattern)) {
        TFile file(fileName.c_str(), "UPDATE");
        if (file.IsZombie()) {
            std::cout << fileName << ": cannot be opened" << std::endl;
            continue;
        }
        std::vector<std::string> names;
        for (auto* object : *file.GetListOfKeys()) {
            const std::string name = static_cast<TKey*>(object)->GetName();
            if (name.size() > 14 && name.substr(name.size() - 14) == "_energy_zenith") names.push_back(name);
        }
        for (const auto& name : names) {
            auto* histogram = file.Get<TH2>(name.c_str());
            if (!histogram || std::string(histogram->GetZaxis()->GetTitle()) != "") continue;
            histogram->GetZaxis()->SetTitle("Counts / s / cm2");
            histogram->Write(name.c_str(), TObject::kOverwrite);
            std::cout << fileName << ": " << name << " -> Counts / s / cm2" << std::endl;
        }
        file.Close();
    }
}
