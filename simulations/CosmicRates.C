// Rate of the events stored by restG4 simulations of cosmic rays (Cosmics.yaml: the events with energy in
// the sensitive volumes), per second of the exposure of each simulation, the real time it represents
// (TRestGeant4Metadata::GetEquivalentExposureTime: for the cosmic generator, the events over the flux of
// its source and the surface of its disk; for the cry generator, the exposure simulated by CRY), and the
// events stored per hour of computing (TRestGeant4Metadata::GetComputingTime; for files written before it
// was stored, the run of restG4, from the first to the last event generated). E.g. the muons of CRY and the
// neutrons of HENSA, with sensitive=gas:
//   restG4 IAXO/simulations/Cosmics.yaml --set cryParticles=muons -e 1000
//   restG4 IAXO/simulations/Cosmics.yaml --set generator=cosmic -e 1000
//   restRoot -l -b -q -e '.x IAXO/simulations/CosmicRates.C("Run00001_*_IAXO.root")'

#include <TRestGeant4Metadata.h>
#include <TRestRun.h>
#include <TRestTools.h>

#include <cmath>
#include <cstdio>
#include <string>

void CosmicRates(const std::string& pattern = "Run*_IAXO.root") {
    std::printf("%-45s %9s %12s %20s %12s\n", "File", "Events", "Time (s)", "Rate (events/s)",
                "Events/hour");
    for (const auto& fileName : TRestTools::GetFilesMatchingPattern(pattern)) {
        TRestRun run(fileName);
        const auto metadata = run.GetMetadataOfType<TRestGeant4Metadata>();
        if (metadata.empty()) {
            std::printf("%-45s no TRestGeant4Metadata\n", fileName.c_str());
            continue;
        }
        const double events = run.GetEntries();
        const double seconds = metadata.front()->GetEquivalentExposureTime() / 1e6;
        double wall = metadata.front()->GetComputingTime();
        if (wall <= 0) wall = run.GetEndTime() - run.GetStartTime();
        if (seconds <= 0) {
            std::printf("%-45s %9.0f  no simulated time (not cosmic nor cry)\n", fileName.c_str(), events);
            continue;
        }
        std::printf("%-45s %9.0f %12.4g %11.4g +- %-7.2g %12.4g\n", fileName.c_str(), events, seconds,
                    events / seconds, std::sqrt(events) / seconds, wall > 0 ? events / wall * 3600 : 0.);
    }
}
