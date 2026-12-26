# Simulations

Four restG4 configurations, one per kind of source, with parameters (`--set name=value`) instead of a file
per case. The comments at the top of each file list their values. `-e` is the number of events stored
(with energy in the sensitive volumes), `-n` the number of events simulated. The outputs are written in
the launch directory, e.g. the parent of the repository:

```bash
restG4 IAXO/simulations/Contamination.yaml --set isotope=K40 --set volume=detectorPipeVolume -n 5e7 -t 64 \
    2>&1 | tee sim.log                                       # Run00001_K40_detectorPipeVolume_IAXO.root
```

With `-e` the simulation runs until that number of events is stored: for a source far from the gas (e.g.
the K40 of the pipe, ~2e-5 of its decays reach the gas) it takes ~1e9 decays; `-n` bounds it.

For many jobs (e.g. every isotope in every volume of the background model) in HTCondor or Slurm,
`restSubmit` of rest-for-physics-toolkit.

## Legacy simulations

| Legacy simulation (montecarlo/background) | Command (`restG4 IAXO/simulations/...`) |
|---|---|
| `contamination/copper` (`REST_ISOTOPE`, `REST_VOLUME`) | `Contamination.yaml --set isotope=U238 --set volume=chamberBodyVolume` (volumes: `chamberBackplateVolume`, `chamberBodyVolume`, `copperReadoutVolume`, `cathodeCopperDiskFinal`, `detectorPipeVolume`, `copperBoxVolume`) |
| `contamination/kapton`, `mylar`, `teflon` | `Contamination.yaml --set volume=kaptonReadoutVolume` (`cathodeWindowMylarVolume`, `chamberTeflonWallVolume`, `cathodeTeflonDiskVolume`) |
| `contamination/electronics` | `Contamination.yaml --set volume=electronicsCard1Volume` (cards 1 to 4; the detailed electronics of the legacy file is not in the geometry) |
| `contamination/gas` | `Contamination.yaml --set isotope=Ar39 --set volume=gasVolume --set chamberAssembly=ChamberGasNotSplit` |
| `contamination/shielding/Pb210` | `Contamination.yaml --set isotope=Pb210 --set volume=shieldingVolumeLayer1 --set shieldingAssembly=ShieldingLayers` |
| `contamination/shielding/U238_neutrons` | `Contamination.yaml --set isotope=fissionNeutronsU238 --set volume=shieldingVolume --set pipeAssembly=DetectorPipeClosed --set vetoAssembly=VetoSystem` |
| `radon/gas_simulation` | `Contamination.yaml --set isotope=Rn222 --set fullChain=false --set volume=gasVolume --set chamberAssembly=ChamberGasNotSplit` |
| `radon/cathode_Po218_simulation` | `Contamination.yaml --set isotope=Po218 --set stopIsotope=Pb210 --set volume=cathodeWindowAluminiumVolume --set chamberAssembly=ChamberGasNotSplit` |
| `radon/cathode_Pb210_simulation` | `Contamination.yaml --set isotope=Pb210 --set volume=cathodeWindowAluminiumVolume --set chamberAssembly=ChamberGasNotSplit` |
| `radon/vessel_Pb210_simulation` | `Contamination.yaml --set isotope=Pb210 --set volume=chamberWallSurface --set chamberAssembly=ChamberGasNotSplit` |
| `cosmics/cry/<particles>` | `Cosmics.yaml` (the showers of CRY, all their particles), `--set cryParticles=muons` for one kind (`neutrons`, `protons`, `gammas`, `electrons`, `pions`, `kaons`) |
| `cosmics/cry/muons/simulation_no_tpc` | `Cosmics.yaml --set cryParticles=muons --set sensitive=vetoes` |
| `cosmics/hensa/neutrons/simulation_<place>_<range>` | `Cosmics.yaml --set generator=cosmic --set spectrum=hensa_cosmics_<place>_<range>_sincos2` |
| `cosmics/hensa/neutrons/simulation_cryangle_<place>_<range>` | `Cosmics.yaml --set generator=cosmic --set spectrum=hensa_cosmics_<place>_<range>_cryangle` |
| `environmental/sphere/gammas`, `neutrons` | `Environmental.yaml --set particle=gamma` (`neutron`); `_vetoes`: `--set sensitive=all` |
| `environmental/sphere/scintillator/simulation_sphere`, `_sphere_neutrons` | `NaI.yaml` (`--set particle=neutron`) |
| `environmental/sphere/scintillator/simulation_direct_frontal`, `_lateral` | `NaI.yaml --set source=frontal --set naiAssembly=NaI` (`lateral`) |
| `environmental/sphere/electrons` | `Environmental.yaml --set particle=electron --set shieldingAssembly=None --set vetoAssembly=None --set pipeAssembly=DetectorPipe` |
| `xray-cuts/simulation_calibration_fe55`, `simulation_uniform` | `Calibration.yaml --set source=fe55` (`uniform`); Ar 1%: `--set gas=Argon1%Isobutane1.4bar` |

The legacy files are the reference of the parameters: geometry, active volumes (the gas above the
readout with steps of 50 um, the lead with 5 mm), physics lists (`physics.yaml`: G4NeutronTrackingCut
only in the simulations without neutrons) and sources. Differences:

- A volume source is a single volume: the decays in the whole gas need `chamberAssembly=ChamberGasNotSplit`.
- The legacy vessel Pb210 had the radius and the length of the cylinder swapped (30 and 51 mm, partly
  outside the chamber): here the inner surface of the teflon wall (radius 50 mm, length 30 mm).
- The environmental spheres of 5 m were outside the world of the legacy geometry: `Environmental.yaml`
  enlarges the world to 10.2 m.
- The environmental gammas are simulated with volume biasing (restG4 `biasingVolumes`: five nested virtual
  cubes through the lead around the chamber, total factor 1e5, `-n` instead of `-e`): without it none of
  5e7 gammas reaches the gas. The output events have the weight 1e-5 and each one represents 1e5 gammas of
  the sphere: the exposure (`exposureTime`, with `flux`) is that of the equivalent number of gammas, so
  `BackgroundPlots.yaml --set time=exposureTime` gives the rate without scaling by hand.
- CRY is called by restG4 (built with CRY) during the simulation (`Cosmics.yaml`, generator cry): all the
  particles of a shower in an event, only those crossing the world simulated; its exposure is the time
  simulated by CRY. The spectra of CRY of the legacy (`cosmics/cry.root`, one particle per event) are not
  used. `simulations/CosmicRates.C` gives the rate of the events of each simulation per second of its
  exposure, the real time it represents.

The NaI scintillator (`NaI.yaml`, geometry `NaI.gdml`) is the 3" x 3" NaI of the measurement of the
environmental gammas of the IAXOLab: its spectrum for the sphere of `Environmental.yaml` is the reference
to fit the flux of the gammas of the laboratory to the measured spectrum (forward folding: the simulated
spectrum with the resolution of the detector against the measured one), the flux then given to
`Environmental.yaml` (`flux`). The pencil beams (`frontal`, `lateral`) give its response to gammas of
each energy. Only the energy deposited in the crystal is simulated: the resolution of the NaI (light
collection, non-proportionality, photomultiplier) is fitted to the measured spectra, so no optical response
(restG4Optics) is used for it.

The fit (`simulations/gammas/FitEnvironmentalGammas.C`) takes the spectra of the NaI measured in the
IAXOLab (2025, the folder `gammas-measurement`: `Merged_Background_<position>_900V_500Shaping.root` of its
GammaAnalysis.C, one per position; not Position2, its peaks shifted irregularly) and fits each one, from
300 to 2800 keV, with templates simulated with a flux of 1 gamma / s / cm2 (a sphere of 10 cm is enough:
the flux inside is the same for any radius): the lines of K40, U238 and Th232 (`gammas/EnvironmentalLines.C`)
and the continuum in six bands of the energy of the incident gamma (the events of the EnvironmentalGammas
template by their primary energy: the shape of the continuum is fitted), folded with the resolution of the
NaI, plus its intrinsic background (the spectrum inside the closed lead shielding, moved to the true energy
by its Bi214 and K40 lines). The calibration of each campaign is corrected by a gain and an offset, started
from its K40 and Tl208 lines:

```
restRoot -l -b -q -e '.x IAXO/simulations/gammas/EnvironmentalLines.C'
restG4 IAXO/simulations/NaI.yaml --set spectrum=K40 --set sphereRadius="10 cm" --set flux=1 -e 1000000 -t 64
(and spectrum=U238, Th232, formula)
restRoot -l -b -q -e '.x IAXO/simulations/gammas/FitEnvironmentalGammas.C+("gammas-measurement")'
```

Its result per position: the flux of each source, of each band of the continuum and their total (gammas /
s / cm2), the resolution, the correction of the calibration, the canvas `<position>.pdf` and, in
`gammas/EnvironmentalGammasFit.root`, the measured spectrum, the model and the source spectrum fitted
(`EnvironmentalGammas`, counts / s / cm2 per keV bin). `Environmental.yaml` simulates the spectrum of a
position with its total flux, e.g. Position3, the top of the shielding of IAXO-D1:

```
restG4 IAXO/simulations/Environmental.yaml -n 400000000 -e 1000000 -t 32 --set spectrum=Position3 \
    --set flux=2.99
```

The biasing in stages (`Environmental.yaml`) replays each gamma reaching a cube, so the events are not
independent: 4e8 gammas (55 min with 32 threads, 29038 events) give about 70 independent histories, an
uncertainty of at least 12 % on a background (2e7 gammas, about 10: 0.6 to 1.4e-3 events in the gas per
second in three simulations, against 1.7e-3 with 4e8). `-e` above the events expected, so that the last
stage is not stopped at `nRequestedEntries`.

First results (2026-11-30): total 2.6-3.2 gammas / s / cm2 in the laboratory (3.0 at Position3), 1.9
outside; the total does not depend on the model of the continuum, its split between the lines and the
continuum does (the bands of the continuum absorb part of the lines); chi2 / ndf about 100-400 (the
statistics of 50-160 h per position: the errors of the fit are only statistical).

Not migrated: the cosmic rays from formulas (`cosmics/gammas`, `muons`, `neutrons`: the formulas Cosmic and
SinCos2 are not in rest-for-physics-toolkit; CRY and the spectra of HENSA replace them), the geantino checks
of HENSA, the gammas of the telescope (`contamination/telescope`, BabyIAXO telescope pipe not kept), the walls
of concrete (`environmental/walls`, their input spectra `<isotope>_CONCRETE_1000mm.root` are not in the
repository), `liquidO` (IAXO-LiquidO geometry) and `montecarlo/detector` (generic response of a gas cell,
restG4 example 14) and `signal` (axion signal, axionlib).