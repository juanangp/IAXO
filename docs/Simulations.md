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
  5e7 gammas reaches the gas. The output events have the weight 1e-5 (the dataset chain counts events: the
  rates are scaled by hand).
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
each energy.

Not migrated: the cosmic rays from formulas (`cosmics/gammas`, `muons`, `neutrons`: the formulas Cosmic and
SinCos2 are not in rest-for-physics-toolkit; CRY and the spectra of HENSA replace them), the geantino checks
of HENSA, the gammas of the telescope (`contamination/telescope`, BabyIAXO telescope pipe not kept), the walls
of concrete (`environmental/walls`, their input spectra `<isotope>_CONCRETE_1000mm.root` are not in the
repository), `liquidO` (IAXO-LiquidO geometry) and `montecarlo/detector` (generic response of a gas cell,
restG4 example 14) and `signal` (axion signal, axionlib).