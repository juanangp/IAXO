# Geometry

The origin is the centre of the drift volume (30 mm): the readout plane at z = -15 mm, the cathode at
z = +15 mm and the pipe towards +z, the axis of the telescope; +y is up. The gas above the 60 x 60 mm
readout, `gasVolumeAboveReadout`, is the active volume of the simulations; the rest of the gas is
`gasVolumeNotAboveReadout`.

`setup.gdml` places one of several versions of some parts, chosen by parameters of the restG4
configuration (each simulation file has them in its `parameters`, with its defaults; `--set name=value` in
the command line):

| Parameter | Values |
|---|---|
| `gas` | `Argon2%Isobutane1.4bar`, or another gas of rest-common-materials, e.g. `Argon1%Isobutane1.4bar`, `XenonNeon2.3%Isobutane1.05bar` |
| `chamberAssembly` | `Chamber` (the gas split above the readout), `ChamberGasNotSplit` (the gas as one volume, `gasVolume`, e.g. to generate decays in the whole gas) |
| `pipeAssembly` | `DetectorPipe` (open towards the telescope), `DetectorPipeClosed` (a copper cap after the telescope flange) |
| `electronicsAssembly` | `ElectronicsBox`, `None` |
| `shieldingAssembly` | `Shielding` (the lead as a block, volume `shieldingVolume`), `ShieldingLayers` (the lead in 20 layers of 1 cm, `shieldingVolumeLayer1` the innermost, to find where the background comes from), `ShieldingLayersNoCopperBox`, `None` |
| `vetoAssembly` | `VetoSystem`, `None` |
| `vetoWrappingReflectivity` | Reflectivity of the wrapping of the vetoes behind an air gap, `0.95` (only for restG4Optics, `simulations/VetoOptics.yaml`; restG4 has no optical physics) |

`None` is a cube of air of 1 mm: the part is not in the setup. The constants of `dimensions.xml` (and of
the other files) can be changed the same way when they are in the `parameters`, e.g. the world
(`worldSizeX`, `worldSizeY`, `worldSizeZ`), enlarged by `Environmental.yaml`.

They are the dimensions of the IAXO-D1 files of iaxo-geometry (written by its generator, now removed): the
setup and its variants have the same volumes, materials and positions as `Default.gdml`,
`DefaultClosedPipe.gdml`, `ShieldingLayers.gdml`, `ShieldingLayersNoCopperBox.gdml`, `NoVetoes.gdml`,
`NoVetoesGasNotSplit.gdml`, `ChamberAndPipe.gdml` and `DefaultXenon.gdml` (checked volume by volume).
BabyIAXO and IAXO-D1 were two sets of files of the same detector: IAXO-D1, the setup as built, is the one
kept. The legacy files of the variants are these parameters:

| Legacy GDML | Parameters |
|---|---|
| `Default.gdml` | (none) |
| `DefaultClosedPipe.gdml` | `pipeAssembly=DetectorPipeClosed` |
| `DefaultXenon.gdml` | `gas=XenonNeon2.3%Isobutane1.05bar` |
| `NoVetoes.gdml` | `vetoAssembly=None` |
| `NoVetoesGasNotSplit.gdml` | `vetoAssembly=None chamberAssembly=ChamberGasNotSplit` |
| `ShieldingLayers.gdml` | `shieldingAssembly=ShieldingLayers vetoAssembly=None` |
| `ChamberAndPipe.gdml` | `shieldingAssembly=None vetoAssembly=None` |
| BabyIAXO `ChamberAndPipeArgon1pct.gdml` | `shieldingAssembly=None vetoAssembly=None gas=Argon1%Isobutane1.4bar` |

Each electronics card and flat cable is its own volume (`electronicsCard<n>Volume`, `flatCable<n>Volume`,
n = 1 to 4), so that its contamination can be simulated. The vetoes (BC408, `scintillatorVolume-1500mm` and
`scintillatorVolume-800mm`) have cadmium neutron capture layers (`captureLayerVolume-*`) and a light guide
at one end (`scintillatorLightGuideVolume-*`; the PMT is not in the geometry). Their physical volumes are
named `vetoSystem<Side>/vetoLayer<Side><layer>/veto<n>/scintillator`, with the side (Top, Bottom, Right,
Left, Back, Front), the layer (1 to 3, from the shielding outwards) and the position in the layer (n) of
the channels of the vetoes in the data.

To see the geometry (with its entities and parameters resolved, as restG4 reads it), in `restRoot`:

```cpp
#include "TRestGDMLParser.h"
TRestGDMLParser::Import("IAXO/geometry/setup.gdml")->GetTopVolume()->Draw("ogl");
```
