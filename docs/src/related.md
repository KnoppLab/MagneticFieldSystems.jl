# Related software

MagneticFieldSystems.jl is about **systems of coils**: coils as they are wound, the channels they are connected to,
and what these channels generate, receive and couple. It computes quasi-static fields in air. It does not model iron,
eddy currents or the skin effect. Depending on the task, one of the following packages may be the better choice.

## Julia

| Package | Strength |
|:---|:---|
| [Magnetostatics.jl](https://github.com/henry2004y/Magnetostatics.jl) | Fields of wires, current densities and plasma configurations; reconstruction of fields from measurements |
| [Coils.jl](https://github.com/rydyb/Coils.jl) | Engineering of coils made of hollow rectangular wire |
| [MPIMagneticFields.jl](https://github.com/MagneticParticleImaging/MPIMagneticFields.jl) | Fields used in magnetic particle imaging |

## Python

| Package | Strength |
|:---|:---|
| [Magpylib](https://github.com/magpylib/magpylib) | Closed-form fields of magnets of many shapes, currents and moments |
| [bfieldtools](https://github.com/bfieldtools/bfieldtools) | Currents on surfaces of any shape; design of coils for a desired field |
| [SIMSOPT](https://github.com/hiddenSymmetries/simsopt) | Optimization of stellarators and their coils |
| [inductance](https://github.com/dgarnier/inductance) | Formulas and filament models for self and mutual inductances |

## Other tools

| Program | Strength |
|:---|:---|
| [Radia](https://github.com/ochubar/Radia) | Three-dimensional magnets, including iron |
| [FastHenry](https://github.com/ediloren/FastHenry2) | Inductance and resistance of conductors of any shape, over frequency |
| [FEMM](https://www.femm.info) | Finite elements in two dimensions, with iron and eddy currents |

## Compared with Magpylib

The closest relative is Magpylib, which also makes a good independent check: compared with its version 6.3.0, the fields
of a single loop and of a winding pack agree to seven digits.

| | MagneticFieldSystems.jl | Magpylib |
|:---|:---|:---|
| A coil | is one object: round, rectangular or bent, with its winding | is put together from loops and lines |
| Magnets | cuboids, approximated by dipoles | many shapes, in closed form |
| Channels, inductance, resistance | yes | no |
| Forces and torques | no | yes |

Is a package missing here? Please open an issue.
