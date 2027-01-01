# Related software

MagneticFieldSystems.jl is about **systems of coils**: coils as they are wound, the channels they are connected to,
and what these channels generate, receive and couple. It computes quasi-static fields of coils and magnets, and the response of linear soft
iron. It does not model saturation, eddy currents or the skin effect. Depending on the task, one of the following packages may be the better choice.

## Julia

| Package | Strength |
|:---|:---|
| [Magnetostatics.jl](https://github.com/henry2004y/Magnetostatics.jl) | Fields of wires, current densities, magnets and plasma configurations; reconstruction of fields from measurements |
| [Coils.jl](https://github.com/rydyb/Coils.jl) | Engineering of coils made of hollow rectangular wire |
| [MPIMagneticFields.jl](https://github.com/MagneticParticleImaging/MPIMagneticFields.jl) | Fields used in magnetic particle imaging |

## Python

| Package | Strength |
|:---|:---|
| [Magpylib](https://github.com/magpylib/magpylib) | Closed-form fields of magnets of many shapes, currents and moments |
| [magpylib-material-response](https://github.com/magpylib/magpylib-material-response) | Soft and hard magnetic materials for Magpylib |
| [bfieldtools](https://github.com/bfieldtools/bfieldtools) | Currents on surfaces of any shape; design of coils for a desired field |
| [SIMSOPT](https://github.com/hiddenSymmetries/simsopt) | Optimization of stellarators and their coils |
| [inductance](https://github.com/dgarnier/inductance) | Formulas and filament models for self and mutual inductances |

## Other tools

| Program | Strength |
|:---|:---|
| [Radia](https://github.com/ochubar/Radia) | Three-dimensional magnets, including iron |
| [Radia on NGSolve](https://github.com/ksugahar/Radia) | Magnets, iron, eddy currents and coil design, with finite elements |
| [FastHenry](https://github.com/ediloren/FastHenry2) | Inductance and resistance of conductors of any shape, over frequency |
| [FEMM](https://www.femm.info) | Finite elements in two dimensions, with saturating iron and eddy currents |
| [Elmer](https://github.com/ElmerCSC/elmerfem) | Finite elements in three dimensions, for coupled physical problems |

## Compared with Magpylib

The closest relative is Magpylib, which also makes a good independent check: compared with its version 6.3.0, the fields
of single loops, cuboids, cylinders and spheres agree to at least nine digits, those of a winding pack and of a
triangle mesh to at least six.

| | MagneticFieldSystems.jl | Magpylib |
|:---|:---|:---|
| A coil | is one object: round, rectangular or bent, with its winding | is put together from loops and lines |
| Magnets | cuboids, cylinders, rings, spheres and closed triangle meshes | the same, and cylinder segments and tetrahedra |
| Channels, inductance, resistance | yes | no |
| Soft iron | linear, cuboids | in a separate package, also saturating |
| Magnetometers | as receive channels | as sensors with many pixels |
| Forces and torques | refined to a given accuracy | with a given number of cells |
| Derivatives of fields | exact, by automatic differentiation | no |

Is a package missing here? Please open an issue.
