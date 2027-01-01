# MagneticFieldSystems.jl

[![Documentation](https://img.shields.io/badge/docs-dev-blue.svg)](https://knopplab.github.io/MagneticFieldSystems.jl/dev/)
[![CI](https://github.com/KnoppLab/MagneticFieldSystems.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/KnoppLab/MagneticFieldSystems.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

<img src="docs/src/public/hero.png" width="260" align="right" alt="Field around the field-free point between two opposed coils">

Quasi-static magnetic fields of coils, permanent magnets and soft iron in Julia: describe a field system, compute its
fields, sensitivities, inductances and forces, store it as a readable TOML file and plot it.

**[Read the documentation](https://knopplab.github.io/MagneticFieldSystems.jl/dev/)**: [concepts](https://knopplab.github.io/MagneticFieldSystems.jl/dev/concepts), [examples](https://knopplab.github.io/MagneticFieldSystems.jl/dev/generated/helmholtz),
[related software](https://knopplab.github.io/MagneticFieldSystems.jl/dev/related) and [reference](https://knopplab.github.io/MagneticFieldSystems.jl/dev/reference).

- **Field sources:** circular and rectangular coils (winding pack, rounded corners, curved sides), permanent magnets
  (cuboid, cylinder, ring, sphere, and any shape as a triangle mesh) in closed form, ideal homogeneous and gradient fields, and sums of them.
- **Soft iron:** the linear response of iron parts to any of these fields.
- **Channels:** coils connected to transmit channels, coils or magnetometers connected to receive channels, with transfer functions and direct feedthrough.
- **Quantities:** field maps, sensitivities of transmit and receive channels and their spatial derivatives, self and
  mutual inductances, coupling factors, forces and torques.
- **Differentiable:** fields can be differentiated with respect to the position by ForwardDiff.
- **Plots** with Makie: coils, field slices and a 3D viewer (load `CairoMakie` or `GLMakie`).

## Examples

Each picture leads to a worked example in the documentation.

<table>
<tr>
<td width="33%"><a href="https://knopplab.github.io/MagneticFieldSystems.jl/dev/generated/helmholtz"><img src="docs/src/public/cards/helmholtz.png" alt="A uniform field from two loops"><br>A uniform field from two loops</a></td>
<td width="33%"><a href="https://knopplab.github.io/MagneticFieldSystems.jl/dev/generated/fieldfreepoint"><img src="docs/src/public/cards/fieldfreepoint.png" alt="Steering a field-free point"><br>Steering a field-free point</a></td>
<td width="33%"><a href="https://knopplab.github.io/MagneticFieldSystems.jl/dev/generated/decoupling"><img src="docs/src/public/cards/decoupling.png" alt="Two coils that do not see each other"><br>Two coils that do not see each other</a></td>
</tr>
<tr>
<td width="33%"><a href="https://knopplab.github.io/MagneticFieldSystems.jl/dev/generated/halbach"><img src="docs/src/public/cards/halbach.png" alt="A strong field without current"><br>A strong field without current</a></td>
<td width="33%"><a href="https://knopplab.github.io/MagneticFieldSystems.jl/dev/generated/ironplate"><img src="docs/src/public/cards/ironplate.png" alt="A magnet on an iron plate"><br>A magnet on an iron plate</a></td>
<td width="33%"><a href="https://knopplab.github.io/MagneticFieldSystems.jl/dev/generated/hiddenmagnet"><img src="docs/src/public/cards/hiddenmagnet.png" alt="Where is the magnet?"><br>Where is the magnet?</a></td>
</tr>
</table>

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/KnoppLab/MagneticFieldSystems.jl")
```

Julia 1.10 or later.

## First steps

A pair of coils on one channel, 1 A each; lengths in metres, fields in tesla:

```julia
using MagneticFieldSystems

coil(name, x) = CircularCoil(name, CoordinateSystem([1, 0, 0], [0, 1, 0], [x, 0, 0]), 1.0, 30, 0.05, 0.01, 0.002)
left, right = coil("left", -0.025), coil("right", 0.025)
pair = ComposedField("pair", [left, right])

pair[0.0, 0.0, 0.0]                          # B at the centre
inductance(left), couplingFactor(left, right)

source = CurrentSource([[left, right]]; factors = [[1.0, 1.0]], currents = [1.0])
system = MagneticFieldSystem(pair, source)
txSensitivities(system, [0.0, 0.0, 0.01])    # T/A, one column per channel
save("pair.toml", system)
```

To build the documentation locally, run
`julia --project=docs -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'` and
`julia --project=docs docs/make.jl`.

## Contributors

Tobias Knopp, Artyom Tsanda (closed-form fields of wires and arcs, tests), Sarah Reiss (transfer functions), Konrad
Scheffler (automatic differentiation), Niklas Hackelberg and Jonas Schumacher (continuous integration, documentation
setup).

## License

MIT, see [LICENSE](LICENSE).
