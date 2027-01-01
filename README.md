# MagneticFieldSystems.jl

<img src="docs/src/public/hero.png" width="260" align="right" alt="Field around the field-free point between two opposed coils">

Quasi-static magnetic fields of coils and permanent magnets in Julia: describe a field system, compute its fields,
sensitivities and inductances, store it as a readable TOML file and plot it.

- **Field sources:** circular and rectangular coils (winding pack, rounded corners, curved sides), permanent magnets
  (cuboid, cylinder, ring, sphere) in closed form, ideal homogeneous and gradient fields, and sums of them.
- **Soft iron:** the linear response of iron parts to any of these fields.
- **Channels:** coils connected to transmit channels, coils or magnetometers connected to receive channels, with transfer functions and direct feedthrough.
- **Quantities:** field maps, sensitivities of transmit and receive channels and their spatial derivatives, self and
  mutual inductances, coupling factors, forces and torques.
- **Differentiable:** fields can be differentiated with respect to the position by ForwardDiff.
- **Plots** with Makie: coils, field slices and a 3D viewer (load `CairoMakie` or `GLMakie`).

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/KnoppLab/MagneticFieldSystems.jl")
```

Julia 1.10 or later.

## Example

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

The documentation has four worked examples (a uniform field, a field-free point, decoupled coils, a magnet on iron), an introduction to
the concepts, a list of related software and the reference. Build it with
`julia --project=docs -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'` and
`julia --project=docs docs/make.jl`.

## Contributors

Tobias Knopp, Artyom Tsanda (closed-form fields of wires and arcs, tests), Sarah Reiss (transfer functions), Konrad
Scheffler (automatic differentiation), Niklas Hackelberg and Jonas Schumacher (continuous integration, documentation
setup).

## License

MIT, see [LICENSE](LICENSE).
