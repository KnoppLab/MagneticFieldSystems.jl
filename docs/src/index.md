```@raw html
---
layout: home

hero:
  name: MagneticFieldSystems.jl
  text: Magnetic fields of coil systems
  tagline: Describe coils the way they are wound and wired. Get their fields, sensitivities and inductances.
  image:
    src: /hero.png
    alt: Magnitude and field lines around the field-free point between two opposed coils
  actions:
    - theme: brand
      text: First example
      link: /generated/helmholtz
    - theme: alt
      text: Concepts
      link: /concepts
    - theme: alt
      text: GitHub
      link: https://github.com/KnoppLab/MagneticFieldSystems.jl

features:
  - title: A uniform field from two loops
    details: Build a Helmholtz pair, check it against the textbook, and see how large its uniform region is.
    link: /generated/helmholtz
  - title: Steering a field-free point
    details: Two channels, automatic differentiation, and Newton's method to find the zero of a field.
    link: /generated/fieldfreepoint
  - title: Two coils that do not see each other
    details: How far coils have to overlap so that they no longer couple.
    link: /generated/decoupling
  - title: A magnet on an iron plate
    details: Closed-form magnets, soft iron and the force between them, checked with a mirror image.
    link: /generated/ironplate
---
```

## In short

```@example home
using MagneticFieldSystems

place(x) = CoordinateSystem([1, 0, 0], [0, 1, 0], [x, 0, 0])
left  = CircularCoil(place(-0.05), 1.0, 100, 0.1, 0.01, 0.005)   # 1 A, 100 turns, 10 cm radius
right = CircularCoil(place(+0.05), 1.0, 100, 0.1, 0.01, 0.005)

(left + right)[0.0, 0.0, 0.0]        # flux density at the centre in tesla
```

```@example home
couplingFactor(left, right)
```

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/KnoppLab/MagneticFieldSystems.jl")
```

The plots in the examples use [CairoMakie](https://docs.makie.org), which is installed the same way with
`Pkg.add("CairoMakie")`.
