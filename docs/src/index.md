```@raw html
---
layout: home

hero:
  name: MagneticFieldSystems.jl
  text: Magnetic fields of coils and magnets
  tagline: Describe coils the way they are wound and wired. Add magnets, iron and sensors. Get fields, sensitivities, inductances and forces.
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
  - icon: {src: /cards/helmholtz.png, alt: Field lines of a Helmholtz pair, width: 480, height: 270}
    title: A uniform field from two loops
    details: Build a Helmholtz pair, check it against the textbook, and see how large its uniform region is.
    link: /generated/helmholtz
  - icon: {src: /cards/fieldfreepoint.png, alt: Field lines around a field-free point, width: 480, height: 270}
    title: Steering a field-free point
    details: Two channels, automatic differentiation, and Newton's method to find the zero of a field.
    link: /generated/fieldfreepoint
  - icon: {src: /cards/decoupling.png, alt: Two overlapping loops, width: 480, height: 270}
    title: Two coils that do not see each other
    details: How far coils have to overlap so that they no longer couple.
    link: /generated/decoupling
  - icon: {src: /cards/halbach.png, alt: Sixteen magnets in a Halbach ring, width: 480, height: 270}
    title: A strong field without current
    details: Sixteen bar magnets in a Halbach ring, and a second ring that turns it into a magnet with a dial.
    link: /generated/halbach
  - icon: {src: /cards/ironplate.png, alt: Field of a magnet above an iron plate, width: 480, height: 270}
    title: A magnet on an iron plate
    details: How strong is the pull? Soft iron and forces, checked with a mirror image.
    link: /generated/ironplate
  - icon: {src: /cards/hiddenmagnet.png, alt: Path of a magnet above a grid of sensors, width: 480, height: 270}
    title: Where is the magnet?
    details: Sixteen magnetometers follow a hidden magnet, mostly to a fraction of a millimetre, in the field of the Earth.
    link: /generated/hiddenmagnet
---
```

## In short

Objects are placed in space, added up, and asked for their field:

```@example home
using MagneticFieldSystems

place(x) = CoordinateSystem([1, 0, 0], [0, 1, 0], [x, 0, 0])
coil = CircularCoil(place(0.0), 1.0, 100, 0.1, 0.01, 0.005)      # 1 A, 100 turns, 10 cm radius
magnet = PermanentMagnetCylinder(place(0.05), 1.3, 0.005, 0.01)  # 1.3 T, 5 mm radius, 1 cm long

(coil + magnet)[0.02, 0.0, 0.0]      # flux density in tesla
```

The same objects answer other questions, too:

```@example home
iron = SoftIronCuboid(place(0.07), 1000, 0.005, 0.04, 0.04)
pull(field) = round(force(magnet, field)[1]; sigdigits = 3)      # along the axis, in newton

(henry = round(inductance(coil); sigdigits = 3), coil = pull(coil), iron = pull(magnetize(iron, magnet)))
```

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/KnoppLab/MagneticFieldSystems.jl")
```

The plots in the examples use [CairoMakie](https://docs.makie.org), which is installed the same way with
`Pkg.add("CairoMakie")`.
