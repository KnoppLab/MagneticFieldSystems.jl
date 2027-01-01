# Concepts

Three ideas are enough to read every example: fields, channels and systems.

## Fields

Everything that generates a field is an `AbstractField`. Index it with a position to get the flux density in tesla:

```julia
coil[0.0, 0.0, 0.01]                                  # B at a point
evaluateField(coil, x, y; plane = :z, offset = 0.0)   # B on a slice
fieldJacobian(coil, [0.0, 0.0, 0.01])                 # ∂B/∂r in T/m
```

These are the building blocks. Each is placed by a `CoordinateSystem`, whose direction `u` is the axis of the object:

![The building blocks: coils, magnets, iron and a magnetometer, each with its direction u](public/blocks.png)

| Type | What it is | How the field is computed |
|:---|:---|:---|
| `CircularCoil` | round coil with a winding of given length and thickness | Biot–Savart |
| `RectangularCoil` | rectangular coil, also with rounded corners or bent | Biot–Savart |
| `PermanentMagnetCuboid`, `PermanentMagnetCylinder`, `PermanentMagnetSphere` | uniformly magnetized block, cylinder or ring, sphere | closed form, inside as well |
| `PermanentMagnetMesh` | uniformly magnetized body of any shape, bounded by triangles | closed form for every triangle |
| `SoftIronCuboid` | linear soft iron, answers to another field | `magnetize` solves for the magnetization of its cells |
| `Magnetometer` | measures the field at a point, see [Magnetometers](@ref) | – |
| `HomogenousField`, `GradientField` | ideal fields | closed form |
| `ComposedField` | any of these together | sum |

By default, the wire of a coil is divided into short straight pieces. With `analyticWireSegments = true` it is made of
straight lines and arcs, whose fields are known in closed form.

A magnet of any other shape is a `PermanentMagnetMesh`. Its triangles can come from a drawing: export the part as an STL
file and read it with [MeshIO.jl](https://github.com/JuliaIO/MeshIO.jl).

```julia
using FileIO, MeshIO
magnet = PermanentMagnetMesh(c, 1.3, load("magnet.stl"); scale = 1e-3)   # the file is in millimetres
```

Fields add up with `+`, and a sum is a field again. Magnets and coils also feel the field of others:

```julia
force(magnet, coil)                # N
torque(magnet, coil)               # N m, about the centre of the magnet
```

Soft iron is different: it has no field until something magnetizes it.

```julia
total = coil + magnetize(iron, coil)
```

The examples [A strong field without current](generated/halbach.md) and
[A magnet on an iron plate](generated/ironplate.md) show both at work.

## Where things are

A `CoordinateSystem(u, v, center)` places an object in space. `u` and `v` are perpendicular directions, `center` is in
metres. **The axis of a coil points along `u`**, and a positive current makes a field in that direction. Cylinder magnets have
their axis along `u` too, and a magnetization given as one number points along it.

```julia
CoordinateSystem([1, 0, 0], [0, 1, 0], [0, 0, 0])      # coil axis along x
CoordinateSystem([0, 0, 1], [0, 1, 0], [0, 0, 0.05])   # coil axis along z, 5 cm up
```

## Channels and systems

Coils are wired to amplifiers and receivers. A `CurrentSource` drives coils, a `Receiver` listens to coils or
magnetometers. Both consist of **channels**, and a channel is a list of coils with a factor for each: `1` and `-1` connect two coils in
opposition. A `MagneticFieldSystem` holds the coils together with their source and receiver.

```julia
source = CurrentSource([[left, right]]; factors = [[1.0, -1.0]], currents = [2.0])
receiver = Receiver([[pickup]])
system = MagneticFieldSystem(ComposedField([left, right, pickup]), source, receiver)
```

The **sensitivity** ``\mathbf{p}(\mathbf{r})`` of a channel is its field per ampere, in T/A. It answers two questions at
once. Driven with a current ``I``, the channel generates ``\mathbf{B} = \mathbf{p}\,I``. As a receiver, it picks up the
voltage ``u = -\mathbf{p}\cdot\mathrm{d}\mathbf{m}/\mathrm{d}t`` from a magnetic moment ``\mathbf{m}`` at ``\mathbf{r}``.
This is the principle of reciprocity. `txSensitivities` and `rxSensitivities` return one column per channel.

### Magnetometers

A `Magnetometer` measures the flux density at a point, along the direction `u` of its `CoordinateSystem`. It can take the
place of the coils in a receive channel:

```julia
near = Magnetometer(CoordinateSystem([1, 0, 0], [0, 1, 0], [0.03, 0, 0]))
far = Magnetometer(CoordinateSystem([1, 0, 0], [0, 1, 0], [0.08, 0, 0]))
receiver = Receiver([[near], [near, far]]; factors = [[1.0], [1.0, -1.0]])   # the second one is a gradiometer
```

A coil hears only changes, a magnetometer reads the field itself: its channel gives ``\mathbf{p}\cdot\mathbf{m}``, without
the time derivative, and ``\mathbf{p}`` is in T/(A m²). `measuresFluxChange(receiver)` tells which kind each channel is.
The example [Where is the magnet?](generated/hiddenmagnet.md) finds a magnet this way.

## Files

A system is saved as a TOML file, which can be read and edited by hand:

```julia
save("system.toml", system)
system = MagneticFieldSystem("system.toml")
```
