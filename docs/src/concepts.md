# Concepts

Three ideas are enough to read every example: fields, channels and systems.

## Fields

Everything that generates a field is an `AbstractField`. Index it with a position to get the flux density in tesla:

```julia
coil[0.0, 0.0, 0.01]                                  # B at a point
evaluateField(coil, x, y; plane = :z, offset = 0.0)   # B on a slice
fieldJacobian(coil, [0.0, 0.0, 0.01])                 # ∂B/∂r in T/m
```

| Type | What it is | How the field is computed |
|:---|:---|:---|
| `CircularCoil` | round coil with a winding of given length and thickness | Biot–Savart |
| `RectangularCoil` | rectangular coil, also with rounded corners or bent | Biot–Savart |
| `PermanentMagnetCuboid` | uniformly magnetized block | sum over a grid of dipoles |
| `HomogenousField`, `GradientField` | ideal fields | closed form |
| `ComposedField` | any of these together | sum |

By default, the wire of a coil is divided into short straight pieces. With `analyticWireSegments = true` it is made of
straight lines and arcs, whose fields are known in closed form.

## Where things are

A `CoordinateSystem(u, v, center)` places an object in space. `u` and `v` are perpendicular directions, `center` is in
metres. **The axis of a coil points along `u`**, and a positive current makes a field in that direction.

```julia
CoordinateSystem([1, 0, 0], [0, 1, 0], [0, 0, 0])      # coil axis along x
CoordinateSystem([0, 0, 1], [0, 1, 0], [0, 0, 0.05])   # coil axis along z, 5 cm up
```

## Channels and systems

Coils are wired to amplifiers and receivers. A `CurrentSource` drives coils, an `InductiveReceiver` listens to them.
Both consist of **channels**, and a channel is a list of coils with a factor for each: `1` and `-1` connect two coils in
opposition. A `MagneticFieldSystem` holds the coils together with their source and receiver.

```julia
source = CurrentSource([[left, right]]; factors = [[1.0, -1.0]], currents = [2.0])
receiver = InductiveReceiver([[pickup]])
system = MagneticFieldSystem(ComposedField([left, right, pickup]), source, receiver)
```

The **sensitivity** ``\mathbf{p}(\mathbf{r})`` of a channel is its field per ampere, in T/A. It answers two questions at
once. Driven with a current ``I``, the channel generates ``\mathbf{B} = \mathbf{p}\,I``. As a receiver, it picks up the
voltage ``u = -\mathbf{p}\cdot\mathrm{d}\mathbf{m}/\mathrm{d}t`` from a magnetic moment ``\mathbf{m}`` at ``\mathbf{r}``.
This is the principle of reciprocity. `txSensitivities` and `rxSensitivities` return one column per channel.

## Files

A system is saved as a TOML file, which can be read and edited by hand:

```julia
save("system.toml", system)
system = MagneticFieldSystem("system.toml")
```
