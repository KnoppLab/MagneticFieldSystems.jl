# Reference

Lengths are in metres, currents in ampere, flux densities in tesla.

## Placement

```@docs
CoordinateSystem
```

## Coils

```@docs
CircularCoil
RectangularCoil
inductance
mutualInductance
couplingFactor
evaluateInductanceMatrix
resistance
electricalPower
```

## Magnets and iron

```@docs
AbstractPermanentMagnet
PermanentMagnetCuboid
PermanentMagnetCylinder
PermanentMagnetSphere
PermanentMagnetMesh
magneticMoment
isInside
SoftIronCuboid
magnetize
IronResponse
```

## Other fields

```@docs
HomogenousField
GradientField
ComposedField
```

## Evaluating fields

```@docs
evaluateField
fieldJacobian
```

## Forces

```@docs
force
torque
```

## Systems and channels

```@docs
MagneticFieldSystem
CurrentSource
Receiver
Magnetometer
measure
measuresFluxChange
sensitivity(::Magnetometer, ::AbstractVector)
staticField
txSensitivities
rxSensitivities
txSensitivityJacobians
rxSensitivityJacobians
optimizeCurrents
driveResponse
```

## Feedthrough

```@docs
AbstractFeedthrough
MutualInductanceFeedthrough
mutualInductances
SampledFeedthrough
feedthroughResponse
```
