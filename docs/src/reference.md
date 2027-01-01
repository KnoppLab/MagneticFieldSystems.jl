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

## Other fields

```@docs
PermanentMagnetCuboid
HomogenousField
GradientField
ComposedField
```

## Evaluating fields

```@docs
evaluateField
fieldJacobian
```

## Systems and channels

```@docs
MagneticFieldSystem
CurrentSource
InductiveReceiver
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
SampledFeedthrough
feedthroughResponse
```
