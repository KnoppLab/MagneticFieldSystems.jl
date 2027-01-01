@testset "Impedance" begin
  
I = 100

## short circular coil

r = 0.5
th = 0.01
len = 0.01
resistivity = 1.68*1e-8
N = 10

# According to https://www.calctown.com/calculators/loop-inductance-calculator
circularLoopInductance(N, th, len, r) = N^2 * μ₀ * (2*r-th/2)/2 * ( log(8*(2*r-th/2) / (sqrt(th*len)/pi*4) ) - 2 )
circularLoopResistance(N, th, len, r, resistivity) = N * 2 * π * (r-th/2) * resistivity / (th * len / N)

c = CircularCoil("test", CoordinateSystem(), I, N, r, len, th; resistivity, fillFactor=1.0,
                  numSegments=5000)

L1 = inductance(c)
L2 = circularLoopInductance(N, th, len, r)
@test abs( L1 - L2 ) / abs(L2) < 5e-2

R1 = resistance(c)
R2 = circularLoopResistance(N, th, len, r, resistivity)
@test abs( R1 - R2 ) / abs(R2) < 1e-8

@info "transientTime = $(transientTime(c))"


## long circular coil

r = 0.5
th = 0.05
len = 10.0
N = 10

# According to ???
circularCoilLongInductance(N, th, len, r) = N^2 * μ₀ * (pi * (r-th/2)^2) / len

c = CircularCoil("test", CoordinateSystem(), I, N, r, len, th; resistivity, fillFactor=1.0,
                  numSegments=10000)

L1 = inductance(c)
L2 = circularCoilLongInductance(N, th, len, r)
@test abs( L1 - L2 ) / abs(L2) < 7e-2

R1 = resistance(c)
R2 = circularLoopResistance(N, th, len, r, resistivity)
@test abs( R1 - R2 ) / abs(R2) < 1e-8



## long rectangular coil

a = b = 1.0
th = 0.05
len = 10.0
N = 10

rectangularCoilLongInductance(N, th, len, a, b) = N^2 * μ₀ * (a * b) / len
rectangularCoilResistance(N, th, len, a, b, resistivity) = N * 2 * (a + b -2*th) * resistivity / (th * len / N)

c = RectangularCoil("test", CoordinateSystem(), I, N, a, b, 0.0, len, th; resistivity, fillFactor=1.0,
                  numSegments=10000)


L1 = inductance(c)
L2 = rectangularCoilLongInductance(N, th, len, a, b)
@test abs( L1 - L2 ) / abs(L2) < 2e-1 # quite high error

R1 = resistance(c)
R2 = rectangularCoilResistance(N, th, len, a, b, resistivity)
@test abs( R1 - R2 ) / abs(R2) < 1e-8

end
@testset "Currents of least power" begin
  at(u, v, c) = CoordinateSystem(u, v, c)
  x1 = CircularCoil(at([1, 0, 0], [0, 1, 0], [-0.1, 0, 0]), 1.0, 10, 0.1, 0.01, 0.01)
  x2 = CircularCoil(at([1, 0, 0], [0, 1, 0], [0.1, 0, 0]), 1.0, 10, 0.1, 0.01, 0.01; resistivity = 5e-8)
  y = CircularCoil(at([0, 1, 0], [0, 0, 1], [0, 0, 0]), 1.0, 10, 0.1, 0.01, 0.01)
  source = CurrentSource([x1, x2, y])
  r, B = zeros(3), [1e-4, 2e-5, 0.0]
  I = optimizeCurrents(source, r, B)
  @test sensitivities(source, r) * I ≈ B
  @test I[1] / I[2] ≈ resistance(x2) / resistance(x1)     # equal fields: current divides like parallel resistors
  system = MagneticFieldSystem(ComposedField([x1, x2, y]), source)
  @test optimizeCurrents(system, r, B) ≈ I
end
