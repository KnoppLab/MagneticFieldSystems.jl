using MagneticFieldSystems
using Test
using ForwardDiff
using LinearAlgebra
using StaticArrays

# Coil sensitivities against references that do not use the package's wire code: midpoint Biot–Savart
# sums over the individual turns (every turn carries the same current) and the closed-form
# on-axis field of circular loops.

const μ0_4π = 1e-7

"Midpoint Biot–Savart sum over closed polygons, n points per edge [T/A]."
function polygonField(polys, r; n = 400)
  B = zero(SVector{3,Float64})
  for P in polys, k in eachindex(P)
    a, b = P[k], P[mod1(k + 1, length(P))]
    dl = (b - a) / n
    for i in 1:n
      d = r - (a + (i - 0.5) * dl)
      B += cross(dl, d) / norm(d)^3
    end
  end
  return μ0_4π * B
end

# flat square spiral as nested squares, coil axis along world z
const W, TH, NW = 0.1, 0.025, 40
nestedSquares(cs) = [begin
    h = (W - 2 * (t - 0.5) / NW * TH) / 2
    [cs(SVector(0.0, y, z)) for (y, z) in ((-h, -h), (h, -h), (h, h), (-h, h))]
  end for t in 1:NW]

# coil-local x (axis) → world z, then an arbitrary rotation and shift
const csz = CoordinateSystem(SVector(0, 0, 1.0), SVector(0, 1.0, 0), SVector(0, 0, 0.0))
const csTilted = CoordinateSystem(normalize(SVector(0.3, -0.2, 1.0)), normalize(SVector(0.0, 1.0, 0.2)),
                                  SVector(0.01, -0.02, 0.005))

const probes = [SVector(0.03, -0.02, 0.08), SVector(0.0, 0.0, 0.05), SVector(0.1, 0.1, 0.2),
                SVector(-0.15, 0.05, 0.1), SVector(0.07, 0.0, 0.03)]

relerr(a, b) = norm(a - b) / norm(b)

@testset "RectangularCoil vs. turn-by-turn Biot–Savart" begin
  for cs in (csz, csTilted)
    ref = nestedSquares(cs)
    an = RectangularCoil(cs, 0.0, (NW, 1), W, W, 0.0, 0.0, TH; analyticWireSegments = true)
    di = RectangularCoil(cs, 0.0, (NW, 1), W, W, 0.0, 0.0, TH)
    for r in probes
      B = polygonField(ref, r)
      @test relerr(MagneticFieldSystems.sensitivity(an, r), B) < 1e-4
      @test relerr(MagneticFieldSystems.sensitivity(di, r), B) < 2e-2
    end
  end
end

@testset "CircularCoil vs. on-axis loop formula" begin
  R, T, N = 0.05, 0.03, 50
  loopBz(ρ, z) = 4π * μ0_4π * ρ^2 / (2 * (ρ^2 + z^2)^1.5)
  for cs in (csz, csTilted)
    axis = cs.R * SVector(1.0, 0, 0)
    an = CircularCoil(cs, 0.0, (N, 1), R, 0.0, T; analyticWireSegments = true)
    di = CircularCoil(cs, 0.0, (N, 1), R, 0.0, T)
    for z in (0.0, 0.02, 0.1)
      r = cs.t + z * axis
      Bref = sum(loopBz(R - (t - 0.5) / N * T, z) for t in 1:N) * axis
      @test relerr(MagneticFieldSystems.sensitivity(an, r), Bref) < 1e-6
      @test relerr(MagneticFieldSystems.sensitivity(di, r), Bref) < 1e-2
    end
  end
end

@testset "Rounded and curved coils: analytic follows the coil pose" begin
  for (kw, args) in (((;), (0.08, 0.05, 0.01, 0.0, 0.004)), ((;), (0.08, 0.05, 0.0, 0.0, 0.004, 0.06)))
    for cs in (csz, csTilted)
      an = RectangularCoil(cs, 0.0, (4, 1), args...; analyticWireSegments = true)
      di = RectangularCoil(cs, 0.0, (4, 1), args...; numSegments = 40_000)
      for r in probes
        @test relerr(MagneticFieldSystems.sensitivity(an, r), MagneticFieldSystems.sensitivity(di, r)) < 5e-3
      end
    end
  end
end

@testset "ForwardDiff through the analytic straight-segment path" begin
  an = RectangularCoil(csTilted, 0.0, (NW, 1), W, W, 0.0, 0.0, TH; analyticWireSegments = true)
  f = r -> MagneticFieldSystems.sensitivity(an, r)
  r0 = SVector(0.03, -0.02, 0.08)
  J = ForwardDiff.jacobian(f, r0)
  h = 1e-6
  Jfd = hcat([(f(r0 + h * e) - f(r0 - h * e)) / 2h for e in (SVector(1.0, 0, 0), SVector(0, 1.0, 0), SVector(0, 0, 1.0))]...)
  @test relerr(J, Jfd) < 1e-6
end
