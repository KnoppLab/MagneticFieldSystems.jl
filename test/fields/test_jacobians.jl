using MagneticFieldSystems
using Test
using ForwardDiff
using LinearAlgebra
using StaticArrays

# Spatial derivatives of fields and sensitivities against central finite differences.

const csTiltedJ = CoordinateSystem(normalize(SVector(0.3, -0.2, 1.0)), normalize(SVector(0.0, 1.0, 0.2)),
                                   SVector(0.01, -0.02, 0.005))
const r0J = SVector(0.03, -0.02, 0.08)
const unitsJ = (SVector(1.0, 0, 0), SVector(0, 1.0, 0), SVector(0, 0, 1.0))

fdJacobian(f, r; h = 1e-6) = hcat([(f(r + h * e) - f(r - h * e)) / 2h for e in unitsJ]...)
relerrJ(a, b) = norm(a - b) / norm(b)

@testset "fieldJacobian and gradient of analytic coils" begin
  coils = (
    CircularCoil(csTiltedJ, 2.0, (5, 2), 0.05, 0.01, 0.01; analyticWireSegments = true),
    RectangularCoil(csTiltedJ, 2.0, (4, 1), 0.08, 0.05, 0.01, 0.0, 0.004; analyticWireSegments = true),
    RectangularCoil(csTiltedJ, 2.0, (4, 1), 0.08, 0.05, 0.0, 0.0, 0.004, 0.06; analyticWireSegments = true),
  )
  for c in coils
    J = fieldJacobian(c, r0J)
    @test J isa SMatrix{3,3}
    @test relerrJ(J, fdJacobian(r -> SVector{3}(c[r]), r0J)) < 1e-6
    @test gradient(c, Vector(r0J)) ≈ diag(J)
    @test abs(tr(J)) < 1e-8 * norm(J)   # ∇·B = 0
  end
end

@testset "rx/txSensitivityJacobians" begin
  tx = CircularCoil(csTiltedJ, 0.0, 10, 0.06, 0.0, 0.0; analyticWireSegments = true)
  rx = [RectangularCoil(CoordinateSystem(SVector(0, 0, 1.0), SVector(0, 1.0, 0), SVector(x, 0.0, 0.0)),
                        0.0, (3, 1), 0.05, 0.05, 0.0, 0.0, 0.002; analyticWireSegments = true) for x in (-0.03, 0.03)]
  fs = MagneticFieldSystem(ComposedField(vcat([tx], rx)), CurrentSource([[tx]]),
                           InductiveReceiver([[rx[1]], [rx[2], rx[1]]]; factors = [[1.0], [1.0, -0.5]]))
  for (S, J) in ((rxSensitivities, rxSensitivityJacobians), (txSensitivities, txSensitivityJacobians))
    Jc = J(fs, r0J)
    n = size(S(fs, r0J), 2)
    @test size(Jc) == (3, 3, n)
    for c in 1:n
      @test relerrJ(Jc[:, :, c], fdJacobian(r -> SVector{3}(S(fs, r)[:, c]), r0J)) < 1e-6
    end
  end
end

@testset "Jacobian of a sum of fields" begin
    a = CircularCoil("a", CoordinateSystem([1,0,0], [0,1,0], [-0.02,0,0]), 1.0, 10, 0.05, 0.0, 0.0)
    b = CircularCoil("b", CoordinateSystem([1,0,0], [0,1,0], [0.02,0,0]), 1.0, 10, 0.05, 0.0, 0.0)
    r = [0.005, 0.01, -0.003]
    @test fieldJacobian(a + b, r) ≈ fieldJacobian(a, r) + fieldJacobian(b, r)
end

@testset "Jacobian on coil axes and wire extensions" begin
    # on the axis of a coil ∇·B = 0 requires transverse derivatives of −½ ∂Bx/∂x
    c = CircularCoil(CoordinateSystem(), 1.0, 1, 0.1, 0.0, 0.0; analyticWireSegments = true)
    for x in (0.03, -0.08)
        J = fieldJacobian(c, [x, 0.0, 0.0])
        dBdx = -3 * 4π * 1e-7 * 0.1^2 * x / (2 * (0.1^2 + x^2)^(5 / 2))
        @test J ≈ Diagonal([dBdx, -dBdx / 2, -dBdx / 2])
    end
    # general formula and expansion agree where they meet, in the field and its derivatives
    arc = ArcWireSegment(0.8, 0.3, 1.9)
    general(p) = MagneticFieldSystems.sensitivityOffAxis(arc, MagneticFieldSystems.CylindricalFromCartesian()(p))
    near(p) = MagneticFieldSystems.sensitivityNearAxis(arc, p)
    p = SVector(2e-6, 1.3e-6, 0.25)
    @test near(p) ≈ general(p) rtol = 1e-9
    @test ForwardDiff.jacobian(near, p) ≈ ForwardDiff.jacobian(general, p) rtol = 1e-4
    # a straight wire seen from its extension: no field, but a field gradient
    w = StraightAnalyticWire(SVector(0.0, 0, 0), SVector(1.0, 0, 0))
    for x in (-0.5, 2.0)
        r = SVector(x, 0.0, 0.0)
        g = 1e-7 * abs(1 / x^2 - 1 / (x - 1)^2) / 2
        for f in (q -> sensitivity(w, q), q -> sensitivity(CompositeWire(w), q))
            J = ForwardDiff.jacobian(f, r)
            @test iszero(f(r)) && J[3, 2] ≈ g && J[2, 3] ≈ -g
        end
    end
end
