@testset "Test Full Arc Coil" begin
    # full arc should give circular coil
    wire = ArcWireSegment(1.0, 0.0, Float64(2*pi))
    s = sensitivity(wire, SVector(0.0, 0.0, 0.0))
    @test isapprox(s, SVector(0.0, 0.0, 2pi*1e-7), rtol=1e-6)
end

@testset "Partial arc on its axis" begin
    # Biot–Savart by midpoint quadrature as reference
    function biotSavart(rho, t1, t2, p; n = 200_000)
        B = zero(SVector{3,Float64}); dt = (t2 - t1) / n
        for k in 1:n
            t = t1 + (k - 0.5) * dt; s, c = sincos(t)
            R = p - SVector(rho * c, rho * s, 0.0)
            B += cross(SVector(-rho * s, rho * c, 0.0) * dt, R) / norm(R)^3
        end
        1e-7 * B
    end
    for (t1, t2) in ((0.3, 1.9), (-0.7, 0.4), (2.0, 5.5)), z in (0.0, 0.25, -0.6)
        wire = ArcWireSegment(0.8, t1, t2)
        @test isapprox(sensitivity(wire, SVector(0.0, 0.0, z)), biotSavart(0.8, t1, t2, SVector(0.0, 0.0, z)); rtol = 1e-8)
        # continuous with the general form just off the axis
        @test isapprox(sensitivity(wire, SVector(0.0, 0.0, z)), sensitivity(wire, SVector(1e-6, 0.0, z)); rtol = 1e-5)
    end
end

@testset "Full circle against two half circles" begin
  circle = ArcWireSegment(0.01, 0.0, 2π)
  halves = (ArcWireSegment(0.01, 0.3, 0.3 + π), ArcWireSegment(0.01, 0.3 + π, 0.3 + 2π))
  both(r) = sum(sensitivity(h, r) for h in halves)
  for r in (SVector(0.003, 0.002, 0.004), SVector(0.01, 0.0, 0.001), SVector(0.05, -0.03, 0.02), SVector(0.001, 0.002, 0.0), SVector(0.0, 0.0, 0.004))
    @test sensitivity(circle, r) ≈ both(r) rtol = 1e-10
    @test sensitivity(ArcWireSegment(0.01, 2π, 0.0), r) ≈ -both(r) rtol = 1e-10
    @test ForwardDiff.jacobian(q -> sensitivity(circle, q), r) ≈ ForwardDiff.jacobian(both, r) rtol = 1e-9
  end
  # just outside the expansion near the axis
  r = SVector(4e-8, 1e-8, 0.005)
  D = ForwardDiff.jacobian(q -> sensitivity(circle, q), r)
  @test abs(tr(D)) + norm(D - D') < 1e-9 * norm(D)
end
