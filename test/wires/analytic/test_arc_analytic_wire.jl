@testset "Test Arc Analytic Wire Interface" begin
    c = CoordinateSystem([1., 0., 0.], [0., 1., 0.], [0., 0., 0.])
    wire = ArcAnalyticWire(c, 1.0, 0.0, Float64(pi))
    @test MagneticFieldSystems.pos(wire, 0.0) ≈ SVector(1.0, 0.0, 0.0)
    @test MagneticFieldSystems.pos(wire, 1.0) ≈ SVector(-1.0, 0.0, 0.0)
    shifted = ArcAnalyticWire(CoordinateSystem([1., 0., 0.], [0., 1., 0.], [5., 6., 7.]), 2.0, 0.0, Float64(pi))
    @test MagneticFieldSystems.tangent(shifted, 0.0) ≈ SVector(0.0, 2.0, 0.0)
    @test_throws DomainError MagneticFieldSystems.pos(wire, -0.1)
    @test_throws DomainError MagneticFieldSystems.pos(wire, 1.1)
end


@testset "Test Arc Analytic Wire Sensitivity" begin
    c = CoordinateSystem([1., 0., 0.], [0., 1., 0.], [0., 0., 0.])
    wire = ArcAnalyticWire(c, 1.0, 0.0, Float64(pi))
    r = SVector(0.0, 0.0, 0.0)
    s_analytical = sensitivity(wire, r)
    discrete_wire = discretize(wire, 100)
    s_numerical = sensitivity(discrete_wire, r)
    @test isapprox(s_analytical, s_numerical; rtol=1e-2)
end
