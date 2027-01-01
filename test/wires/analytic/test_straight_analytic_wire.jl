@testset "Test Straight Analytic Wire Interface" begin
    wire = StraightAnalyticWire(
        SVector(0.0, 0.0, 0.0),
        SVector(1.0, 0.0, 0.0),
    )
    @test MagneticFieldSystems.pos(wire, 0.0) == SVector(0.0, 0.0, 0.0)
    @test MagneticFieldSystems.pos(wire, 1.0) == SVector(1.0, 0.0, 0.0)
    @test_throws DomainError MagneticFieldSystems.pos(wire, -0.1)
    @test_throws DomainError MagneticFieldSystems.pos(wire, 1.1)
end


@testset "Test Straight Analytic Wire Sensitivity" begin
    wire = StraightAnalyticWire(
        SVector(-2.25, +3.1, -1.0),
        SVector(5.0, -5.0, +0.5),
    )
    r = SVector(6.0, 6.0, 6.0)
    s_analytical = sensitivity(wire, r)
    discrete_wire = discretize(wire, 100)
    s_numerical = sensitivity(discrete_wire, r)
    @test isapprox(s_analytical, s_numerical; rtol=1e-2)
end
