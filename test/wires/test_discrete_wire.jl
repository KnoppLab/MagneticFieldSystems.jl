@testset "Test Sensitivity for DiscreteWire" begin
    wire = StraightAnalyticWire(
        SVector(-100.0, 0.0, 0.0),
        SVector(100.0, 0.0, 0.0),
    )
    discrete_wire = discretize(wire, 100)
    s = sensitivity(discrete_wire, SVector(1.0, 0.0, 0.0))
    eps = 1e-6
    @test abs(s[1]) < eps
    @test abs(s[2] - 2e-7) < eps
    @test abs(s[3]) < eps
end
