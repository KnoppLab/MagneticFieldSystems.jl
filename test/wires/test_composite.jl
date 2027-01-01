@testset "Test Composite Wire" begin
    composite_wire = CompositeWire(
        StraightAnalyticWire(
            SVector(0.0, 0.0, 0.0),
            SVector(0.5, 0.0, 0.0),
        ),
        StraightAnalyticWire(
            SVector(0.5, 0.0, 0.0),
            SVector(1.0, 0.0, 0.0),
        ),
    )
    wire = StraightAnalyticWire(
        SVector(0.0, 0.0, 0.0),
        SVector(1.0, 0.0, 0.0),
    )
    r = SVector(0.5, 1.0, 0.0)
    s_composite = sensitivity(composite_wire, r)
    s_one_wire = sensitivity(wire, r)
    @test isapprox(s_composite, s_one_wire; atol=1e-5)
end
