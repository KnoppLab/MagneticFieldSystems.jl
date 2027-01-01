@testset "RectangularCoil Dict Conversion Tests" begin
    params = Dict(
        "name" => "test_rectangular",
        "type" => "RectangularCoil",
        "center" => [0.0, 0.0, 0.0],
        "basis" => [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
        "sideA" => 2.0,
        "sideB" => 1.0,
        "cornerRadius" => 0.1,
        "length" => 1.0,
        "thickness" => 0.1,
        "windings" => 50,
        "curvature" => 0.0,
        "resistivity" => 1.68e-8,
        "fillFactor" => 0.85,
        "color" => [0.0, 1.0, 0.0, 1.0],
        "current" => 1.0,
        "analyticWireSegments" => false,
    )
    coil = RectangularCoil(params)
    @test params == toDict(coil)
end

@testset "RectangularCoil inner corner radius" begin
    using StaticArrays
    cs = CoordinateSystem(SVector(0, 0, 1.0), SVector(0, 1.0, 0), SVector(0, 0, 0.0))
    coil(; kw...) = RectangularCoil(cs, 1.0, 40, 0.1, 0.1, 0.03, 0.0, 0.02, 0.0; kw...)
    r = SVector(0.02, -0.01, 0.04)
    for analytic in (false, true)
        # inner radius = outer - band: the same windings as concentric ones
        a = coil(; analyticWireSegments = analytic)
        b = coil(; analyticWireSegments = analytic, innerCornerRadius = 0.01)
        @test MagneticFieldSystems.sensitivity(b, r) ≈ MagneticFieldSystems.sensitivity(a, r)
        # rounder inner windings enclose less area: weaker field on the axis
        c = coil(; analyticWireSegments = analytic, innerCornerRadius = 0.02)
        z = SVector(0.0, 0.0, 0.03)
        @test abs(MagneticFieldSystems.sensitivity(c, z)[3]) < abs(MagneticFieldSystems.sensitivity(a, z)[3])
    end
    c = coil(; innerCornerRadius = 0.006)
    @test windingCornerRadius(c, 0.0) ≈ 0.03
    @test windingCornerRadius(c, 0.02) ≈ 0.006
    @test windingCornerRadius(coil(), 0.035) == 0.0
    d = toDict(c)
    @test d["innerCornerRadius"] == 0.006
    @test RectangularCoil(d).innerCornerRadius == 0.006
    @test !haskey(toDict(coil()), "innerCornerRadius")
end
