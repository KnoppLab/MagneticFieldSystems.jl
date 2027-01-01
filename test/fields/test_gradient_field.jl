using MagneticFieldSystems
using Test
using LinearAlgebra
using StaticArrays

@testset "GradientField" begin
    # Linear gradient G·pos
    G = [0.0, 0.0, 1.0]
    f = GradientField("test", CoordinateSystem(), diagm(G))

    # At origin, field is zero
    @test f[[0.0, 0.0, 0.0]] ≈ zeros(3)

    # At (0,0,z) the field is (0,0,z)
    @test f[[0.0, 0.0, 2.5]] ≈ [0.0, 0.0, 2.5]
    @test f[[0.0, 0.0, -3.0]] ≈ [0.0, 0.0, -3.0]

    # Off-axis points: only z-component (identity CoordinateSystem, diagonal gradient)
    @test f[[1.0, 2.0, 1.0]] ≈ [0.0, 0.0, 1.0]
end

@testset "GradientField Multi-Axis" begin
    # Full 3x3 diagonal gradient
    G = [0.1, 0.2, 0.3]
    f = GradientField("test", CoordinateSystem(), diagm(G))

    @test f[[1.0, 0.0, 0.0]] ≈ [0.1, 0.0, 0.0]
    @test f[[0.0, 1.0, 0.0]] ≈ [0.0, 0.2, 0.0]
    @test f[[0.0, 0.0, 1.0]] ≈ [0.0, 0.0, 0.3]
    @test f[[1.0, 2.0, 3.0]] ≈ [0.1, 0.4, 0.9]
end

@testset "GradientField Rotated CoordinateSystem" begin
    # CoordinateSystem rotated 90° about z: local x = global y, local y = -global x
    c = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    G = [1.0, 0.0, 0.0] # gradient along local x
    f = GradientField("test", c, diagm(G))

    # In global coords, local x corresponds to (0,1,0):
    # pos [0,1,0] in global => local pos = [1,0,0] => local field = G·pos = (1,0,0)
    # => global field = basis * (1,0,0) = (0,1,0)
    B = f[[0.0, 1.0, 0.0]]
    @test B ≈ [0.0, 1.0, 0.0]
end
