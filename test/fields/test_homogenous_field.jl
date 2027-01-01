using MagneticFieldSystems
using Test
using LinearAlgebra
using StaticArrays

@testset "HomogenousField" begin
    A = [0.0, 0.0, 1.0]
    f = HomogenousField("test", CoordinateSystem(), A)

    # Field is constant and equals A in global coords (identity CoordinateSystem)
    @test f[[0.0, 0.0, 0.0]] ≈ A
    @test f[[1.0, 2.0, 3.0]] ≈ A
    @test f[[-5.0, 3.0, -1.0]] ≈ A

    # All three components are present (vector field, not scalar)
    @test length(f[[0.0, 0.0, 0.0]]) == 3
end

@testset "HomogenousField Rotated CoordinateSystem" begin
    # CoordinateSystem rotated 90° about z: local x = global y, local y = -global x
    c = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    A_local = [1.0, 0.0, 0.0] # local x direction
    f = HomogenousField("test", c, A_local)

    # In global coords, local x = (0,1,0), so field should be (0,1,0) globally
    B = f[[0.0, 0.0, 0.0]]
    @test B ≈ [0.0, 1.0, 0.0]
end
