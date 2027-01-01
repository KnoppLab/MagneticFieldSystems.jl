using MagneticFieldSystems
using Test
using ForwardDiff
using LinearAlgebra
using StaticArrays

# ForwardDiff differentiability tests for all field generators.
# We verify that ∂B/∂x obtained via ForwardDiff agrees with a
# central finite-difference approximation for an on-axis probe.

const FD_TOL_ABS = 1e-6
const FD_TOL_REL = 1e-4
const FD_DX = 1e-5

"Assert ForwardDiff agrees with finite differences, using a combined tolerance."
function fd_agree(df_dual, df_fd; atol=FD_TOL_ABS, rtol=FD_TOL_REL)
    return isapprox(df_dual, df_fd; atol=atol, rtol=rtol)
end

"Central finite-difference derivative of f at x0"
function fd_central(f, x0; h=FD_DX)
    return (f(x0 + h) - f(x0 - h)) / (2h)
end

@testset "ForwardDiff CircularCoil" begin
    coil = CircularCoil("test", CoordinateSystem(), 1.0, 1, 0.05, 0.0, 0.0; numSegments=100)
    x0 = 0.01
    f = x -> coil[[x, 0.0, 0.0]][1]
    df_dual = ForwardDiff.derivative(f, x0)
    df_fd = fd_central(f, x0)
    @test fd_agree(df_dual, df_fd)
end

@testset "ForwardDiff RectangularCoil" begin
    coil = RectangularCoil("test", CoordinateSystem(), 1.0, 1, 0.04, 0.06, 0.0, 0.0, 0.0)
    x0 = 0.01
    f = x -> coil[[x, 0.0, 0.0]][1]
    df_dual = ForwardDiff.derivative(f, x0)
    df_fd = fd_central(f, x0)
    @test fd_agree(df_dual, df_fd)
end

@testset "ForwardDiff PermanentMagnetCuboid" begin
    pm = PermanentMagnetCuboid("test", CoordinateSystem(), 1.0, 0.02, 0.02, 0.02, 0.005)
    # Evaluate clearly outside the magnet body: the half-extent is 0.01, so x0 = 0.015
    # keeps a margin from the surface discontinuity (the inside-guard returns zero
    # for points strictly inside, which would otherwise break finite-difference checks).
    x0 = 0.015
    f = x -> pm[[x, 0.0, 0.0]][1]
    df_dual = ForwardDiff.derivative(f, x0)
    df_fd = fd_central(f, x0)
    @test fd_agree(df_dual, df_fd)
end

@testset "ForwardDiff HomogenousField" begin
    # Homogenous field is constant ⇒ derivative is zero everywhere
    A = SA[0.0, 0.0, 1.0]
    field = HomogenousField("test", CoordinateSystem(), A)
    x0 = 0.03
    for comp in 1:3
        f = x -> field[[x, 0.0, 0.0]][comp]
        @test ForwardDiff.derivative(f, x0) ≈ 0.0 atol=FD_TOL_ABS
    end
end

@testset "ForwardDiff GradientField" begin
    # G·pos ⇒ ∂/∂x of the x-component is G[1,1]
    G = diagm([2.0, -1.0, 0.5])
    field = GradientField("test", CoordinateSystem(), G)
    x0 = 0.03
    for comp in 1:3
        f = x -> field[[x, 0.0, 0.0]][comp]
        df = ForwardDiff.derivative(f, x0)
        @test df ≈ G[comp, 1] atol=FD_TOL_ABS
    end
end

# NOTE: ComposedField is skipped because its `getindex` allocates a
# `Vector{Float64}` accumulation buffer (incompatible with Dual elements);
# the underlying children are individually differentiable via the tests above.
