using MagneticFieldSystems
using Test
using LinearAlgebra
using StaticArrays
using Rotations

@testset "CoordinateSystem Identity" begin
    cs = CoordinateSystem()
    @test cs.R ≈ SA[1 0 0; 0 1 0; 0 0 1]
    @test cs.t ≈ SA[0.0, 0, 0]
    # Callable: identity frame leaves points unchanged
    @test cs(SA[1.0, 2.0, 3.0]) ≈ SA[1.0, 2.0, 3.0]
    # Inverse of identity is identity
    @test inv(cs)(SA[1.0, 2.0, 3.0]) ≈ SA[1.0, 2.0, 3.0]
end

@testset "CoordinateSystem Translation" begin
    cs = CoordinateSystem(SA[3.0, -1.0, 2.0])
    @test cs.R ≈ SA[1 0 0; 0 1 0; 0 0 1]
    @test cs.t ≈ SA[3.0, -1.0, 2.0]
    # local → global: add translation
    @test cs(SA[1.0, 0.0, 0.0]) ≈ SA[4.0, -1.0, 2.0]
    # global → local: subtract translation
    @test inv(cs)(SA[4.0, -1.0, 2.0]) ≈ SA[1.0, 0.0, 0.0]
end

@testset "CoordinateSystem from Axes" begin
    # 90° rotation about z: local x = global y, local y = -global x
    cs = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    @test cs.t ≈ SA[0.0, 0.0, 0.0]
    # Columns of R are the local axes in global coords
    @test cs.R[:,1] ≈ SA[0.0, 1.0, 0.0]
    @test cs.R[:,2] ≈ SA[-1.0, 0.0, 0.0]
    @test cs.R[:,3] ≈ SA[0.0, 0.0, 1.0]
    # Local x-axis (1,0,0) maps to global y (0,1,0)
    @test cs(SA[1.0, 0.0, 0.0]) ≈ SA[0.0, 1.0, 0.0]
    # Local y-axis (0,1,0) maps to global -x (-1,0,0)
    @test cs(SA[0.0, 1.0, 0.0]) ≈ SA[-1.0, 0.0, 0.0]
end

@testset "CoordinateSystem Orthonormalization" begin
    # Non-unit, non-orthogonal inputs — constructor must orthonormalize
    x = SA[2.0, 0.0, 0.0]   # not unit length
    y = SA[1.0, 1.0, 0.0]   # not perpendicular to x
    cs = CoordinateSystem(x, y, SA[0.0, 0.0, 0.0])
    R = SMatrix(cs.R)
    # R must be orthonormal
    @test R * R' ≈ SA[1.0 0 0; 0 1 0; 0 0 1] atol = 1e-12
    @test det(R) ≈ 1.0 atol = 1e-12
    # x was the dominant axis after normalization
    @test cs.R[:,1] ≈ SA[1.0, 0.0, 0.0]
    # y is orthogonalized: z = normalize(cross(x,y)) = (0,0,1)
    # then y_ = cross(z,x) = (0,1,0)
    @test cs.R[:,2] ≈ SA[0.0, 1.0, 0.0]
    @test cs.R[:,3] ≈ SA[0.0, 0.0, 1.0]
end

@testset "CoordinateSystem from Quaternion" begin
    # 90° rotation about z-axis: RotationVec represents axis * angle
    q = QuatRotation(RotationVec(0.0, 0.0, π/2))
    cs = CoordinateSystem(q, SA[1.0, 2.0, 3.0])
    @test cs.t ≈ SA[1.0, 2.0, 3.0]
    # Quarter-turn about z: local x → global y, local y → global -x
    @test cs.R[:,1] ≈ [0.0, 1.0, 0.0] atol = 1e-12
    @test cs.R[:,2] ≈ [-1.0, 0.0, 0.0] atol = 1e-12
    @test cs.R[:,3] ≈ [0.0, 0.0, 1.0] atol = 1e-12
    # Round-trip: QuatRotation(cs) recovers the quaternion rotation
    q2 = QuatRotation(cs)
    @test SMatrix(q2) ≈ SMatrix(q) atol = 1e-12
end

@testset "CoordinateSystem inv" begin
    # Rotation + translation
    cs = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [1.0, 2.0, 3.0])
    cs_inv = inv(cs)
    # inv ∘ cs = identity
    p = SA[5.0, -3.0, 7.0]
    @test cs_inv(cs(p)) ≈ p
    @test cs(cs_inv(p)) ≈ p
    # inv rotation = transpose (R is orthonormal)
    @test SMatrix(cs_inv.R) ≈ SMatrix(cs.R)' atol = 1e-12
    # inv translation = -R' * t
    @test cs_inv.t ≈ -(transpose(cs.R) * cs.t)
end

@testset "CoordinateSystem inv ∘ inv = identity" begin
    cs = CoordinateSystem([0.0, 1.0, 0.0], [1.0, 1.0, 0.0], [2.0, 3.0, 1.0])
    @test inv(inv(cs)) == cs
end

@testset "CoordinateSystem Composition *" begin
    cs_a = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [1.0, 0.0, 0.0])
    cs_b = CoordinateSystem(SA[0.0, 0.0, 2.0])
    # Applying (a * b) to p should equal a(b(p))
    p = SA[3.0, -1.0, 4.0]
    @test (cs_a * cs_b)(p) ≈ cs_a(cs_b(p))
    # Composition with identity is identity
    id = CoordinateSystem()
    @test (id * cs_a)(p) ≈ cs_a(p)
    @test (cs_a * id)(p) ≈ cs_a(p)
    # Inverse composition check: (a*b)⁻¹ = b⁻¹ * a⁻¹
    @test inv(cs_a * cs_b)(p) ≈ inv(cs_b)(inv(cs_a)(p)) atol = 1e-12
end

@testset "CoordinateSystem Backward-compat: basis / center" begin
    cs = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [1.0, 2.0, 3.0])
    # .basis returns R, .center returns t
    @test cs.basis == cs.R
    @test cs.center == cs.t
    # Matrix-like access patterns still work
    @test cs.basis[:,1] ≈ SA[0.0, 1.0, 0.0]
    @test cs.basis[:,2] ≈ SA[-1.0, 0.0, 0.0]
    # vec(basis) works (used in serialization)
    @test vec(SMatrix(cs.basis)) == vec(SMatrix(cs.R))
end

@testset "CoordinateSystem toDict Round-Trip" begin
    cs = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [1.0, 2.0, 3.0])
    d = toDict(cs)
    @test haskey(d, "basis")
    @test haskey(d, "center")
    @test d["center"] ≈ [1.0, 2.0, 3.0]
    # basis is stored as a 9-element vector (column-major)
    @test length(d["basis"]) == 9
    @test d["basis"] == vec(SMatrix(cs.R))
    # Round-trip via Dict constructor
    cs2 = CoordinateSystem(d)
    @test cs2.R ≈ cs.R
    @test cs2.t ≈ cs.t
    @test cs2 == cs
end

@testset "CoordinateSystem Dict Constructor SVD Orthonormalization" begin
    # Simulate legacy data with slight orthonormality drift
    cs = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [1.0, 2.0, 3.0])
    d = toDict(cs)
    # Add small perturbation to the basis
    d["basis"] = d["basis"] .+ 1e-4 * randn(9)
    # Constructor should snap back to nearest orthonormal matrix
    cs2 = CoordinateSystem(d)
    R = SMatrix(cs2.R)
    @test R * R' ≈ SA[1.0 0 0; 0 1 0; 0 0 1] atol = 1e-10
    @test det(R) ≈ 1.0 atol = 1e-10
    # Translation is preserved exactly
    @test cs2.t ≈ [1.0, 2.0, 3.0]
end

@testset "CoordinateSystem Equality" begin
    a = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [1.0, 2.0, 3.0])
    b = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [1.0, 2.0, 3.0])
    c = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [1.0, 2.0, 0.0])
    @test a == b
    @test a != c
end

@testset "CoordinateSystem Type Stability" begin
    cs = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [1.0, 2.0, 3.0])
    p = SA[1.0, 2.0, 3.0]
    # Callable returns SVector{3,Float64}
    @test typeof(cs(p)) <: SVector{3,Float64}
    @test typeof(cs.R) <: RotMatrix{3,Float64,9}
    @test typeof(cs.t) <: SVector{3,Float64}
    # inv returns a CoordinateSystem (not a tuple or other type)
    @test typeof(inv(cs)) == CoordinateSystem
    # inv(cs)(p) returns SVector{3,Float64}
    @test typeof(inv(cs)(p)) <: SVector{3,Float64}
end

@testset "CoordinateSystem 2-arg Constructor" begin
    # CoordinateSystem(x, y) defaults to zero translation
    cs = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0])
    @test cs.t ≈ SA[0.0, 0.0, 0.0]
    @test cs.R[:,1] ≈ SA[0.0, 1.0, 0.0]
    @test cs.R[:,2] ≈ SA[-1.0, 0.0, 0.0]
end

# ---- Orientation utility tests ----------------------------------------------

@testset "quatToOri / oriToQuat Round-Trip" begin
    # Test several rotation vectors
    oris = [
        SA[0.0, 0.0, 0.0],           # identity
        SA[0.1, 0.2, 0.3],           # small rotation
        SA[π/2, 0.0, 0.0],           # 90° about x
        SA[0.0, 0.0, π/2],           # 90° about z
        SA[-0.5, 1.0, -0.8],         # arbitrary
    ]
    for ori in oris
        q = oriToQuat(ori)
        ori2 = quatToOri(q)
        @test ori2 ≈ ori atol = 1e-10
    end
end

@testset "oriToUvw / uvwToOri Round-Trip" begin
    oris = [
        SA[0.0, 0.0, 0.0],
        SA[0.1, 0.2, 0.3],
        SA[π/2, 0.0, 0.0],
        SA[0.0, 0.0, π/2],
        SA[-0.5, 1.0, -0.8],
    ]
    for ori in oris
        u, v, w = oriToUvw(ori)
        # u, v, w must be unit vectors
        @test norm(u) ≈ 1.0
        @test norm(v) ≈ 1.0
        @test norm(w) ≈ 1.0
        # Must be mutually orthogonal
        @test dot(u, v) ≈ 0.0 atol = 1e-12
        @test dot(u, w) ≈ 0.0 atol = 1e-12
        @test dot(v, w) ≈ 0.0 atol = 1e-12
        # Right-handed
        @test cross(u, v) ≈ w atol = 1e-12
        # Round-trip back to ori
        @test uvwToOri(u, v) ≈ ori atol = 1e-10
    end
end

@testset "oriToUvw Batch" begin
    # Batch version: 3×N input → 3×2×N output
    oris = hcat(
        SA[0.1, 0.2, 0.3],
        SA[0.0, 0.0, π/2],
        SA[-0.5, 1.0, -0.8],
    )
    uvw = oriToUvw(oris)
    @test size(uvw) == (3, 2, 3)
    for i in 1:3
        u, v, w = oriToUvw(oris[:,i])
        @test uvw[:,1,i] ≈ u
        @test uvw[:,2,i] ≈ v
    end
end

@testset "uvwToOri Batch" begin
    # Batch version: 3×2×N input → 3×N output
    oris = hcat(
        SA[0.1, 0.2, 0.3],
        SA[0.0, 0.0, π/2],
        SA[-0.5, 1.0, -0.8],
    )
    uvw = oriToUvw(oris)  # generate the (u,v) pairs
    oris2 = uvwToOri(uvw)
    @test size(oris2) == (3, 3)
    for i in 1:3
        @test oris2[:,i] ≈ oris[:,i] atol = 1e-10
    end
end

@testset "QuatRotation(CoordinateSystem)" begin
    cs = CoordinateSystem([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    q = QuatRotation(cs)
    @test q isa QuatRotation
    # Quaternion rotation should match the matrix
    @test SMatrix(q) ≈ SMatrix(cs.R) atol = 1e-12
    # Build a CS from q and compare
    cs2 = CoordinateSystem(q, SA[0.0, 0.0, 0.0])
    @test cs2.R ≈ cs.R atol = 1e-12
end

@testset "nearest_orthonormal" begin
    # Exact orthonormal → unchanged
    Q = SA[1.0 0 0; 0 1 0; 0 0 1.0]
    R = MagneticFieldSystems.nearest_orthonormal(Q)
    @test SMatrix(R) ≈ Q
    # Perturbed → snapped back
    M = Q .+ 1e-5 * SA[0.0 0.01 -0.02; -0.01 0 0.03; 0.02 -0.03 0]
    R2 = MagneticFieldSystems.nearest_orthonormal(M)
    @test SMatrix(R2) * SMatrix(R2)' ≈ SA[1.0 0 0; 0 1 0; 0 0 1.0] atol = 1e-10
    # A scaling matrix — polar decomp gives the rotation part = I
    S = SA[2.0 0 0; 0 1 0; 0 0 0.5]
    R3 = MagneticFieldSystems.nearest_orthonormal(S)
    @test SMatrix(R3) ≈ SA[1.0 0 0; 0 1 0; 0 0 1.0] atol = 1e-10
end
