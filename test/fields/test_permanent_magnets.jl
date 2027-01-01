using MagneticFieldSystems
using MagneticFieldSystems: cuboidTensor, cylinderField, dipoleField
using Test, LinearAlgebra, ForwardDiff, StaticArrays

const _GL = let n = 40
  F = eigen(SymTridiagonal(zeros(n), [i / sqrt(4i^2 - 1) for i in 1:n-1]))
  collect(zip(F.values, 2 .* F.vectors[1, :] .^ 2))
end

# μ₀H of the surface charges J⋅n, by quadrature
charge(r, q) = q * r / (4π * norm(r)^3)

function cuboidByQuadrature(r, J, h)
  sum(begin
    b, c = mod1(a + 1, 3), mod1(a + 2, 3)
    p = SVector{3}(ntuple(k -> k == a ? s * h[a] : k == b ? u * h[b] : v * h[c], 3))
    charge(r - p, s * J[a] * wu * wv * h[b] * h[c])
  end for a in 1:3, s in (1, -1), (u, wu) in _GL, (v, wv) in _GL)
end

function cylinderByQuadrature(r, J, R, L; n = 240)
  sum(begin
    e = SVector(0, cospi(2k / n), sinpi(2k / n))
    ρ = R * (x + 1) / 2
    side = charge(r - SVector(L / 2 * x, 0, 0) - R * e, dot(J, e) * R * 2π / n * w * L / 2)
    ends = sum(charge(r - SVector(s * L / 2, 0, 0) - ρ * e, s * J[1] * ρ * 2π / n * w * R / 2) for s in (1, -1))
    side + ends
  end for k in 1:n, (x, w) in _GL)
end

divCurl(f, r) = (D = ForwardDiff.jacobian(f, r); (abs(tr(D)) + norm(D - D')) / norm(D))

@testset "Cuboid and cylinder against surface charges" begin
  J = SVector(0.7, -0.4, 1.1)
  h = SVector(0.01, 0.006, 0.008)
  # also in the planes of faces, on the extension of edges and inside
  for r in (SVector(0.03, 0.01, -0.005), SVector(0.01, 0.02, 0.008), SVector(0.03, 0.006, 0.008), SVector(-0.03, -0.006, 0.008),
            SVector(0.0, 0.0, 0.0), SVector(0.001, 0.001, 0.002))
    @test cuboidTensor(r, h) * J ≈ cuboidByQuadrature(r, J, h) rtol = 1e-8
    iszero(r) || @test divCurl(q -> cuboidTensor(q, h) * J, r) < 1e-12     # no gradient at the centre
  end
  @test cuboidTensor(SVector(0.0, 0, 0), SVector(1.0, 1, 1)) ≈ -I / 3
  R, L = 0.01, 0.013
  for r in (SVector(0.02, 0.01, -0.005), SVector(0.0, 0.016, 0.004), SVector(0.001, 0.003, 0.002), SVector(0.03, 0.0, 0.0),
            SVector(0.002, 5e-7, 3e-7), SVector(0.02, 1.2e-6, 0.0))
    @test cylinderField(r, J, R, L) ≈ cylinderByQuadrature(r, J, R, L) rtol = 1e-8
    @test divCurl(q -> cylinderField(q, J, R, L), r) < 1e-7
  end
  # both branches near the axis agree
  a, b = (SVector(0.004, s * 1e-4 * R, 0.0) for s in (1 - 1e-7, 1 + 1e-7))
  D(r) = ForwardDiff.jacobian(q -> cylinderField(q, J, R, L), r)
  @test cylinderField(a, J, R, L) ≈ cylinderField(b, J, R, L) rtol = 1e-9
  @test D(a) ≈ D(b) rtol = 1e-6
end

@testset "Permanent magnets" begin
  c = CoordinateSystem(normalize([1.0, 0.4, 0]), normalize([-0.4, 1.0, 0]), [0.01, 0.0, -0.02])
  magnets = (PermanentMagnetCuboid("a", c, 1.2, 0.01, 0.02, 0.006), PermanentMagnetCuboid(c, [0.1, 0.9, -0.5], 0.01, 0.02, 0.006),
             PermanentMagnetSphere(c, [0.1, 0.9, -0.5], 0.005), PermanentMagnetCylinder(c, 1.0, 0.004, 0.01),
             PermanentMagnetCylinder(c, [0, 1.0, 0], 0.004, 0.01; innerRadius = 0.002))
  for m in magnets
    far = c.t + [1.1, 1.3, -0.8]
    @test m[far] ≈ dipoleField(magneticMoment(m), SVector{3}(far) - c.t) rtol = 1e-3
    m2 = AbstractField(toDict(m))
    @test typeof(m2) == typeof(m) && m2.name == m.name && m2[far] ≈ m[far]
    @test isInside(m, c([0.0, 0.003, 0.0])) && !isInside(m, c([0.0, 0.03, 0.0]))
    # the normal component of B is continuous through the end face, or through the pole of the sphere
    x = m isa PermanentMagnetCuboid ? m.length / 2 : m isa PermanentMagnetCylinder ? m.length / 2 : m.radius
    y = m isa PermanentMagnetSphere ? 0.0 : 0.003
    n = c.R[:, 1]
    @test dot(n, m[c([x - 1e-9, y, 0.0])]) ≈ dot(n, m[c([x + 1e-9, y, 0.0])]) rtol = 1e-4
  end
  # the axis of a solid cylinder belongs to the magnet
  @test isInside(magnets[4], c.t) && magnets[4][c.t] ≈ magnets[4][c([0.0, 1e-8, 0.0])]
  # no magnet in the bore of a ring, B = 2/3 J in a sphere
  @test !isInside(magnets[5], c.t)
  @test magnets[3][c.t] ≈ 2 / 3 * c.R * magnets[3].magnetization
  @test_throws ArgumentError PermanentMagnetCylinder(c, 1.0, 0.004, 0.01; innerRadius = 0.005)
end

@testset "Bounding boxes of rotated bodies" begin
  c = CoordinateSystem([cosd(45), sind(45), 0], [-sind(45), cosd(45), 0], [0, 0, 0])
  @test BoundingBox(PermanentMagnetCuboid(c, 1.0, 0.02, 0.02, 0.01)).sideLengths ≈ [0.02 * sqrt(2), 0.02 * sqrt(2), 0.01]
  coil = RectangularCoil(CoordinateSystem(), 1.0, 1, 0.02, 0.06, 0.0, 0.0, 0.0)
  p = getGlobalWire(coil).positions
  @test BoundingBox(coil).sideLengths ≈ vec(maximum(p; dims = 2) - minimum(p; dims = 2)) atol = 1e-3
end

@testset "Force and torque" begin
  place(r) = CoordinateSystem([1.0, 0, 0], [0, 1.0, 0], r)
  a = PermanentMagnetSphere(place([0.0, 0, 0]), 1.0, 0.005)
  b = PermanentMagnetSphere(place([0.03, 0, 0]), 1.0, 0.004)
  m1, m2 = norm(magneticMoment(a)), norm(magneticMoment(b))
  @test force(b, a) ≈ [-6e-7 * m1 * m2 / 0.03^4, 0, 0]         # attraction of two dipoles in line
  # action and reaction between different bodies, and the torques about a common point
  magnet = PermanentMagnetCylinder(CoordinateSystem(normalize([1, 0.3, 0.2]), normalize([-0.3, 1, 0]), [0.02, 0.01, 0.0]), [1.0, 0.4, 0], 0.004, 0.008)
  cube = PermanentMagnetCuboid(place([0.0, 0, 0]), [0.3, 1.0, 0.2], 0.01, 0.012, 0.008)
  coil = CircularCoil(place([-0.01, 0.0, 0.0]), 2.0, 50, 0.015, 0.004, 0.002; numSegments = 20000)
  for (p, q) in ((magnet, cube), (magnet, coil), (cube, coil))
    @test force(p, q) ≈ -force(q, p) rtol = 2e-3
    o = [0.01, -0.02, 0.005]
    @test torque(p, q; about = o) ≈ -torque(q, p; about = o) rtol = 3e-3
  end
  # A long bar beside a short magnet: the refinement follows the length of the bar.
  bar = PermanentMagnetCuboid(place([0.0, 0.02, 0.01]), [0.5, 0.8, 0.1], 0.006, 0.006, 0.12)
  @test force(bar, cube) ≈ -force(cube, bar) rtol = 3e-3
  @test torque(bar, cube; about = [0, 0, 0]) ≈ -torque(cube, bar; about = [0, 0, 0]) rtol = 3e-3
  overlapping = PermanentMagnetCuboid(place([0.004, 0.0, 0.0]), 1.0, 0.01, 0.012, 0.008)
  @test_logs (:warn, r"almost touch or overlap") force(overlapping, cube)
  # in a uniform field there is no force, and the torque is m × B
  B = [0.0, 0.0, 0.1]
  @test norm(force(magnet, HomogenousField(B))) < 1e-12
  @test torque(magnet, HomogenousField(B)) ≈ cross(magneticMoment(magnet), SVector{3}(B))
end

@testset "Magnets bounded by triangles" begin
  c = CoordinateSystem(normalize([1.0, 0.4, 0]), normalize([-0.4, 1.0, 0]), [0.01, 0.0, -0.02])
  J = [0.1, 0.9, -0.5]
  V = [SVector(x, y, z) for x in (-0.005, 0.005) for y in (-0.01, 0.01) for z in (-0.003, 0.003)]
  F = [(1, 2, 4), (1, 4, 3), (5, 7, 8), (5, 8, 6), (1, 5, 6), (1, 6, 2), (3, 4, 8), (3, 8, 7), (1, 3, 7), (1, 7, 5), (2, 6, 8), (2, 8, 4)]
  box = PermanentMagnetMesh("box", c, J, V, F)
  cuboid = PermanentMagnetCuboid(c, J, 0.01, 0.02, 0.006)
  @test magneticMoment(box) ≈ magneticMoment(cuboid)
  @test BoundingBox(box).sideLengths ≈ BoundingBox(cuboid).sideLengths
  # outside, inside, above the diagonal of a side, in the plane of a side
  for p in ([0.02, 0.01, 0.0], [0.001, 0.002, 0.001], [0.006, 0.0, 0.0], [0.005, 0.02, 0.001], [-0.004, 0.009, -0.002])
    r = c(p)
    @test box[r] ≈ cuboid[r] rtol = 1e-11
    @test fieldJacobian(box, r) ≈ fieldJacobian(cuboid, r) rtol = 1e-10
    @test isInside(box, r) == isInside(cuboid, r)
  end
  # on a side, also on its diagonal, the field is the one just outside
  for y in (0.0, 0.004)
    @test box[c([0.005, y, y * 0.3])] ≈ cuboid[c([0.005 + 1e-10, y, y * 0.3])] rtol = 1e-6
  end
  # other ways to give the same body: inverted triangles, matrices, a list of triangles, a mesh of GeometryBasics
  q = c([0.012, 0.003, 0.004])
  inverted = [(a, c, b) for (a, b, c) in F]
  GB = CairoMakie.Makie.GeometryBasics
  geometry = GB.Mesh([GB.Point3f(1000v) for v in V], [GB.TriangleFace{Int}(f...) for f in F])
  for other in (PermanentMagnetMesh(c, J, V, inverted), PermanentMagnetMesh(c, J, reduce(hcat, V), stack(F)),
                PermanentMagnetMesh(c, J, [V[collect(f)] for f in F]), PermanentMagnetMesh(c, J, geometry; scale = 1e-3),
                AbstractField(toDict(box)))
    @test length(other.vertices) == 8
    @test other[q] ≈ box[q] rtol = 1e-6
  end
  @test_throws ArgumentError PermanentMagnetMesh(c, J, V, F[2:end])
  @test_throws ArgumentError PermanentMagnetMesh(c, J, V, [inverted[1]; F[2:end]])
  @test_throws ArgumentError PermanentMagnetMesh(c, J, V, [(1, 2, 9); F[2:end]])
  magnet = PermanentMagnetCylinder(CoordinateSystem([0.0, 0, 1], [1.0, 0, 0], [0.03, 0.01, 0.0]), [1.0, 0.4, 0], 0.004, 0.008)
  o = [0.0, 0.01, 0.0]
  @test force(box, magnet) ≈ force(cuboid, magnet) rtol = 1e-4
  @test torque(box, magnet; about = o) ≈ torque(cuboid, magnet; about = o) rtol = 1e-4
  @test force(magnet, box) ≈ -force(box, magnet) rtol = 2e-3
  fig = Figure()
  @test plot(fig, box) isa Axis3
end
