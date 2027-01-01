export PermanentMagnetMesh

# A triangle with the surface charge σ = J⋅n, and its corners in counterclockwise order seen from
# outside.
struct _ChargedTriangle
  a::SVector{3,Float64}
  b::SVector{3,Float64}
  c::SVector{3,Float64}
  σ::Float64
  σn::SVector{3,Float64}
end

# The line charge of an edge, summed over the triangles that meet there.
struct _ChargedEdge
  a::SVector{3,Float64}
  b::SVector{3,Float64}
  length::Float64
  weight::SVector{3,Float64}
end

"""
    PermanentMagnetMesh([name,] c, magnetization, vertices, faces; scale = 1)
    PermanentMagnetMesh([name,] c, magnetization, triangles; scale = 1)

Magnet of any shape, bounded by triangles. `vertices` are the corners in the coordinate system `c`,
and `faces` the three indices of each triangle; both are lists, or matrices with three rows.
Instead, the triangles can be given directly, each as three points. A mesh read from an STL file by
MeshIO.jl is such a list. All coordinates are multiplied by `scale`, `1e-3` for a file in
millimetres. `magnetization` [T] is as for [`PermanentMagnetCuboid`](@ref).

The triangles must enclose a volume without gaps, all in the same sense of rotation. The field is
exact for the given triangles; on the surface it is the one just outside. The time to compute it
grows with their number.
"""
struct PermanentMagnetMesh <: AbstractPermanentMagnet
  name::String
  c::CoordinateSystem
  magnetization::SVector{3,Float64}
  vertices::Vector{SVector{3,Float64}}
  faces::Vector{SVector{3,Int}}
  # derived from the fields above
  triangles::Vector{_ChargedTriangle}
  edges::Vector{_ChargedEdge}
  lower::SVector{3,Float64}
  upper::SVector{3,Float64}

  function PermanentMagnetMesh(name::Union{String,Nothing}, c::CoordinateSystem, magnetization, vertices, faces; scale = 1)
    J = _polarization(magnetization)
    V = [SVector{3,Float64}(v) * scale for v in _points(vertices)]
    F = [SVector{3,Int}(f) for f in _points(faces)]
    all(f -> all(in(eachindex(V)), f), F) || throw(ArgumentError("faces refer to vertices that do not exist"))
    _checkClosed(F)
    vol = _meshVolume(V, F)
    iszero(vol) && throw(ArgumentError("the triangles enclose no volume"))
    vol < 0 && (F = [SVector(f[1], f[3], f[2]) for f in F])
    used = V[reduce(vcat, F)]
    lower, upper = reduce((p, q) -> min.(p, q), used), reduce((p, q) -> max.(p, q), used)
    triangles, edges = _surfaceCharges(V, F, J)
    new(newFieldName(PermanentMagnetMesh, name), c, J, V, F, triangles, edges, lower, upper)
  end
end

function PermanentMagnetMesh(name::Union{String,Nothing}, c::CoordinateSystem, magnetization, triangles; kargs...)
  vertices = SVector{3,Float64}[]
  index = Dict{SVector{3,Float64},Int}()
  number(p) = get!(index, SVector{3,Float64}(p[1], p[2], p[3]) .+ 0.0) do      # + 0.0 turns -0.0 into 0.0
    push!(vertices, SVector{3,Float64}(p[1], p[2], p[3]))
    length(vertices)
  end
  faces = [SVector(number(t[1]), number(t[2]), number(t[3])) for t in triangles]
  return PermanentMagnetMesh(name, c, magnetization, vertices, filter(allunique, faces); kargs...)
end
PermanentMagnetMesh(c::CoordinateSystem, args...; kargs...) = PermanentMagnetMesh(nothing, c, args...; kargs...)

_points(M::AbstractMatrix) = eachcol(M)
_points(list) = list

_faceEdges(f) = ((f[1], f[2]), (f[2], f[3]), (f[3], f[1]))

# In a closed surface with one sense of rotation, every edge is passed as often in one direction as
# in the other.
function _checkClosed(faces)
  passes = Dict{Tuple{Int,Int},Int}()          # forward minus backward
  touching = Dict{Tuple{Int,Int},Int}()
  for f in faces, (i, j) in _faceEdges(f)
    key = minmax(i, j)
    passes[key] = get(passes, key, 0) + (i < j ? 1 : -1)
    touching[key] = get(touching, key, 0) + 1
  end
  isempty(faces) && throw(ArgumentError("the mesh has no triangles"))
  any(isodd, values(touching)) && throw(ArgumentError("the mesh has gaps: $(count(isodd, values(touching))) edges belong to an odd number of triangles"))
  all(iszero, values(passes)) || throw(ArgumentError("the triangles do not all have the same sense of rotation"))
  return
end

_meshVolume(V, F) = sum(dot(V[f[1]] - V[F[1][1]], cross(V[f[2]] - V[F[1][1]], V[f[3]] - V[F[1][1]])) for f in F) / 6

function _surfaceCharges(V, F, J)
  triangles = _ChargedTriangle[]
  weights = Dict{Tuple{Int,Int},SVector{3,Float64}}()
  for f in F
    a, b, c = V[f[1]], V[f[2]], V[f[3]]
    N = cross(b - a, c - a)
    n = iszero(N) ? N : normalize(N)           # triangles without area carry no charge
    σ = dot(J, n)
    push!(triangles, _ChargedTriangle(a, b, c, σ, σ * n))
    for (i, j) in _faceEdges(f)
      i == j && continue
      key = minmax(i, j)
      outwards = cross(normalize(V[j] - V[i]), n)
      weights[key] = get(weights, key, zero(a)) + σ * outwards
    end
  end
  # The edges between triangles of one plane cancel. They must not be evaluated, because the field of
  # an edge is infinite on it, which a point on a flat side can hit.
  edges = [_ChargedEdge(V[i], V[j], norm(V[j] - V[i]), w) for ((i, j), w) in sort!(collect(weights); by = first)
           if norm(w) > 1e-12 * norm(J)]
  return triangles, edges
end

# Solid angle of a triangle as seen from the point, positive from outside (van Oosterom and Strackee,
# IEEE Trans. Biomed. Eng. 30, 125, 1983). Points in the plane of the triangle count as outside.
function _solidAngle(t::_ChargedTriangle, r)
  a, b, c = t.a - r, t.b - r, t.c - r
  A, B, C = norm(a), norm(b), norm(c)
  s = A * B * C
  y = dot(a, cross(b, c))
  x = s + dot(a, b) * C + dot(a, c) * B + dot(b, c) * A
  tol = 1e-14 * s
  if abs(y) <= tol
    y -= 2tol
    abs(x) <= 1e-12 * s && (x = zero(x))       # on an edge: half the angle on either side
  end
  return -2 * atan(y, x)
end

# μ₀H in the magnet's own axes, and whether the point is inside
function _meshField(m::PermanentMagnetMesh, p)
  nearby = all(m.lower .<= p .<= m.upper)
  H = zero(p) / one(eltype(p))
  Ω = zero(eltype(H))
  for t in m.triangles
    iszero(t.σ) && !nearby && continue
    ω = _solidAngle(t, p)
    Ω += ω
    H += ω * t.σn
  end
  for e in m.edges
    H += 2 * atanh(e.length / (norm(p - e.a) + norm(p - e.b))) * e.weight
  end
  # From inside, the whole surface is seen from behind: the angles add up to -4π.
  return H / 4π, nearby && Ω < -2π
end

_inside(m::PermanentMagnetMesh, p) =
  all(m.lower .<= p .<= m.upper) && sum(t -> _solidAngle(t, p), m.triangles) < -2π

function Base.getindex(m::PermanentMagnetMesh, pos::AbstractVector)
  H, inside = _meshField(m, inv(m.c)(SVector{3}(pos)))
  return m.c.R * (inside ? H + m.magnetization : H)
end

volume(m::PermanentMagnetMesh) = _meshVolume(m.vertices, m.faces)

function BoundingBox(m::PermanentMagnetMesh)
  P = [SVector{3,Float64}(m.c(m.vertices[i])) for f in m.faces for i in f]
  lo, hi = reduce((p, q) -> min.(p, q), P), reduce((p, q) -> max.(p, q), P)
  return BoundingBox(hi - lo, (lo + hi) / 2)
end

_sizes(::Type{PermanentMagnetMesh}) = ()

function toDict(m::PermanentMagnetMesh)
  params = invoke(toDict, Tuple{AbstractPermanentMagnet}, m)
  params["vertices"] = Vector.(m.vertices)
  params["faces"] = Vector.(m.faces)
  return params
end

PermanentMagnetMesh(p::Dict) = PermanentMagnetMesh(p["name"], CoordinateSystem(p), p["magnetization"], p["vertices"], p["faces"])
