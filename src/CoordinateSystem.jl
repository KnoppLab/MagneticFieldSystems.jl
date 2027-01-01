export CoordinateSystem, quatToOri, oriToQuat, oriToUvw, uvwToOri

using Rotations

"""
    CoordinateSystem

A coordinate frame composed of an orthonormal rotation `R` (stored as a
`RotMatrix{3,Float64,9}`) and a translation `t` (stored as an `SVector{3,Float64}`).

The rotation maps local → global directions; the translation is the position
of the local origin in global coordinates.  A point `p` in local coordinates
is transformed to global coordinates by calling the frame:

```julia
cs(p)     # == cs.R * p + cs.t        (local → global)
inv(cs)(p) # == inv(cs.R) * (p - cs.t) (global → local)
```

Rotation-only transforms use the fields directly:

```julia
cs.R * v        # rotate v without translation
inv(cs.R) * v   # inverse rotation without translation
```

Two frames compose via `*`:

```julia
a * b  # == CoordinateSystem(a.R * b.R, a.t + a.R * b.t)
```
"""
struct CoordinateSystem
  R::RotMatrix{3,Float64,9}
  t::SVector{3,Float64}
end

# Deprecated field aliases (keep MMR and other external code working)
Base.getproperty(c::CoordinateSystem, s::Symbol) = s === :basis ? getfield(c, :R) :
                                                     s === :center ? getfield(c, :t) :
                                                     getfield(c, s)
Base.propertynames(c::CoordinateSystem) = (:R, :t, :basis, :center)

function Base.:(==)(a::T, b::T) where {T<:CoordinateSystem}
  return a.R == b.R && a.t == b.t
end

# ---- Constructors -----------------------------------------------------------

"""
    CoordinateSystem(x, y, center)

Build a coordinate frame from two local axes `x`, `y` (need not be unit or
orthogonal) and a translation `center`.  `x` is normalised, `z = x × y` is
computed, and `y` is re-derived as `z × x` so the resulting basis is
right-handed and orthonormal.
"""
function CoordinateSystem(x, y, center)
  x_ = normalize(x)
  z = normalize(cross(x_, y))
  y_ = cross(z, x_)
  R = RotMatrix{3,Float64,9}(hcat(x_, y_, z))
  return CoordinateSystem(R, SVector{3,Float64}(center))
end

CoordinateSystem(x::AbstractVector, y::AbstractVector) = CoordinateSystem(x, y, zeros(3))

CoordinateSystem() = CoordinateSystem(SA[1.0,0,0], SA[0.0,1,0])

CoordinateSystem(center::AbstractVector) = CoordinateSystem(SA[1.0,0,0], SA[0.0,1,0], center)

"""
    CoordinateSystem(q::QuatRotation, center)

Construct a `CoordinateSystem` from a quaternion rotation and a translation.
"""
function CoordinateSystem(q::QuatRotation, center::AbstractVector)
  R = RotMatrix{3,Float64,9}(q)
  return CoordinateSystem(R, SVector{3,Float64}(center))
end

"""
    CoordinateSystem(params::Dict)

Reconstruct a `CoordinateSystem` from a serialised dictionary with keys
`"basis"` (9-element vector, column-major) and `"center"` (3-element vector).

If the stored basis matrix is not exactly orthonormal (e.g. due to numerical
drift in legacy data), the nearest orthonormal matrix is found via an SVD
polar decomposition before constructing the `RotMatrix`.
"""
function CoordinateSystem(params::Dict)
  center = SVector{3,Float64}(params["center"])
  xyz = params["basis"]
  M = reshape(SVector{9,Float64}(xyz...), 3, 3)
  R = nearest_orthonormal(M)
  return CoordinateSystem(R, center)
end

"""
    nearest_orthonormal(M::AbstractMatrix{Float64})

Return the nearest orthonormal 3×3 matrix to `M` (in the Frobenius-norm sense)
via an SVD polar decomposition.
"""
function nearest_orthonormal(M::AbstractMatrix{Float64})
  F = svd(M)
  return RotMatrix{3,Float64,9}(F.U * F.Vt)
end

# ---- Serialization ----------------------------------------------------------

function toDict(c::CoordinateSystem)
  params = Dict{String,Any}()
  params["basis"] = vec(SMatrix(c.R))
  params["center"] = c.t
  return params
end

# ---- Core operations --------------------------------------------------------

"""
    (cs::CoordinateSystem)(p)

Transform a point `p` from local to global coordinates: `cs.R * p + cs.t`.
"""
(cs::CoordinateSystem)(p::AbstractVector) = cs.R * p + cs.t

"""
    Base.inv(cs::CoordinateSystem)

Return the inverse coordinate system, which maps global → local.
The inverse rotation of a `RotMatrix{3}` is its transpose (no matrix solve
needed), and the inverse translation is `-inv(R) * t`.
"""
function Base.inv(cs::CoordinateSystem)
  Rinv = transpose(cs.R)  # RotMatrix{3,Float64,9} — transpose is also orthonormal
  return CoordinateSystem(Rinv, -(Rinv * cs.t))
end

"""
    Base.:*(a::CoordinateSystem, b::CoordinateSystem)

Compose two coordinate frames: applying `a * b` to a point `p` is equivalent
to `a(b(p))`.
"""
function Base.:*(a::CoordinateSystem, b::CoordinateSystem)
  return CoordinateSystem(a.R * b.R, a.t + a.R * b.t)
end

# ---- Quaternion conversions -------------------------------------------------

"""
    Rotations.QuatRotation(c::CoordinateSystem)

Construct a `QuatRotation` from the rotation part of a `CoordinateSystem`.
"""
Rotations.QuatRotation(c::CoordinateSystem) = QuatRotation(c.R)

"""
    quatToOri(q::QuatRotation) -> SVector{3,Float64}

Convert a quaternion to the rotation-vector (axis-angle × ½) representation
`[sx, sy, sz]` via `RotationVec`.
"""
function quatToOri(q::QuatRotation)
  r = RotationVec(q)
  return SA[r.sx, r.sy, r.sz]
end

"""
    oriToQuat(ori::AbstractVector) -> QuatRotation{Float64}

Convert a rotation-vector `[sx, sy, sz]` to a `QuatRotation`.
"""
function oriToQuat(ori::AbstractVector)
  r = RotationVec(ori[1], ori[2], ori[3])
  return QuatRotation(r)
end

"""
    oriToUvw(ori::AbstractVector) -> (u, v, w)

Convert a rotation-vector orientation to the corresponding local unit vectors
`(u, v, w)` (= quaternion applied to the global x, y, z axes).
"""
function oriToUvw(ori::AbstractVector)
  q = oriToQuat(ori)
  u = q * SA[1, 0, 0]
  v = q * SA[0, 1, 0]
  w = q * SA[0, 0, 1]
  return u, v, w
end

"""
    uvwToOri(u, v, w=cross(u, v)) -> SVector{3,Float64}

Convert local unit vectors `(u, v, w)` to a rotation-vector orientation.
"""
function uvwToOri(u::AbstractVector, v::AbstractVector, w::AbstractVector = cross(u, v))
  T = promote_type(eltype(u), eltype(v), eltype(w))
  R = RotMatrix{3,T,9}(hcat(u, v, w))
  q = QuatRotation(R)
  return quatToOri(q)
end

"""
    uvwToOri(uvw::AbstractArray{T,3}) where T

Batch version: `uvw` is a `3 × 2 × N` array of `(u, v)` pairs; returns a
`3 × N` array of orientations.
"""
function uvwToOri(uvw::AbstractArray{T,3}) where {T}
  ori = similar(uvw, 3, size(uvw,3))
  for i = 1:size(ori,2)
    ori[:,i] = uvwToOri(uvw[:,1,i], uvw[:,2,i])
  end
  return ori
end

"""
    oriToUvw(ori::AbstractArray{T,2}) where T

Batch version: `ori` is a `3 × N` array of orientations; returns a `3 × 2 × N`
array of `(u, v)` pairs.
"""
function oriToUvw(ori::AbstractArray{T,2}) where {T}
  uvw = similar(ori, 3, 2, size(ori,2))
  for i = 1:size(ori,2)
    u, v, w = oriToUvw(ori[:,i])
    uvw[:,1,i] = u
    uvw[:,2,i] = v
  end
  return uvw
end
