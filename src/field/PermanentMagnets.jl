export AbstractPermanentMagnet, PermanentMagnetCuboid, PermanentMagnetSphere, PermanentMagnetCylinder,
       magneticMoment, isInside

"""
Uniformly magnetized body. Its field is exact, inside as well: there B = μ₀H + J with the
polarization J. See [`PermanentMagnetCuboid`](@ref), [`PermanentMagnetSphere`](@ref),
[`PermanentMagnetCylinder`](@ref) and, for any other shape, [`PermanentMagnetMesh`](@ref).
"""
abstract type AbstractPermanentMagnet <: AbstractField end

# A number is the polarization along u, a vector has the components along u, v, w.
_polarization(J::Real) = SVector{3,Float64}(J, 0, 0)
_polarization(J::AbstractVector) = SVector{3,Float64}(J)

"""
    PermanentMagnetCuboid([name,] c, magnetization, length, width, height)

Cuboid magnet with the edges `length`, `width` and `height` along the three axes of the coordinate
system `c`, centred at its origin. `magnetization` is the magnetic polarization J = μ₀M in tesla, for
a hard magnet about its remanence: a number for the direction `u`, or a vector with the components
along `u`, `v` and `w`.
"""
struct PermanentMagnetCuboid <: AbstractPermanentMagnet
  name::String
  c::CoordinateSystem
  magnetization::SVector{3,Float64}
  length::Float64
  width::Float64
  height::Float64
  PermanentMagnetCuboid(name::Union{String,Nothing}, c::CoordinateSystem, magnetization, length, width, height) =
    new(newFieldName(PermanentMagnetCuboid, name), c, _polarization(magnetization), length, width, height)
end

"""
    PermanentMagnetSphere([name,] c, magnetization, radius)

Spherical magnet. Outside, its field is the one of a dipole at the centre. `magnetization` [T] is
as for [`PermanentMagnetCuboid`](@ref).
"""
struct PermanentMagnetSphere <: AbstractPermanentMagnet
  name::String
  c::CoordinateSystem
  magnetization::SVector{3,Float64}
  radius::Float64
  PermanentMagnetSphere(name::Union{String,Nothing}, c::CoordinateSystem, magnetization, radius) =
    new(newFieldName(PermanentMagnetSphere, name), c, _polarization(magnetization), radius)
end

"""
    PermanentMagnetCylinder([name,] c, magnetization, radius, length; innerRadius = 0)

Cylindrical magnet around the `u` axis of `c`, or a ring for an `innerRadius` above zero.
`magnetization` [T] is as for [`PermanentMagnetCuboid`](@ref): a number magnetizes along the axis,
`[0, J, 0]` across it.
"""
struct PermanentMagnetCylinder <: AbstractPermanentMagnet
  name::String
  c::CoordinateSystem
  magnetization::SVector{3,Float64}
  radius::Float64
  length::Float64
  innerRadius::Float64
  function PermanentMagnetCylinder(name::Union{String,Nothing}, c::CoordinateSystem, magnetization, radius, length; innerRadius = 0.0)
    0 <= innerRadius < radius || throw(ArgumentError("innerRadius must lie between 0 and radius"))
    new(newFieldName(PermanentMagnetCylinder, name), c, _polarization(magnetization), radius, length, innerRadius)
  end
end

for T in (:PermanentMagnetCuboid, :PermanentMagnetSphere, :PermanentMagnetCylinder)
  @eval $T(c::CoordinateSystem, args...; kargs...) = $T(nothing, c, args...; kargs...)
end

volume(m::PermanentMagnetCuboid) = m.length * m.width * m.height
volume(m::PermanentMagnetSphere) = 4π / 3 * m.radius^3
volume(m::PermanentMagnetCylinder) = π * (m.radius^2 - m.innerRadius^2) * m.length

"""
    magneticMoment(magnet) -> SVector{3} [A m²]

Magnetic moment of a permanent magnet in global coordinates.
"""
magneticMoment(m::AbstractPermanentMagnet) = m.c.R * m.magnetization * volume(m) / μ₀

"""
    isInside(magnet, pos) -> Bool

Whether `pos` lies inside the body, its surface excluded.
"""
isInside(m::AbstractPermanentMagnet, pos::AbstractVector) = _inside(m, inv(m.c)(SVector{3}(pos)))

_inside(m::PermanentMagnetCuboid, p) = abs(p[1]) < m.length / 2 && abs(p[2]) < m.width / 2 && abs(p[3]) < m.height / 2
_inside(m::PermanentMagnetSphere, p) = dot(p, p) < m.radius^2
function _inside(m::PermanentMagnetCylinder, p)
  ρ2 = p[2]^2 + p[3]^2
  return abs(p[1]) < m.length / 2 && ρ2 < m.radius^2 && (iszero(m.innerRadius) || ρ2 > m.innerRadius^2)
end

# μ₀H in the magnet's own axes
_localH(m::PermanentMagnetCuboid, p) = cuboidTensor(p, SVector(m.length, m.width, m.height) / 2) * m.magnetization
_localH(m::PermanentMagnetSphere, p) =
  _inside(m, p) ? -m.magnetization / 3 * one(eltype(p)) : dipoleField(m.magnetization * volume(m) / μ₀, p)
function _localH(m::PermanentMagnetCylinder, p)
  H = cylinderField(p, m.magnetization, m.radius, m.length)
  return m.innerRadius > 0 ? H - cylinderField(p, m.magnetization, m.innerRadius, m.length) : H
end

function Base.getindex(m::AbstractPermanentMagnet, pos::AbstractVector)
  p = inv(m.c)(SVector{3}(pos))
  B = _localH(m, p)
  return m.c.R * (_inside(m, p) ? B + m.magnetization : B)
end

# Global box around a body with the given extents along its own axes.
_rotatedBox(c::CoordinateSystem, extent) = BoundingBox(SVector{3,Float64}(abs.(c.R) * SVector{3}(extent)), c.t)

BoundingBox(m::PermanentMagnetCuboid) = _rotatedBox(m.c, (m.length, m.width, m.height))
BoundingBox(m::PermanentMagnetSphere) = BoundingBox(SVector{3}(2m.radius, 2m.radius, 2m.radius), m.c.t)
BoundingBox(m::PermanentMagnetCylinder) = _rotatedBox(m.c, (m.length, 2m.radius, 2m.radius))

_sizes(::Type{PermanentMagnetCuboid}) = (:length, :width, :height)
_sizes(::Type{PermanentMagnetSphere}) = (:radius,)
_sizes(::Type{PermanentMagnetCylinder}) = (:radius, :length, :innerRadius)

function toDict(m::AbstractPermanentMagnet)
  params = invoke(toDict, Tuple{AbstractField}, m)
  params["type"] = string(nameof(typeof(m)))
  params["name"] = m.name
  J = m.magnetization
  params["magnetization"] = iszero(J[2]) && iszero(J[3]) ? J[1] : Vector(J)
  for s in _sizes(typeof(m))
    params[string(s)] = getfield(m, s)
  end
  return params
end

PermanentMagnetCuboid(p::Dict) =
  PermanentMagnetCuboid(p["name"], CoordinateSystem(p), p["magnetization"], p["length"], p["width"], p["height"])
PermanentMagnetSphere(p::Dict) = PermanentMagnetSphere(p["name"], CoordinateSystem(p), p["magnetization"], p["radius"])
PermanentMagnetCylinder(p::Dict) =
  PermanentMagnetCylinder(p["name"], CoordinateSystem(p), p["magnetization"], p["radius"], p["length"];
                          innerRadius = get(p, "innerRadius", 0.0))
