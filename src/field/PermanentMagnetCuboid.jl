export PermanentMagnetCuboid

mutable struct PermanentMagnetCuboid <: AbstractPermanentMagnet
  name::String
  c::CoordinateSystem
  magnetization::Float64
  length::Float64
  width::Float64
  height::Float64
  discretization::Float64
  positions::Matrix{Float64}
  dV::Float64
end

"""
    PermanentMagnetCuboid(name, c, magnetization, length, width, height, discretization=0.002)

Cuboid with the uniform magnetization `magnetization` [T] (remanence) along the `u` axis of `c`.
`length`, `width` and `height` are the edges along the three axes. `discretization` is the target edge length
(in meters) of the cubic cells used for the dipole-grid approximation. The actual
number of cells per dimension is chosen so that each cell is approximately cubic.
The grid is computed once at construction time and cached.
"""
function PermanentMagnetCuboid(name::String, c::CoordinateSystem, magnetization::Real,
                               length::Real, width::Real, height::Real,
                               discretization::Real=0.002)
  c = PermanentMagnetCuboid(name, c, Float64(magnetization), Float64(length),
                           Float64(width), Float64(height), Float64(discretization),
                           zeros(1,1), 0.0)
  _initGrid(c)
  return c
end

function toDict(c::PermanentMagnetCuboid)
  params = invoke(toDict, Tuple{DipoleGridSource}, c)
  params["type"] = "PermanentMagnetCuboid"
  params["name"] = c.name
  params["width"] = c.width
  params["length"] = c.length
  params["height"] = c.height
  params["magnetization"] = c.magnetization
  params["discretization"] = c.discretization
  return params
end

function PermanentMagnetCuboid(params::Dict)
  name = params["name"]
  c = CoordinateSystem(params)
  magnetization = params["magnetization"]
  width = params["width"]
  length = params["length"]
  height = params["height"]
  discretization = get(params, "discretization", 0.002)
  return PermanentMagnetCuboid(name,c,magnetization,length,width,height,discretization)
end

BoundingBox(c::PermanentMagnetCuboid) = BoundingBox(abs.(c.c.R * [c.length, c.width, c.height]), c.c.t)

"""
    isInside(c::PermanentMagnetCuboid, pos) -> Bool

Return `true` if `pos` (in global coordinates) lies strictly inside the cuboid
body. The test is performed in local coordinates against the half-extents
`(length/2, width/2, height/2)`. A small numerical tolerance is subtracted
from the half-extents so that evaluation points exactly on the boundary (e.g.
`x == length/2`) are treated as *outside*, which keeps on-surface and
just-outside plots well behaved.
"""
function isInside(c::PermanentMagnetCuboid, pos::AbstractVector)
  p = inv(c.c)(pos)
  tol = 1e-9
  return (abs(p[1]) < c.length/2 - tol) &&
         (abs(p[2]) < c.width/2  - tol) &&
         (abs(p[3]) < c.height/2 - tol)
end

"""
    Base.getindex(c::PermanentMagnetCuboid, pos)

Evaluate the dipole-grid field of the cuboid at the global position `pos`.

The dipole-grid approximation of a uniformly magnetized body diverges as the
evaluation point approaches the dipole centres inside the magnet, producing
unphysically large field values (tens of tesla) that dominate any colour scale
and render nearby plots unreadable. Since we are not interested in the field
*inside* the permanent magnet itself, we return `zero(T)` for points that lie
inside the cuboid body (see [`isInside`](@ref)). This preserves type stability
and ForwardDiff compatibility: the zero is constructed from `eltype(pos)`, so
`Dual` numbers flow through unchanged.
"""
function Base.getindex(c::PermanentMagnetCuboid, pos::AbstractVector)
  isInside(c, pos) && return zero(SVector{3, eltype(pos)})
  posLocal = inv(c.c)(pos)
  positions, dV = getGrid(c)
  # μ₀ = 4π·1e-7  ⇒  prefactor c.magnetization·dV/μ₀ gives the dipole moment per cell
  dipoleMoment = c.magnetization * dV / (4*pi*1e-7)
  B = _dipoleFieldInner(positions, dipoleMoment, posLocal)
  return c.c.R * (1e-7 * B)
end

"""
    getGrid(c::PermanentMagnetCuboid) -> (positions::Matrix{Float64}, dV::Float64)

Return the cached dipole grid. The number of cells along each dimension is chosen
by `_initGrid` so that each cell is approximately cubic with edge length
`c.discretization`.
"""
getGrid(c::PermanentMagnetCuboid) = (c.positions, c.dV)

"""
    _initGrid(c::PermanentMagnetCuboid)

Compute the dipole grid and store it in `c.positions` / `c.dV`. The number of
cells per dimension is chosen so that each cell is approximately cubic with edge
length `c.discretization`.
"""
function _initGrid(c::PermanentMagnetCuboid)
  Nl = max(1, round(Int, c.length / c.discretization))
  Nw = max(1, round(Int, c.width / c.discretization))
  Nh = max(1, round(Int, c.height / c.discretization))

  positions = zeros(3,Nw,Nl,Nh)
  dV = (c.length / Nl)*(c.width / Nw)*(c.height / Nh)

  for h=1:Nh
    for l=1:Nl
      for w=1:Nw
        posx =  ((l-0.5)/Nl-0.5) *c.length
        posy =  ((w-0.5)/Nw-0.5) *c.width
        posz =  ((h-0.5)/Nh-0.5) *c.height

        positions[1,w,l,h] = posx
        positions[2,w,l,h] = posy
        positions[3,w,l,h] = posz
      end
    end
  end
  c.positions = reshape(positions,Val(2))
  c.dV = dV
  return nothing
end
