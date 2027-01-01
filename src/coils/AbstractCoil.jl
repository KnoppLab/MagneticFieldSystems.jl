export AbstractCoil, mutualInductance, couplingFactor, inductance, getGlobalWire, getDiscreteWire,
       crossSection, resistance, fillFactor, windings, resistivity,
       transientTime, transientTimeConstant, wireCrossSection, electricalPower


# The purpose of this function is to determine the number of segments
# The size depends on the dimensionality of the coil
function defaultNumSegments(length, thickness)
  if length == 0.0 && thickness == 0.0
    return 100
  elseif length == 0.0 && thickness > 0.0 || 
         length > 0.0 && thickness == 0.0
    return 1000
  else 
    return 10000
  end
end

#######

abstract type AbstractCoil <: AbstractField end

# `discreteWire` and `analyticWire` are lazy caches rebuilt on demand and
# intentionally never serialised — see `toDict`/Dict-constructor in
# `CircularCoil.jl` / `RectangularCoil.jl`. They must therefore be excluded
# from equality, otherwise a round-trip through `save`/`load` breaks: the
# cache is populated on the in-memory coil but `nothing` after reload.
# Skip by name (not position) so struct field reordering stays safe.
const _COIL_CACHE_FIELDS = Set{Symbol}([:discreteWire, :analyticWire])

function Base.:(==)(a::T, b::T) where {T<:AbstractCoil}
  for i in 1:fieldcount(T)
    fieldname(T, i) in _COIL_CACHE_FIELDS && continue
    getfield(a, i) == getfield(b, i) || return false
  end
  return true
end

Base.getindex(c::AbstractCoil, pos::AbstractVector) = c.I * sensitivity(c, pos)

function toDict(c::AbstractCoil)
  params = invoke(toDict, Tuple{AbstractField}, c)
  params["current"] = c.I
  return params
end

function sensitivity(c::AbstractCoil, pos::AbstractVector)
  wire = getWire(c)
  return sensitivity(c, pos, wire)
end

function sensitivity(c::AbstractCoil, pos::AbstractVector, wire::DiscreteWire)
  posLocal = inv(c.c)(pos)
  B = _sensitvityInner(wire, posLocal)
  return c.c.R * (windings(c) * 1e-7 * B)
end

"""
    sensitivity(c::AbstractCoil, pos, wire::CompositeWire)

Analytic sensitivity fast path: sum the analytical sensitivities of every
segment in the `CompositeWire` directly in global coordinates. Each segment
(`StraightAnalyticWire`, `ArcAnalyticWire`, ...) handles its own local
coordinate transform internally, so no global → coil-local transform is
needed here.
"""
function sensitivity(c::AbstractCoil, pos::AbstractVector, wire::CompositeWire)
  posSVector = SVector{3}(pos[1], pos[2], pos[3])
  B = sensitivity(wire, posSVector)
  return windings(c) * B
end

function _sensitvityInner(wire, posLocal)
  T = eltype(posLocal)
  px, py, pz = posLocal[1], posLocal[2], posLocal[3]
  pos_mat = wire.positions
  path_mat = wire.paths
  N = size(pos_mat, 2)
  Bx = zero(T)
  By = zero(T)
  Bz = zero(T)
  @inbounds @simd for l in 1:N
    dx = px - pos_mat[1, l]
    dy = py - pos_mat[2, l]
    dz = pz - pos_mat[3, l]
    r2 = dx * dx + dy * dy + dz * dz
    inv_r3 = one(T) / (r2 * sqrt(r2))
    dlx = path_mat[1, l]
    dly = path_mat[2, l]
    dlz = path_mat[3, l]
    Bx += (dly * dz - dlz * dy) * inv_r3
    By += (dlz * dx - dlx * dz) * inv_r3
    Bz += (dlx * dy - dly * dx) * inv_r3
  end
  return SVector{3, T}(Bx, By, Bz)
end

function magneticVectorPotentialSensitivity(c::AbstractCoil, pos)
  wire = getDiscreteWire(c)
  return magneticVectorPotentialSensitivity(c, wire, pos)
end

function magneticVectorPotentialSensitivity(c::AbstractCoil, wire, pos)
  factor = 1e-7 #*windings;
  posLocal = inv(c.c)(pos)
  valueTmp = _magneticVectorPotentialSensitivityInner(wire, posLocal)
  return c.c.R * (factor * valueTmp)
end

function _magneticVectorPotentialSensitivityInner(wire, posLocal)
  T = eltype(posLocal)
  px, py, pz = posLocal[1], posLocal[2], posLocal[3]
  pos_mat = wire.positions
  path_mat = wire.paths
  N = size(pos_mat, 2)
  Ax = zero(T)
  Ay = zero(T)
  Az = zero(T)
  threshold2 = (12e-16)^2
  @inbounds @simd for l in 1:N
    dx = pos_mat[1, l] - px
    dy = pos_mat[2, l] - py
    dz = pos_mat[3, l] - pz
    r2 = dx * dx + dy * dy + dz * dz
    if r2 > threshold2
      inv_r = one(T) / sqrt(r2)
      Ax += path_mat[1, l] * inv_r
      Ay += path_mat[2, l] * inv_r
      Az += path_mat[3, l] * inv_r
    end
  end
  return SVector{3, T}(Ax, Ay, Az)
end

"""
    mutualInductance(a, b) -> M [H]

Mutual inductance of two coils by Neumann's formula, positive when the fluxes of positive
currents add. `mutualInductance(a, a)` is the self-inductance, see [`inductance`](@ref).
"""
function mutualInductance(c1::AbstractCoil, c2::AbstractCoil)
  return _neumannIntegral(c1, c2, getDiscreteWire(c1), getDiscreteWire(c2)) * windings(c1) * windings(c2)
end

function _neumannIntegral(c1, c2, wire1, wire2)
  M = 0.0
  pos_mat = wire1.positions
  path_mat = wire1.paths
  N = size(pos_mat, 2)
  for l in 1:N
    posLocal = SVector{3, Float64}(pos_mat[1, l], pos_mat[2, l], pos_mat[3, l])
    pathLocal = SVector{3, Float64}(path_mat[1, l], path_mat[2, l], path_mat[3, l])
    M += dot(magneticVectorPotentialSensitivity(c2, wire2, c1.c(posLocal)), c1.c.R * pathLocal)
  end
  return M
end

"""
    inductance(c) -> L [H]

Self-inductance of a coil from the pieces its winding is divided into. The value needs a winding
with an extent (`length` or `thickness` above zero): the self-inductance of an infinitely thin
wire is infinite, so for a single thin loop the result depends on `numSegments`.
"""
inductance(c::AbstractCoil) = mutualInductance(c, c)

"""
    couplingFactor(a, b) -> k

Coupling factor `k = M / √(L_a L_b)` of two coils, between −1 and 1.
"""
couplingFactor(c1::AbstractCoil, c2::AbstractCoil) =
  mutualInductance(c1, c2) / sqrt(inductance(c1) * inductance(c2))

function getGlobalWire(c::AbstractCoil)
  wire = getDiscreteWire(c)
  posLoc = [c.c(wire.positions[:,l])[d] for d=1:3, l=1:size(wire.positions,2)]
  pathGlob = [(c.c.R * wire.paths[:,l])[d] for d=1:3, l=1:size(wire.paths,2)]
  return DiscreteWire(posLoc, pathGlob)
end

windings(c::AbstractCoil) = prod(c.windings)
resistivity(c::AbstractCoil) = c.resistivity
fillFactor(c::AbstractCoil) = c.fillFactor

function wireLength(c::AbstractCoil)
  return middleLoopLength(c) * windings(c)
end

function crossSection(c::AbstractCoil)
  return c.length * c.thickness
end

function wireCrossSection(c::AbstractCoil)
  return crossSection(c) * fillFactor(c) / windings(c)
end

"""
    resistance(c) -> R [Ω]

DC resistance of a coil from its wire length, the cross section of a turn and the resistivity.
"""
function resistance(c::AbstractCoil)
  return resistivity(c) * wireLength(c) / wireCrossSection(c)
end

"""
    electricalPower(c) -> P [W]

Power a coil, or all channels of a source or system, dissipate at their present currents.
"""
function electricalPower(c::AbstractCoil)
  return c.I^2 * resistance(c)
end

function transientTimeConstant(c::AbstractCoil)
  return inductance(c) / resistance(c)
end

function transientTime(c::AbstractCoil, factor=5)
  return factor * transientTimeConstant(c)
end

round_to(n, x) = round(Int, x / n) * n

"""
 getDiscretization(c::AbstractCoil, multiple=1)

 This function determines the discretization of a circular coil based on its geometry.
 It tries to distribute the number of segments evenly across the coil's length, thickness, and radius.

"""
function getDiscretization(c::AbstractCoil, multiple=1)

  if length(c.windings) == 1 
    # automatically chose the discretization within the wire
    if c.thickness > 0 && c.length > 0 # 3D volume coil
      ΔV_ = volume(c) / c.numSegments
      ΔLength = ΔAngle = ΔThickness = ΔV_^(1/3)
    elseif c.thickness > 0 && c.length == 0 # 2D flat coil
      ΔLength = 1.0
      ΔArea = faceArea(c) / c.numSegments
      ΔAngle = ΔThickness = ΔArea^(1/2)
    elseif c.thickness == 0 && c.length > 0 # 2D mantel coil
      ΔThickness = 1.0
      ΔArea = mantelArea(c) / c.numSegments 
      ΔAngle = ΔLength = ΔArea^(1/2)
    else # 1D wire coil
      ΔLength = 1.0
      ΔThickness = 1.0
      ΔAngle = singleLoopLength(c) / c.numSegments
    end
    nThickness = max(c.thickness > 0 ? round(Int, c.thickness / ΔThickness) : 1, 1)
    nLength = max(c.length > 0 ? round(Int, c.length / ΔLength) : 1, 1)
  else
    nThickness = c.windings[1]
    nLength = c.windings[2]
    ΔAngle = singleLoopLength(c) / c.numSegments * nThickness * nLength
  end

  ΔThickness = c.thickness > 0 ? c.thickness / nThickness : 1.0
  ΔLength = c.length > 0 ? c.length / nLength : 1.0
  if nThickness > 1
    nLoop = [round_to(multiple, max(round(Int, singleLoopLength(c,(t-0.5)*ΔThickness)/ΔAngle),4))
                  for t=1:nThickness]
    nTotal = sum(nLoop) * nLength
    ΔAngle = [singleLoopLength(c,(t-0.5)*ΔThickness) / nTotal for t=1:nThickness]  
  else
    nLoop = [round_to(multiple, round(Int, singleLoopLength(c) / ΔAngle))]
    nTotal = sum(nLoop) * nLength
    ΔAngle = [singleLoopLength(c) / nTotal]
  end
  nArea = sum(nLoop)
  nTotal = nArea * nLength

  return nTotal, nThickness, nLength, nLoop, ΔLength, ΔThickness, ΔAngle
end
