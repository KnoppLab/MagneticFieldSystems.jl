export CircularCoil, sensitivity

"""
    CircularCoil([name,] c, I, windings, radius, length, thickness; kwargs...)

Round coil around the `u` axis of the coordinate system `c`, centred at its origin, carrying the
current `I` [A] in every turn. `windings` is the number of turns, or `(radial, axial)` for turns
in layers.

The winding fills a rectangle: `length` along the axis, and `thickness` from the outer `radius`
inwards, all in metres. With both zero, the coil is a thin loop.

- `numSegments`: number of straight pieces the wire is divided into
- `analyticWireSegments = false`: use the closed-form field of arcs instead
- `resistivity = 1.68e-8` [Ω m] and `fillFactor = 0.8`, the copper fraction of the winding, for
  [`resistance`](@ref)
"""
mutable struct CircularCoil <: AbstractCoil
  name::String
  c::CoordinateSystem
  I::Float64
  windings::Union{Int64,Tuple{Int64,Int64}}
  radius::Float64
  length::Float64
  thickness::Float64
  resistivity::Float64
  fillFactor::Float64
  color::RGBA{Float64}
  numSegments::Int
  analyticWireSegments::Bool
  discreteWire::Union{Nothing,DiscreteWire{Float64}}
  analyticWire::Union{Nothing,CompositeWire}

  function CircularCoil(name::Union{String,Nothing}, c, I, windings, radius, length, thickness, 
                        color=RGBA(0/255,73/255,146/255,1.0); resistivity=1.68*1e-8, fillFactor=0.8, 
                          numSegments=defaultNumSegments(length, thickness), analyticWireSegments=false)
    coil_name = newFieldName(CircularCoil, name)
    return new(coil_name, c, I, windings, radius, length, thickness, resistivity, fillFactor, color, numSegments, analyticWireSegments, nothing, nothing)
  end
end

CircularCoil(c::CoordinateSystem, args...; kargs...) = CircularCoil(nothing, c, args...; kargs...)


function volume(c::CircularCoil)
  return 2 * π * (c.radius - c.thickness/2) * crossSection(c)
end

function mantelArea(c::CircularCoil)
  return 2 * π * c.radius * c.length
end

function faceArea(c::CircularCoil)
  return π * (c.radius^2 - (c.radius-c.thickness)^2)
end

function middleLoopLength(c::CircularCoil)
  return singleLoopLength(c, c.thickness / 2) 
end

function singleLoopLength(c::CircularCoil, t=0.0)
  return (c.radius-t) * 2 * π
end

function _computeCircularCoilWire(radius, length, thickness, windings, numSegments)
  nTotal, nThickness, nLength, nLoop, ΔLength, ΔThickness, ΔAngle = _getCircularDiscretization(radius, length, thickness, windings, numSegments)

  positions = zeros(3, nTotal)
  paths = zeros(3, nTotal)

  n = 1
  for l=1:nLength
    for t=1:nThickness
      for r=1:nLoop[t]
        angle = (r-1)/nLoop[t] * 2 * π
        ΔV = ΔAngle[t]
        rad = nThickness > 1 ? radius-(t-0.5)*ΔThickness : radius
        posx = nLength > 1 ? -((l-0.5)/nLength-0.5)*length : 0.0
        positions[1,n] = posx
        positions[2,n] = rad*cos(angle)
        positions[3,n] = rad*sin(angle)
        paths[1,n] = 0
        paths[2,n] = -ΔV*sin(angle)
        paths[3,n] = ΔV*cos(angle)
        n += 1
      end
    end
  end
  return DiscreteWire(positions, paths)
end

"""
    _computeCircularCoilAnalyticWire(radius, length, thickness, windings, numSegments, coilCS) -> CompositeWire

Build the analytic wire representation of a `CircularCoil`: each winding
layer (one per thickness/length position) is modelled as a single full
`ArcAnalyticWire` (0 → 2π). The local frame of every arc is placed so that
the arc lies in the coil's y-z plane with the coil's x-axis as its axis.
"""
function _computeCircularCoilAnalyticWire(radius, length, thickness, windings, numSegments, coilCS::CoordinateSystem)
  nTotal, nThickness, nLength, nLoop, _, ΔThickness, _ =
      _getCircularDiscretization(radius, length, thickness, windings, numSegments)

  # Every turn carries the same current, so each layer ring is weighted 1/(nThickness·nLength).
  segments = ArcAnalyticWire{Float64}[]
  for l = 1:nLength
    posx = nLength > 1 ? -((l - 0.5)/nLength - 0.5) * length : 0.0
    for t = 1:nThickness
      rho_t = nThickness > 1 ? radius - (t - 0.5) * ΔThickness : radius
      # Arc plane = coil y-z plane; arc axis = coil x-axis.
      c = coilCS * CoordinateSystem(SVector(0.0, 1.0, 0.0),
                                    SVector(0.0, 0.0, 1.0),
                                    SVector(posx, 0.0, 0.0))
      weight = 1.0 / (nThickness * nLength)
      push!(segments, ArcAnalyticWire(c, rho_t, 0.0, 2π, weight))
    end
  end
  return CompositeWire(segments)
end

function _getCircularDiscretization(radius, length, thickness, windings, numSegments, multiple=1)
  if !(windings isa Tuple)
    if thickness > 0 && length > 0 # 3D volume coil
      vol = 2 * π * (radius - thickness/2) * (length * thickness)
      ΔV_ = vol / numSegments
      ΔLength = ΔAngle = ΔThickness = ΔV_^(1/3)
    elseif thickness > 0 && length == 0 # 2D flat coil
      ΔLength = 1.0
      fArea = π * (radius^2 - (radius - thickness)^2)
      ΔArea = fArea / numSegments
      ΔAngle = ΔThickness = ΔArea^(1/2)
    elseif thickness == 0 && length > 0 # 2D mantel coil
      ΔThickness = 1.0
      mArea = 2 * π * radius * length
      ΔArea = mArea / numSegments 
      ΔAngle = ΔLength = ΔArea^(1/2)
    else # 1D wire coil
      ΔLength = 1.0
      ΔThickness = 1.0
      ΔAngle = (2 * π * radius) / numSegments
    end
    nThickness = max(thickness > 0 ? round(Int, thickness / ΔThickness) : 1, 1)
    nLength = max(length > 0 ? round(Int, length / ΔLength) : 1, 1)
  else
    nThickness = windings[1]
    nLength = windings[2]
    ΔAngle = (2 * π * radius) / numSegments * nThickness * nLength
  end

  ΔThickness = thickness > 0 ? thickness / nThickness : 1.0
  ΔLength = length > 0 ? length / nLength : 1.0
  if nThickness > 1
    nLoop = [round_to(multiple, max(round(Int, (radius - (t-0.5)*ΔThickness)*2*π / ΔAngle), 4))
                  for t=1:nThickness]
    nTotal = sum(nLoop) * nLength
    # path element length per point: each layer is one turn's share 1/(nThickness·nLength)
    ΔAngle = [(radius - (t-0.5)*ΔThickness)*2*π / (nLoop[t] * nThickness * nLength) for t=1:nThickness]
  else
    nLoop = [round_to(multiple, round(Int, (2 * π * radius) / ΔAngle))]
    nTotal = sum(nLoop) * nLength
    ΔAngle = [(2 * π * radius) / nLoop[1] / nLength]
  end
  nArea = sum(nLoop)
  nTotal = nArea * nLength

  return nTotal, nThickness, nLength, nLoop, ΔLength, ΔThickness, ΔAngle
end

function getDiscretization(c::CircularCoil)
  return getDiscretization(c, 1)
end

"""
    getDiscreteWire(c::CircularCoil) -> DiscreteWire{Float64}

Return the (lazily-built, cached) discrete point-cloud wire representation
of the coil. Used for plotting, coupling/inductance, vector-potential, and as
the fallback sensitivity path.
"""
function getDiscreteWire(c::CircularCoil)
  if isnothing(c.discreteWire)
    c.discreteWire = _computeCircularCoilWire(c.radius, c.length, c.thickness, c.windings, c.numSegments)
  end
  return c.discreteWire::DiscreteWire{Float64}
end

"""
    getAnalyticWire(c::CircularCoil) -> CompositeWire

Return the (lazily-built, cached) analytic wire representation of the coil,
where each winding layer is modelled as a full circular `ArcAnalyticWire`.
Used only for sensitivity calculations when `c.analyticWireSegments` is true.
"""
function getAnalyticWire(c::CircularCoil)
  if isnothing(c.analyticWire)
    c.analyticWire = _computeCircularCoilAnalyticWire(c.radius, c.length, c.thickness, c.windings, c.numSegments, c.c)
  end
  return c.analyticWire::CompositeWire
end

"""
    getWire(c::CircularCoil) -> Union{DiscreteWire,CompositeWire}

Return the active wire representation: the analytic wire if
`analyticWireSegments` is enabled, otherwise the discrete wire.
"""
function getWire(c::CircularCoil)
  return c.analyticWireSegments ? getAnalyticWire(c) : getDiscreteWire(c)
end

BoundingBox(c::CircularCoil) = BoundingBox(abs.(c.c.R*[c.length,2*c.radius,2*c.radius]),c.c.t)

function toDict(c::CircularCoil)
    params = invoke(toDict, Tuple{AbstractCoil}, c)
    params["type"] = "CircularCoil"
    params["radius"] = c.radius
    params["length"] = c.length
    params["thickness"] = c.thickness
    params["windings"] = c.windings
    params["resistivity"] = c.resistivity
    params["fillFactor"] = c.fillFactor
    params["color"] = [c.color.r, c.color.g, c.color.b, c.color.alpha]
    params["name"] = c.name
    params["analyticWireSegments"] = c.analyticWireSegments
    return params
end

function CircularCoil(params::Dict)
    name = params["name"]
    c = CoordinateSystem(params)
    I = params["current"]
    radius = params["radius"]
    len = params["length"]
    thickness = params["thickness"]
    windings = Int.(params["windings"])
    if length(windings) > 1
        windings = Tuple(windings)
    end
    resistivity = get(params, "resistivity", 1.68 * 1e-8)
    fillFactor = get(params, "fillFactor", 0.8)
    col = get(params, "color", [1, 0, 0, 1])
    color = RGBA{Float64}(col[1], col[2], col[3], col[4])
    analyticWireSegments = get(params, "analyticWireSegments", false)
    return CircularCoil(name, c, I, windings, radius, len, thickness, color; resistivity, fillFactor, analyticWireSegments)
end

