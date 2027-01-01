export RectangularCoil, sensitivity, windingCornerRadius

"""
Corner radii of a winding band: `outer` at the outer edge, `inner` at the inner edge (depth `thickness`),
linear in between.
"""
struct CornerProfile
  outer::Float64
  inner::Float64
  thickness::Float64
end

"""
    windingCornerRadius(r, th)

Corner radius of the winding at depth `th` into the band. A number `r` is the outer radius of concentric
windings (`r - th`, at least 0); a `CornerProfile` interpolates between its outer and inner radius.
"""
windingCornerRadius(r::Real, th) = max(r - th, 0.0)
windingCornerRadius(p::CornerProfile, th) =
  p.thickness > 0 ? p.outer + (p.inner - p.outer) * clamp(th / p.thickness, 0.0, 1.0) : p.outer

"""
    RectangularCoil([name,] c, I, windings, sideA, sideB, cornerRadius, length, thickness,
                    curvature = 0.0; innerCornerRadius = nothing, kwargs...)

Rectangular coil around the `u` axis of the coordinate system `c`: `sideB` is the outer extent
along `v`, `sideA` the one along the third axis, `cornerRadius` the outer radius of the corners.
A `curvature` other than zero is the radius [m] of the cylinder the coil is bent onto; its sign gives the
direction. Current,
winding and keywords are as for [`CircularCoil`](@ref).

By default the corners of all turns are concentric; `innerCornerRadius` gives the innermost turn a
corner radius of its own.
"""
mutable struct RectangularCoil <: AbstractCoil
  name::String
  c::CoordinateSystem
  I::Float64
  windings::Union{Int64,Tuple{Int64,Int64}}
  sideA::Float64
  sideB::Float64
  cornerRadius::Float64
  innerCornerRadius::Union{Nothing,Float64}   # nothing: concentric windings (cornerRadius - depth)
  length::Float64
  thickness::Float64
  curvature::Float64
  resistivity::Float64
  fillFactor::Float64
  color::RGBA{Float64}
  numSegments::Int
  analyticWireSegments::Bool
  discreteWire::Union{Nothing,DiscreteWire{Float64}}
  analyticWire::Union{Nothing,CompositeWire}

  function RectangularCoil(name, c, I, windings, sideA, sideB, cornerRadius, length, thickness, curvature=0.0, 
                           color=RGBA(0/255,73/255,146/255,1.0); resistivity=1.68*1e-8, fillFactor=0.8, 
                           numSegments=defaultNumSegments(length, thickness), analyticWireSegments=false,
                           innerCornerRadius=nothing)
    coil_name = newFieldName(RectangularCoil, name)
    return new(coil_name, c, I, windings, sideA, sideB, cornerRadius, innerCornerRadius, length, 
               thickness, curvature, resistivity, fillFactor, color, numSegments, analyticWireSegments, nothing, nothing)
  end
end

RectangularCoil(c::CoordinateSystem, args...; kargs...) = RectangularCoil(nothing, c, args...; kargs...)


function volume(c::RectangularCoil)
  return middleLoopLength(c) * crossSection(c)
end

function mantelArea(c::RectangularCoil)
  return 2 * c.length * c.sideA + 2 * c.length * c.sideB
end

function faceArea(c::RectangularCoil)
  return 2 * c.thickness * c.sideA + 2 * c.thickness * (c.sideB - 2*c.thickness)
end

"Corner radii of the coil's windings, for `windingCornerRadius`."
corners(c::RectangularCoil) =
  isnothing(c.innerCornerRadius) ? c.cornerRadius : CornerProfile(c.cornerRadius, c.innerCornerRadius, c.thickness)

windingCornerRadius(c::RectangularCoil, th) = windingCornerRadius(corners(c), th)

function middleLoopLength(c::RectangularCoil)
  return singleLoopLength(c, c.thickness / 2) 
end

function singleLoopLength(c::RectangularCoil, th=0.0)
  return singleLoopLength_rect(c.sideA, c.sideB, corners(c), c.curvature, th)
end

"""
    getDiscreteWire(c::RectangularCoil) -> DiscreteWire{Float64}

Return the (lazily-built, cached) discrete point-cloud wire representation
of the coil. Used for plotting, coupling/inductance, vector-potential, and as
the fallback sensitivity path.
"""
function getDiscreteWire(c::RectangularCoil)
  if isnothing(c.discreteWire)
    c.discreteWire = _computeRectangularCoilWire(c.sideA, c.sideB, corners(c), c.length, c.thickness, c.curvature, c.windings, c.numSegments)
  end
  return c.discreteWire::DiscreteWire{Float64}
end

"""
    getAnalyticWire(c::RectangularCoil) -> CompositeWire

Return the (lazily-built, cached) analytic wire representation of the coil,
where each winding layer is modelled as a composite of straight and arc
segments matching the discrete discretization. Used only for sensitivity
calculations when `c.analyticWireSegments` is true.
"""
function getAnalyticWire(c::RectangularCoil)
  if isnothing(c.analyticWire)
    c.analyticWire = _computeRectangularCoilAnalyticWire(c.sideA, c.sideB, corners(c), c.length, c.thickness, c.curvature, c.windings, c.numSegments, c.c)
  end
  return c.analyticWire::CompositeWire
end

"""
    getWire(c::RectangularCoil) -> Union{DiscreteWire,CompositeWire}

Return the active wire representation: the analytic wire if
`analyticWireSegments` is enabled, otherwise the discrete wire.
"""
function getWire(c::RectangularCoil)
  return c.analyticWireSegments ? getAnalyticWire(c) : getDiscreteWire(c)
end

function _computeRectangularCoilWire(sideA_in, sideB_in, cornerRadius_in, length_in, thickness_in, curvature_in, windings, numSegments_in)
  nTotal, nThickness, nLength, nLoop, ΔLength, ΔThickness, ΔAngle = 
    _getRectangularDiscretization(sideA_in, sideB_in, cornerRadius_in, length_in, thickness_in, curvature_in, windings, numSegments_in, 4)
  
  positions = zeros(3, nTotal)
  paths = zeros(3, nTotal)
  n = 1

  if curvature_in == 0.0

    for l = 1:nLength
      for t = 1:nThickness
        posx = nLength > 1 ? -((l - 0.5) / nLength - 0.5) * length_in : 0.0
        th = nThickness > 1 ? (t - 0.5) / nThickness * thickness_in : 0.0

        radius = windingCornerRadius(cornerRadius_in, th)
        sideA = sideA_in - 2 * th
        sideB = sideB_in - 2 * th

        sideA_shrunk = sideA - 2 * radius
        sideA_shrunk = sideA_shrunk < 0 ? 0.0 : sideA_shrunk
        sideB_shrunk = sideB - 2 * radius
        sideB_shrunk = sideB_shrunk < 0 ? 0.0 : sideB_shrunk
        cornerLen = pi / 2 * radius

        loopLen = 2 * sideA_shrunk + 2 * sideB_shrunk + 4 * cornerLen
        if loopLen > 0
          fracA = sideA_shrunk / loopLen
          fracB = sideB_shrunk / loopLen
          fracC = cornerLen / loopLen
        else
          fracA = fracB = 0.5
          fracC = 0.0
        end

        nCorner = round(Int, nLoop[t] * fracC)
        nSideA = round(Int, nLoop[t] * fracA)
        nSideB = (nLoop[t] - 2 * nSideA - 4 * nCorner) ÷ 2

        offA = nSideA > 0 ? sideA_shrunk : 0.0
        offB = nSideB > 0 ? sideB_shrunk : 0.0

        for o in (1, -1)

          for s = 1:nSideA
            positions[1, n] = posx
            positions[2, n] = -o * sideB / 2
            positions[3, n] = -o * sideA / 2 + o * (s - 0.5) / nSideA * sideA_shrunk + o * radius
            paths[1, n] = 0
            paths[2, n] = 0
            paths[3, n] = -o * sideA_shrunk / nSideA / nLength / nThickness
            n += 1
          end

          for s = 0:(nCorner - 1)
            angle = (nCorner - s - 0.5) / nCorner * pi / 2 - pi / 2    # midpoint of the corner segment
            positions[1, n] = posx
            positions[2, n] = -o * sideB / 2 + o * radius - o * radius * cos(angle)
            positions[3, n] = -o * sideA / 2 + o * offA + o * radius - o * radius * sin(angle)
            paths[1, n] = 0
            paths[2, n] = o * pi / 2 * radius * sin(angle) / (nCorner * nLength * nThickness)
            paths[3, n] = -o * pi / 2 * radius * cos(angle) / (nCorner * nLength * nThickness)
            n += 1
          end

          for s = 1:nSideB
            positions[1, n] = posx
            positions[2, n] = -o * sideB / 2 + o * (s - 0.5) / nSideB * sideB_shrunk + o * radius
            positions[3, n] = o * sideA / 2
            paths[1, n] = 0
            paths[2, n] = -o * sideB_shrunk / nSideB / nLength / nThickness
            paths[3, n] = 0
            n += 1
          end

          for s = 0:(nCorner - 1)
            angle = (nCorner - s - 0.5) / nCorner * pi / 2 + pi        # midpoint of the corner segment
            positions[1, n] = posx
            positions[2, n] = -o * sideB / 2 + o * offB + o * radius - o * radius * cos(angle)
            positions[3, n] = o * sideA / 2 - o * radius - o * radius * sin(angle)
            paths[1, n] = 0
            paths[2, n] = o * radius * pi / 2 * sin(angle) / (nCorner * nLength * nThickness)
            paths[3, n] = -o * radius * pi / 2 * cos(angle) / (nCorner * nLength * nThickness)
            n += 1
          end
        end
      end
    end
  else

    for t = 1:nThickness
      th = nThickness > 1 ? (t - 0.5) / nThickness * thickness_in : 0.0
      for l = 1:nLength
        sideA = sideA_in - 2 * th
        sideB = sideB_in - 2 * th

        fracA = sideA / (sideA + sideB)
        fracB = sideB / (sideA + sideB)

        nSideA = round(Int, nLoop[t] ÷ 2 * fracA)
        nSideB = nLoop[t] ÷ 2 - nSideA

        ang = sideB / 2.0 / (-curvature_in)

        if ang > pi
          ang = pi
        end
        h = curvature_in * (1 - cos(ang))
        s_ = -curvature_in * sin(ang)
      
        posx = nLength > 1 ? -((l - 0.5) / nLength - 0.5) * length_in : 0.0

        for o in (1, -1)
          for s = 1:nSideA
            positions[1, n] = posx - h
            positions[2, n] = -o * s_
            positions[3, n] = -o * sideA / 2 + o * (s - 0.5) / nSideA * sideA
            paths[1, n] = 0
            paths[2, n] = 0
            paths[3, n] = -o * sideA / nSideA / nLength / nThickness
            n += 1
          end

          for s = 1:nSideB
            α = -ang + 2 * (s - 0.5) / nSideB * ang
            h_ = curvature_in * (1.0 - cos(α))
            positions[1, n] = posx - h_
            positions[2, n] = -o * curvature_in * sin(α)

            positions[3, n] = o * sideA / 2
            # dl must be parallel to dp/dα. The x-position (posx - curv*(1-cos α))
            # is o-independent, so paths[1] must use -sin α with no -o sign.
            # Multiplying both components by sign(curvature) handles either sign
            # of the curvature (flips the y-tangent for curv<0 as required).
            sgn = sign(curvature_in)
            # The arc length (curv * 2|ang|) equals sideB for the unclamped case;
            # distributing it over nSideB gives the correct dl magnitude.
            # (Previously divided by nSideA+nSideB: a factor-2 error for sideA=sideB.)
            paths[1, n] = -sgn * sin(α) * sideB / nSideB / nLength / nThickness
            paths[2, n] = -o * sgn * cos(α) * sideB / nSideB / nLength / nThickness
            paths[3, n] = 0
            n += 1
          end
        end

      end
    end
  end
  return DiscreteWire(positions, paths)
end

"""
    _computeRectangularCoilAnalyticWire(sideA, sideB, cornerRadius, length, thickness, curvature, windings, numSegments, coilCS) -> CompositeWire

Build the analytic wire representation of a `RectangularCoil`, mirroring the
discrete discretization. Each winding layer (one per thickness/length position)
is modelled as a single closed loop composed of straight `StraightAnalyticWire`
segments and arc `ArcAnalyticWire` segments, carrying the fraction
`nLoop[t]/nTotal` of a full turn's current (matching the discrete wire).

Two geometry modes are supported, matching `_computeRectangularCoilWire`:
  - `curvature == 0`: rectangular loop with rounded corners (radius
    `windingCornerRadius(cornerRadius, th)`) in the coil y-z plane.
  - `curvature != 0`: "curved" rectangular loop with two straight sides
    (length `sideA`, along z) and two circular arcs (radius `|curvature|`,
    opening angle `2·ang`) in the coil x-y plane.
"""
function _computeRectangularCoilAnalyticWire(sideA_in, sideB_in, cornerRadius_in, length_in, thickness_in, curvature_in, windings, numSegments, coilCS::CoordinateSystem)
  nTotal, nThickness, nLength, nLoop, _, ΔThickness, _ =
    _getRectangularDiscretization(sideA_in, sideB_in, cornerRadius_in, length_in, thickness_in, curvature_in, windings, numSegments, 4)

  segments = AbstractAnalyticWire[]

  if curvature_in == 0.0
    for l = 1:nLength
      posx = nLength > 1 ? -((l - 0.5)/nLength - 0.5) * length_in : 0.0
      for t = 1:nThickness
        th = nThickness > 1 ? (t - 0.5) / nThickness * thickness_in : 0.0
        radius = windingCornerRadius(cornerRadius_in, th)
        sideA = sideA_in - 2 * th
        sideB = sideB_in - 2 * th
        sideA_shrunk = max(sideA - 2 * radius, 0.0)
        sideB_shrunk = max(sideB - 2 * radius, 0.0)
        weight = 1.0 / (nThickness * nLength)  # every turn carries the same current

        # Build one full loop in coil-local coordinates, then translate to global.
        # Local frame: x = coil axis, y/z = loop plane (sideA along z, sideB along y).
        _appendRectLoopWithCorners!(segments, posx, sideA, sideB, sideA_shrunk,
                                    sideB_shrunk, radius, weight, coilCS)
      end
    end
  else
    for l = 1:nLength
      posx = nLength > 1 ? -((l - 0.5)/nLength - 0.5) * length_in : 0.0
      for t = 1:nThickness
        th = nThickness > 1 ? (t - 0.5) / nThickness * thickness_in : 0.0
        sideA = sideA_in - 2 * th
        sideB = sideB_in - 2 * th
        # Match the discrete code's signed `ang` verbatim so `s_` and the α
        # sweep range agree between the analytic and the discrete path. Using
        # `abs(curvature)` here would flip the sign of `s_` relative to the
        # discrete computation and break the segment correspondence.
        ang = sideB / 2.0 / (-curvature_in)
        if ang > π
          ang = π
        end
        h = curvature_in * (1 - cos(ang))
        s_ = -curvature_in * sin(ang)
        weight = 1.0 / (nThickness * nLength)  # every turn carries the same current
        _appendRectLoopCurvedFromDiscrete!(segments, posx, sideA, curvature_in, ang, h, s_, weight, coilCS)
      end
    end
  end
  return CompositeWire(segments)
end

# ---------------------------------------------------------------------------
# Helpers: build one closed loop (8 or 4 segments) and append to `segments`.
# All geometry is defined in the coil-local frame and converted to global via
# `coilCS`; ArcAnalyticWire carries its own CoordinateSystem, StraightAnalyticWire
# receives global start/direction.
# ---------------------------------------------------------------------------

function _appendRectLoopWithCorners!(segments, posx, sideA, sideB, sideA_shrunk,
                                     sideB_shrunk, radius, weight, coilCS)
  # Corner centers (coil-local), one per corner, traversed CCW in y-z plane.
  # Corners lie at (±sideB_shrunk/2, ±sideA_shrunk/2) — i.e. inset by `radius`
  # from the full half-extents (side/2 - radius = side_shrunk/2).
  # Local frame: x axis, y = sideB direction, z = sideA direction.
  offA = sideA_shrunk / 2  # half-extent along z to corner center
  offB = sideB_shrunk / 2  # half-extent along y to corner center

  # Corner centers and arc angle ranges (CCW from the end of one straight
  # section to the start of the next). Each corner is a π/2 arc.
  # Corner 1: center (+offB, -offA) ... arc from -π/2 to 0  (lower-right → right-up)
  # Corner 2: center (+offB, +offA) ... arc from 0 to π/2    (right-up → upper)
  # Corner 3: center (-offB, +offA) ... arc from π/2 to π    (upper → left)
  # Corner 4: center (-offB, -offA) ... arc from π to 3π/2  (left → lower-right)
  cornerCenters = [
    SVector(posx,  offB, -offA),
    SVector(posx,  offB,  offA),
    SVector(posx, -offB,  offA),
    SVector(posx, -offB, -offA),
  ]
  # Each corner's arc spans theta in [φ0, φ0 + π/2] where the point on the arc
  # is center + radius * [0, cos(theta), sin(theta)] (in coil-local y-z).
  thetaStarts = [-π/2, 0.0, π/2, π]
  # Straight sections connect the end of one corner arc to the start of the next.
  # Straight section i (i=1..4) runs from corner i end to corner ((i%4)+1) start.
  # End/start points on arcs:
  #   arc point = corner_center + radius * [0, cos(theta), sin(theta)]
  arcEnds = [cc + radius * SVector(0.0, cos(ts + π/2), sin(ts + π/2)) for (cc, ts) in zip(cornerCenters, thetaStarts)]
  arcStarts = [cc + radius * SVector(0.0, cos(ts), sin(ts)) for (cc, ts) in zip(cornerCenters, thetaStarts)]

  for i = 1:4
    # Straight section i: from arcEnds[i] to arcStarts[mod1(i+1, 4)]
    j = mod1(i + 1, 4)
    p_start = coilCS(arcEnds[i])
    p_end   = coilCS(arcStarts[j])
    d = p_end - p_start
    if norm(d) > 0
      push!(segments, StraightAnalyticWire(p_start, d, weight))
    end
    # Corner arc i: from thetaStarts[i] to thetaStarts[i] + π/2
    # Arc lies in coil y-z plane, axis = coil x.
    # Wire-Frame: x_w=coil y, y_w=coil z, z_w=coil x; arc point = [rho cos, rho sin, 0].
    if radius > 0
      cc = cornerCenters[i]
      wf = coilCS * CoordinateSystem(SVector(0.0, 1.0, 0.0), SVector(0.0, 0.0, 1.0), cc)
      push!(segments, ArcAnalyticWire(wf, radius, thetaStarts[i], thetaStarts[i] + π/2, weight))
    end
  end
end

# Direct mirror of the discrete curvature branch. Each layer loop consists of
# four analytic segments, one for each side / arc of the rectangular loop:
#   - straight +sideA (o=+1): y = -s_, current -z
#   - arc +sideA (o=+1)    : at z = +sideA/2, with position rel center (posx-curv,0,+sideA/2)
#   - straight -sideA (o=-1): y = +s_, current +z
#   - arc -sideA (o=-1)    : at z = -sideA/2
# `ang` is the SIGNED angle computed by the caller (= sideB/2 / (-curvature))
# so the sign of `ang` carries the curvature sign: ang<0 for curv>0, ang>0 for
# curv<0. The arc sweeps below are derived by parametrising the analytic
# ArcAnalyticWire to match (position, dl) of every point of the discrete arc
# exactly; the (θ_start, θ_end) pair is always ascending so the analytic dl
# points in the same direction as the discrete tangent.
function _appendRectLoopCurvedFromDiscrete!(segments, posx, sideA, curvature, ang, h, s_, weight, coilCS)
  rho = abs(curvature)

  # Straight +o (y = -s_): current flows -z (matches discrete o=+1 straight
  # whose `paths[3] = -o*sideA/(...)`, i.e. dl=-z). Start at +sideA/2 so that
  # direction = p2 - p1 = -z.
  p1 = coilCS(SVector(posx - h, -s_,  sideA / 2))
  p2 = coilCS(SVector(posx - h, -s_, -sideA / 2))
  push!(segments, StraightAnalyticWire(p1, p2 - p1, weight))

  # Arc +o (z = +sideA/2):
  #   discrete pos rel center = (curv*cos α, -curv*sin α)
  #   discrete dl            = (-sign(curv)*sin α, -sign(curv)*cos α) * scale
  # Wire-frame y-axis is flipped (y_w = -coil y) so that the local CCW tangent
  # maps to the discrete dl. With θ = α for curvature>0 the wire sweep is
  # `(-|ang|, +|ang|) = (ang, -ang)` since ang<0. With θ = π+α for curvature<0
  # the sweep is `(π-|ang|, π+|ang|) = (π-ang, π+ang)` since ang>0.
  centerArcP = SVector(posx - curvature, 0.0,  sideA / 2)
  if curvature >= 0
    wf1 = coilCS * CoordinateSystem(SVector(1.0, 0.0, 0.0), SVector(0.0, -1.0, 0.0), centerArcP)
    push!(segments, ArcAnalyticWire(wf1, rho, ang, -ang, weight))
  else
    wf1 = coilCS * CoordinateSystem(SVector(1.0, 0.0, 0.0), SVector(0.0, -1.0, 0.0), centerArcP)
    push!(segments, ArcAnalyticWire(wf1, rho, π - ang, π + ang, weight))
  end

  # Straight -o (y = +s_): current flows +z (matches discrete o=-1 straight
  # whose `paths[3] = +o*sideA/(...)`, i.e. dl=+z).
  p3 = coilCS(SVector(posx - h,  s_, -sideA / 2))
  p4 = coilCS(SVector(posx - h,  s_,  sideA / 2))
  push!(segments, StraightAnalyticWire(p3, p4 - p3, weight))

  # Arc -o (z = -sideA/2):
  #   discrete pos rel center = (curv*cos α, +curv*sin α)
  #   discrete dl            = (-sign(curv)*sin α, +sign(curv)*cos α) * scale
  # Wire-frame uses the standard y-axis (y_w = +coil y); the local CCW tangent
  # matches the discrete dl at θ = α (curvature>0) and θ = π+α (curvature<0).
  centerArcM = SVector(posx - curvature, 0.0, -sideA / 2)
  if curvature >= 0
    wf2 = coilCS * CoordinateSystem(SVector(1.0, 0.0, 0.0), SVector(0.0, 1.0, 0.0), centerArcM)
    push!(segments, ArcAnalyticWire(wf2, rho, ang, -ang, weight))
  else
    wf2 = coilCS * CoordinateSystem(SVector(1.0, 0.0, 0.0), SVector(0.0, 1.0, 0.0), centerArcM)
    push!(segments, ArcAnalyticWire(wf2, rho, π - ang, π + ang, weight))
  end
end


function _getRectangularDiscretization(sideA, sideB, cornerRadius, length, thickness, curvature, windings, numSegments, multiple=1)
  outerLoop = singleLoopLength_rect(sideA, sideB, cornerRadius, curvature, 0.0)
  mLoop = max(singleLoopLength_rect(sideA, sideB, cornerRadius, curvature, thickness / 2), outerLoop * 0.1)
  if !(windings isa Tuple)
    if thickness > 0 && length > 0 # 3D volume coil
      vol = mLoop * (length * thickness)
      ΔV_ = vol / numSegments
      ΔLength = ΔAngle = ΔThickness = ΔV_^(1/3)
    elseif thickness > 0 && length == 0 # 2D flat coil
      ΔLength = 1.0
      fArea = 2 * thickness * sideA + 2 * thickness * (sideB - 2 * thickness)
      ΔArea = max(fArea, outerLoop * thickness * 0.1) / numSegments
      ΔAngle = ΔThickness = ΔArea^(1/2)
    elseif thickness == 0 && length > 0 # 2D mantel coil
      ΔThickness = 1.0
      mArea = 2 * length * sideA + 2 * length * sideB
      ΔArea = mArea / numSegments 
      ΔAngle = ΔLength = ΔArea^(1/2)
    else # 1D wire coil
      ΔLength = 1.0
      ΔThickness = 1.0
      ΔAngle = outerLoop / numSegments
    end
    nThickness = max(thickness > 0 ? round(Int, thickness / ΔThickness) : 1, 1)
    nLength = max(length > 0 ? round(Int, length / ΔLength) : 1, 1)
  else
    nThickness = windings[1]
    nLength = windings[2]
    ΔAngle = mLoop / numSegments * nThickness * nLength
  end

  ΔThickness = thickness > 0 ? thickness / nThickness : 1.0
  ΔLength = length > 0 ? length / nLength : 1.0
  if nThickness > 1
    nLoop = [round_to(multiple, max(round(Int, max(singleLoopLength_rect(sideA, sideB, cornerRadius, curvature, (t - 0.5) * ΔThickness), 1e-12) / ΔAngle), 4))
                  for t = 1:nThickness]
    nTotal = sum(nLoop) * nLength
    ΔAngle = [singleLoopLength_rect(sideA, sideB, cornerRadius, curvature, (t - 0.5) * ΔThickness) / nTotal for t = 1:nThickness]  
  else
    nLoop = [round_to(multiple, max(round(Int, outerLoop / ΔAngle), 4))]
    nTotal = sum(nLoop) * nLength
    ΔAngle = [outerLoop / nTotal]
  end
  nArea = sum(nLoop)
  nTotal = nArea * nLength

  return nTotal, nThickness, nLength, nLoop, ΔLength, ΔThickness, ΔAngle
end

function singleLoopLength_rect(sideA, sideB, cornerRadius, curvature, th=0.0)
  if curvature == 0.0
    radius = windingCornerRadius(cornerRadius, th)
    sA = sideA - 2*th
    sB = sideB - 2*th
    sideA_shrunk = sA - 2 * radius
    sideA_shrunk = sideA_shrunk < 0 ? 0.0 : sideA_shrunk
    sideB_shrunk = sB - 2 * radius
    sideB_shrunk = sideB_shrunk < 0 ? 0.0 : sideB_shrunk
    cornerLen = pi/2 * radius
    return 2*sideA_shrunk + 2*sideB_shrunk + 4*cornerLen
  else
    # Curved rectangular coil: two straight sides of length (sideA - 2*th) and
    # two circular arcs of radius |curvature|. Each arc subtends a half-opening
    # angle ang = (sideB - 2*th) / (2*|curvature|) (clamped to pi, matching the
    # geometry in `_computeRectangularCoilWire`), so its arc length is
    # |curvature| * 2*ang. Total loop length = 2*sA + 4*|curvature|*ang.
    sA = max(sideA - 2*th, 0.0)
    sB = max(sideB - 2*th, 0.0)
    ang = sB / 2 / abs(curvature)
    ang = ang > pi ? pi : ang
    return 2*sA + 4*abs(curvature)*ang
  end
end

function getDiscretization(c::RectangularCoil, multiple=1)
  return getDiscretization(c, multiple)
end

BoundingBox(c::RectangularCoil) = BoundingBox(abs.(c.c.R*[c.length,c.sideA,c.sideB]),c.c.t)

function toDict(c::RectangularCoil)
    params = invoke(toDict, Tuple{AbstractCoil}, c)
    params["type"] = "RectangularCoil"
    params["sideA"] = c.sideA
    params["sideB"] = c.sideB
    params["cornerRadius"] = c.cornerRadius
    isnothing(c.innerCornerRadius) || (params["innerCornerRadius"] = c.innerCornerRadius)
    params["length"] = c.length
    params["thickness"] = c.thickness
    params["windings"] = windings(c)
    params["curvature"] = c.curvature
    params["resistivity"] = c.resistivity
    params["fillFactor"] = c.fillFactor
    params["color"] = [c.color.r, c.color.g, c.color.b, c.color.alpha]
    params["name"] = c.name
    params["analyticWireSegments"] = c.analyticWireSegments
    return params
end

function RectangularCoil(params::Dict)
    name = params["name"]
    c = CoordinateSystem(params)
    I = params["current"]
    sideA = params["sideA"]
    sideB = params["sideB"]
    cornerRadius = params["cornerRadius"]
    innerCornerRadius = haskey(params, "innerCornerRadius") ? Float64(params["innerCornerRadius"]) : nothing
    len = params["length"]
    thickness = params["thickness"]
    windings = convert.(Int, params["windings"])  # convert to Int in case param is float in toml
    if length(windings) > 1
        windings = Tuple(windings)
    end
    curvature = get(params, "curvature", 0.0)
    col = get(params, "color", [1, 0, 0, 1])
    resistivity = get(params, "resistivity", 1.68 * 1e-8)
    fillFactor = get(params, "fillFactor", 0.8)
    color = RGBA{Float64}(col[1], col[2], col[3], col[4])

    analyticWireSegments = get(params, "analyticWireSegments", false)
    return RectangularCoil(
        name, c, I, windings, sideA, sideB, cornerRadius, len, thickness,
        curvature, color; resistivity, fillFactor, analyticWireSegments, innerCornerRadius
    )
end
