export CompositeWire

# Straight segments in struct-of-arrays layout: the sensitivity kernel runs one segment per
# SIMD lane. `w` holds μ₀/4π times the segment current.
struct StraightSegments
  sx::Vector{Float64}
  sy::Vector{Float64}
  sz::Vector{Float64}
  dx::Vector{Float64}
  dy::Vector{Float64}
  dz::Vector{Float64}
  w::Vector{Float64}
end

function StraightSegments(segs)
  get(f) = Float64[f(s) for s in segs]
  StraightSegments(get(s -> s.start[1]), get(s -> s.start[2]), get(s -> s.start[3]),
                   get(s -> s.direction[1]), get(s -> s.direction[2]), get(s -> s.direction[3]),
                   get(s -> 1e-7 * s.current))
end

# Same closed form as `sensitivity(::StraightAnalyticWire, r)`, branch-free so that it vectorises.
function sensitivity(S::StraightSegments, r::SVector{3, T}) where {T <: Real}
  Bx = By = Bz = zero(float(T))
  rx, ry, rz = r[1], r[2], r[3]
  @inbounds @simd for k in eachindex(S.sx)
    Lx, Ly, Lz = S.dx[k], S.dy[k], S.dz[k]
    R0x = rx - S.sx[k]; R0y = ry - S.sy[k]; R0z = rz - S.sz[k]
    R1x = R0x - Lx; R1y = R0y - Ly; R1z = R0z - Lz
    ax = Ly * R0z - Lz * R0y
    ay = Lz * R0x - Lx * R0z
    az = Lx * R0y - Ly * R0x
    a2 = ax * ax + ay * ay + az * az
    n0 = sqrt(R0x * R0x + R0y * R0y + R0z * R0z)
    n1 = sqrt(R1x * R1x + R1y * R1y + R1z * R1z)
    p = R0x * R1x + R0y * R1y + R0z * R1z
    n = n0 * n1
    beside = p < 0
    den = ifelse(beside, n * a2, n * (n + p))
    onWire = iszero(den)
    c = ifelse(onWire, zero(den), S.w[k] * (n0 + n1) * ifelse(beside, n - p, one(n)) / ifelse(onWire, one(den), den))
    Bx += c * ax
    By += c * ay
    Bz += c * az
  end
  return SVector(Bx, By, Bz)
end

"""
    CompositeWire(wires)

Sum of analytic wire segments. `wires` keeps the segments in their given order; for the
sensitivity, straight segments are stored in struct-of-arrays form and the remaining segments
in a vector narrowed to the union of their concrete types.
"""
struct CompositeWire{W <: AbstractVector, O <: AbstractVector}
  wires::W
  straight::StraightSegments
  others::O
end

function _narrow(v)
  U = isempty(v) ? AbstractAnalyticWire : Union{unique(typeof.(v))...}
  return convert(Vector{U}, v)
end

function CompositeWire(wires::AbstractVector)
  isStraight = [w isa StraightAnalyticWire for w in wires]
  return CompositeWire(_narrow(wires), StraightSegments(wires[isStraight]), _narrow(wires[.!isStraight]))
end

CompositeWire(wires...) = CompositeWire(collect(wires))

function sensitivity(wire::CompositeWire, r::SVector{3, T}) where {T <: Real}
  B = sensitivity(wire.straight, r)
  for w in wire.others
    B += sensitivity(w, r)
  end
  return B
end
