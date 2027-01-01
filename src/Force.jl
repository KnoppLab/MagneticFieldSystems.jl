export force, torque

# Nodes and weights on [-L/2, L/2], in panels that are about as long as `short`: a long body is not
# resolved by a few points along its whole length.
function _panelNodes(L, short, n)
  k = clamp(round(Int, L / short), 1, 20)
  x, w = _gaussLegendre(n)
  h = L / 2k
  return [(-L / 2 + (2p - 1 + x[i]) * h, w[i] * h) for p in 1:k for i in 1:n]
end

# Points (own axes) and volume weights of a quadrature over the body. The mean of the field and its
# gradient over a sphere is the value at the centre, because both are harmonic.
_volumeNodes(m::PermanentMagnetSphere, n) = [(zero(SVector{3,Float64}), volume(m))]
function _volumeNodes(m::PermanentMagnetCuboid, n)
  short = min(m.length, m.width, m.height)
  X, Y, Z = (_panelNodes(L, short, n) for L in (m.length, m.width, m.height))
  return [(SVector(x, y, z), a * b * c) for (x, a) in X for (y, b) in Y for (z, c) in Z]
end
function _volumeNodes(m::PermanentMagnetCylinder, n)
  a, b = m.innerRadius^2, m.radius^2      # Gauss in ρ², equidistant in the angle
  nφ = 4n
  X = _panelNodes(m.length, 2 * (m.radius - m.innerRadius), n)
  Q = _panelNodes(b - a, b - a, n)
  return [(SVector(x, sqrt((a + b) / 2 + q) * cospi(2k / nφ), sqrt((a + b) / 2 + q) * sinpi(2k / nφ)), wx * wq * π / nφ)
          for (x, wx) in X for (q, wq) in Q for k in 1:nφ]
end

# Force and torque about `about` as sums over volume elements with moment dm, or wire elements I dl,
# with the sums of the magnitudes of their contributions.
function _forceTorque(m::AbstractPermanentMagnet, field, about, n)
  F = T = zero(SVector{3,Float64})
  sF = sT = 0.0
  M = m.c.R * m.magnetization / μ₀
  for (p, dV) in _volumeNodes(m, n)
    r = m.c(p)
    dm = M * dV
    dF = transpose(fieldJacobian(field, r)) * dm
    dT = cross(r - about, dF) + cross(dm, SVector{3}(field[r]))
    F += dF; sF += norm(dF)
    T += dT; sT += norm(dT)
  end
  return (F, T), (sF, sT)
end

# Points and area weights of a quadrature over a triangle, as a square with one side collapsed
function _triangleNodes(t, n)
  x, w = _gaussLegendre(n)
  area = norm(cross(t.b - t.a, t.c - t.a)) / 2
  return ((t.a + (1 + x[i]) / 2 * (t.b - t.a + (1 + x[j]) / 2 * (t.c - t.b)), area * w[i] * w[j] * (1 + x[i]) / 4)
          for i in 1:n for j in 1:n)
end

# For a uniform magnetization, the volume integrals of (M⋅∇)B and its moment equal those of B over the
# surface charges M⋅n.
function _forceTorque(m::PermanentMagnetMesh, field, about, n)
  F = T = zero(SVector{3,Float64})
  sF = sT = 0.0
  for t in m.triangles
    iszero(t.σ) && continue
    for (p, dA) in _triangleNodes(t, n)
      r = m.c(p)
      dF = t.σ / μ₀ * dA * SVector{3}(field[r])
      dT = cross(r - about, dF)
      F += dF; sF += norm(dF)
      T += dT; sT += norm(dT)
    end
  end
  return (F, T), (sF, sT)
end

function _forceTorque(c::AbstractCoil, field, about)
  F = T = zero(SVector{3,Float64})
  wire = getDiscreteWire(c)
  for k in axes(wire.positions, 2)
    r = c.c(SVector{3}(wire.positions[1, k], wire.positions[2, k], wire.positions[3, k]))
    dl = c.c.R * SVector{3}(wire.paths[1, k], wire.paths[2, k], wire.paths[3, k])
    dF = c.I * windings(c) * cross(dl, SVector{3}(field[r]))
    F += dF
    T += cross(r - about, dF)
  end
  return F, T
end

# Component `k` of (force, torque), refined until it changes by less than `rtol`. Contributions that cancel each other
# to less than a millionth of their magnitudes count as zero.
function _refined(m::AbstractPermanentMagnet, field, about, rtol, k)
  previous = _forceTorque(m, field, about, 3)[1][k]
  change = Inf
  for n in (5, 8, 12, 18)
    values, magnitudes = _forceTorque(m, field, about, n)
    change = norm(values[k] - previous)
    previous = values[k]
    (change <= rtol * norm(previous) || change <= 1e-6 * magnitudes[k]) && return previous
    m isa PermanentMagnetSphere && return previous
  end
  @warn "$(k == 1 ? "force" : "torque") on $(m.name) reached a relative accuracy of $(round(change / norm(previous); sigdigits = 2)), not $rtol: the bodies almost touch or overlap"
  return previous
end

_refined(c::AbstractCoil, field, about, rtol, k) = _forceTorque(c, field, about)[k]

"""
    force(body, field; rtol = 1e-3) -> SVector{3} [N]

Force of an external `field` on a permanent magnet or a coil with its present current. `field` must
not contain the body itself. For magnets, the integral over the body is refined until it changes by
less than `rtol`; a warning appears if that is not reached. For coils, the accuracy follows from the
segments of the wire.
"""
force(body::Union{AbstractPermanentMagnet,AbstractCoil}, field::AbstractField; rtol = 1e-3) =
  _refined(body, field, body.c.t, rtol, 1)

"""
    torque(body, field; about = body.c.t, rtol = 1e-3) -> SVector{3} [N m]

Torque of an external `field` on a permanent magnet or a coil about the point `about`, by default
the origin of its coordinate system. See [`force`](@ref).
"""
torque(body::Union{AbstractPermanentMagnet,AbstractCoil}, field::AbstractField; about = body.c.t, rtol = 1e-3) =
  _refined(body, field, SVector{3,Float64}(about), rtol, 2)
