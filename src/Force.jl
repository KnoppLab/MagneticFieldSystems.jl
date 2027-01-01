export force, torque

# Points (own axes) and volume weights of a quadrature over the body. The mean of the field and its
# gradient over a sphere is the value at the centre, because both are harmonic.
_volumeNodes(m::PermanentMagnetSphere, n) = [(zero(SVector{3,Float64}), volume(m))]
function _volumeNodes(m::PermanentMagnetCuboid, n)
  x, w = _gaussLegendre(n)
  h = SVector(m.length, m.width, m.height) / 2
  return vec([(h .* SVector(x[i], x[j], x[k]), prod(h) * w[i] * w[j] * w[k]) for i in 1:n, j in 1:n, k in 1:n])
end
function _volumeNodes(m::PermanentMagnetCylinder, n)
  x, w = _gaussLegendre(n)
  a, b = m.innerRadius^2, m.radius^2      # Gauss in ρ², equidistant in the angle
  nφ = 4n
  return vec([begin
      ρ = sqrt(a + (b - a) * (x[j] + 1) / 2)
      φ = 2π * (k - 0.5) / nφ
      (SVector(m.length / 2 * x[i], ρ * cos(φ), ρ * sin(φ)), m.length / 2 * w[i] * (b - a) / 4 * w[j] * 2π / nφ)
    end for i in 1:n, j in 1:n, k in 1:nφ])
end

# Force and torque about `about` as sums over volume elements with moment dm, or wire elements I dl.
function _forceTorque(m::AbstractPermanentMagnet, field, about, n)
  F = T = zero(SVector{3,Float64})
  M = m.c.R * m.magnetization / μ₀
  for (p, dV) in _volumeNodes(m, n)
    r = m.c(p)
    dm = M * dV
    dF = transpose(fieldJacobian(field, r)) * dm
    F += dF
    T += cross(r - about, dF) + cross(dm, SVector{3}(field[r]))
  end
  return F, T
end

function _forceTorque(c::AbstractCoil, field, about, n)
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

"""
    force(body, field; order = 6) -> SVector{3} [N]

Force of an external `field` on a permanent magnet or a coil with its present current. `field` must
not contain the body itself. For cuboid and cylinder magnets, `order` is the number of quadrature
points per direction; raise it for bodies that almost touch.
"""
force(body::Union{AbstractPermanentMagnet,AbstractCoil}, field::AbstractField; order = 6) =
  _forceTorque(body, field, body.c.t, order)[1]

"""
    torque(body, field; about = body.c.t, order = 6) -> SVector{3} [N m]

Torque of an external `field` on a permanent magnet or a coil about the point `about`, by default
the centre of the body. See [`force`](@ref).
"""
torque(body::Union{AbstractPermanentMagnet,AbstractCoil}, field::AbstractField; about = body.c.t, order = 6) =
  _forceTorque(body, field, SVector{3,Float64}(about), order)[2]
