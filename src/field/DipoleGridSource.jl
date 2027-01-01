export DipoleGridSource, AbstractPermanentMagnet

# Field sources represented as a grid of magnetic dipoles.
abstract type DipoleGridSource <: AbstractField end

# Sources with a fixed magnetization.
abstract type AbstractPermanentMagnet <: DipoleGridSource end

function Base.getindex(c::DipoleGridSource, pos::AbstractVector)
  posLocal = inv(c.c)(pos)
  positions, dV = getGrid(c)
  # μ₀ = 4π·1e-7  ⇒  prefactor c.magnetization·dV/μ₀ gives the dipole moment per cell
  dipoleMoment = c.magnetization * dV / (4*pi*1e-7)
  B = _dipoleFieldInner(positions, dipoleMoment, posLocal)
  return c.c.R * (1e-7 * B)
end

"""
    _dipoleFieldInner(positions, dipoleMoment, posLocal) -> SVector{3, T}

Type-stable inner loop for a uniform grid of x-aligned dipoles (e.g. a
`PermanentMagnetCuboid`). `dipoleMoment` is the (scalar) dipole moment of a
single cell, `positions` is the 3×N matrix of cell centres in local
coordinates and `posLocal` is the evaluation point in local coordinates.
The element type `T = eltype(posLocal)` flows through, so the function is fully
differentiable (e.g. via `ForwardDiff.Dual`) without `Float64` barriers.
"""
function _dipoleFieldInner(positions::Matrix{Float64}, dipoleMoment::Float64, posLocal)
  T = eltype(posLocal)
  px, py, pz = posLocal[1], posLocal[2], posLocal[3]
  N = size(positions, 2)
  Bx = zero(T)
  By = zero(T)
  Bz = zero(T)
  m = T(dipoleMoment)
  threshold2 = T((1e-12)^2)
  @inbounds for l in 1:N
    rx = px - positions[1, l]
    ry = py - positions[2, l]
    rz = pz - positions[3, l]
    r2 = rx*rx + ry*ry + rz*rz
    if r2 > threshold2
      inv_r3 = one(T) / (r2 * sqrt(r2))
      inv_r5 = inv_r3 / r2
      # M = (m, 0, 0)  ⇒  dot(r, M) = m·rx
      Bx += (3*rx*rx*inv_r5 - inv_r3) * m
      By += (3*ry*rx*inv_r5) * m
      Bz += (3*rz*rx*inv_r5) * m
    end
  end
  return SVector{3, T}(Bx, By, Bz)
end

function toDict(c::DipoleGridSource)
  params = invoke(toDict, Tuple{AbstractField}, c)
  return params
end
