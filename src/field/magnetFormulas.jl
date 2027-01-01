# Closed-form fields of uniformly magnetized bodies in their own coordinates. All functions are
# generic in the number type, so that ForwardDiff can differentiate them.

"""
    dipoleField(m, r) -> B [T]

Flux density of a magnetic moment `m` [A m²] at the displacement `r` [m] from it.
"""
function dipoleField(m::AbstractVector, r::AbstractVector)
  r2 = dot(r, r)
  return 1e-7 / (r2 * sqrt(r2)) * (3 * dot(m, r) / r2 * r - m)
end

# atan(a b1 / (n R1)) − atan(a b2 / (n R2)), joined into one arctangent: finite in value and
# derivative for n = 0 and a = 0.
function _angleDifference(n, a, b1, b2)
  R1, R2 = sqrt(n^2 + a^2 + b1^2), sqrt(n^2 + a^2 + b2^2)
  y = n * a * (b1 * R2 - b2 * R1)
  x = n^2 * R1 * R2 + a^2 * b1 * b2
  return x^2 + y^2 <= 0 ? zero(y) : atan(y, x)
end

# Solid angle of a rectangular face at the distance n, with the edges at a[1] > a[2] and b[1] > b[2]
# as seen from the point. Corners are joined in pairs across the edge line that is nearer to the
# point, because single corners have no limit on that line.
function _solidAngle(n, a, b)
  if min(abs(a[1]), abs(a[2])) <= min(abs(b[1]), abs(b[2]))
    return _angleDifference(n, a[1], b[1], b[2]) - _angleDifference(n, a[2], b[1], b[2])
  end
  return _angleDifference(n, b[1], a[1], a[2]) - _angleDifference(n, b[2], a[1], a[2])
end

# log((R1 + b1) / (R2 + b2)) with R = √(s2 + b²), b1 > b2: the line charge of one edge, written without
# cancellation for points beyond either end. Infinite only on the edge itself.
function _edgeLog(s2, b1, b2, R1, R2)
  b1 <= 0 && return log((R2 - b2) / (R1 - b1))
  b2 >= 0 && return log((R1 + b1) / (R2 + b2))
  return log((R1 + b1) * (R2 - b2) / s2)
end

"""
    cuboidTensor(r, h) -> SMatrix{3,3}

Field of a uniformly magnetized cuboid with the half edges `h`, centred at the origin: `T * J` is
μ₀H at `r` for the polarization `J` [T]. Inside, B = T J + J. `-T` at the centre of a cube is its
demagnetizing factor, 1/3 on the diagonal.
"""
function cuboidTensor(r::SVector{3}, h::SVector{3})
  # Surface charges J·n on the faces. Index 1 is the upper, 2 the lower side of the sum, so that
  # coordinates with index 1 are the larger ones.
  lo = r - h
  hi = r + h
  X, Y, Z = (hi[1], lo[1]), (hi[2], lo[2]), (hi[3], lo[3])
  R(i, j, k) = sqrt(X[i]^2 + Y[j]^2 + Z[k]^2)
  xx = _solidAngle(X[2], Y, Z) - _solidAngle(X[1], Y, Z)
  yy = _solidAngle(Y[2], X, Z) - _solidAngle(Y[1], X, Z)
  zz = _solidAngle(Z[2], X, Y) - _solidAngle(Z[1], X, Y)
  xy = xz = yz = zero(xx)
  for i in 1:2, j in 1:2
    s = i == j ? 1 : -1
    xy += s * _edgeLog(X[i]^2 + Y[j]^2, Z[1], Z[2], R(i, j, 1), R(i, j, 2))
    xz += s * _edgeLog(X[i]^2 + Z[j]^2, Y[1], Y[2], R(i, 1, j), R(i, 2, j))
    yz += s * _edgeLog(Y[i]^2 + Z[j]^2, X[1], X[2], R(1, i, j), R(2, i, j))
  end
  return SMatrix{3,3}(xx, xy, xz, xy, yy, yz, xz, yz, zz) / 4π
end

"""
    cel(kc, p, a, b)

Bulirsch's general complete elliptic integral
∫₀^{π/2} (a cos²φ + b sin²φ) / ((cos²φ + p sin²φ) √(cos²φ + kc² sin²φ)) dφ for `p > 0`.
"""
function cel(kc, p, a, b)
  k = abs(kc)
  em = one(k)
  e = k
  p = sqrt(p)
  b = b / p
  for _ in 1:40
    f = a
    a = a + b / p
    g = e / p
    b = 2 * (b + f * g)
    p = p + g
    g = em
    em = em + k
    # One step beyond the convergence of the value also settles the derivatives.
    abs(g - k) <= 1e-9 * g && break
    k = 2 * sqrt(e)
    e = k * em
  end
  return π / 2 * (b + a * em) / (em * (em + p))
end

# On-axis profile ζ/√(R² + ζ²) of the end at distance ζ, and its first two derivatives.
function _axisProfile(ζ, R)
  s2 = R^2 + ζ^2
  s = sqrt(s2)
  return ζ / s, R^2 / (s * s2), -3 * R^2 * ζ / (s * s2^2)
end

"""
    cylinderField(r, J, R, L) -> SVector{3}

Field of a uniformly magnetized cylinder of radius `R` and length `L` around the x axis, centred at
the origin, with the polarization `J` [T]: μ₀H at `r` outside and inside; inside, B = μ₀H + J.

Solenoid model for the axial part (Derby and Olbert, Am. J. Phys. 78, 229, 2010), surface charges
for the transverse part (Caciagli et al., J. Magn. Magn. Mater. 456, 423, 2018), both as complete
elliptic integrals. Close to the axis, where these divide by the distance from it, the first
terms of the expansion in that distance are exact to rounding.
"""
function cylinderField(r::SVector{3}, J::SVector{3}, R, L)
  x, y, z = r
  ζp, ζm = x + L / 2, x - L / 2
  ρ2 = y^2 + z^2
  inside = ρ2 < R^2 && abs(x) < L / 2
  if ρ2 < (1e-4 * R)^2
    fp, dfp, ddfp = _axisProfile(ζp, R)
    fm, dfm, ddfm = _axisProfile(ζm, R)
    f, df, ddf = fp - fm, dfp - dfm, ddfp - ddfm
    # axial: B = J/2 (f − ρ²/4 f'', −ρ/2 f')
    H = SVector(J[1] / 2 * (f - ρ2 / 4 * ddf) - inside * J[1], -J[1] / 4 * df * y, -J[1] / 4 * df * z)
    # transverse: μ₀H = ∇[(J⋅r) (ρ² f''/8 − f)] / 4, harmonic up to higher powers of ρ
    q = J[2] * y + J[3] * z
    g = ρ2 * ddf / 8 - f
    return H + SVector(-q * df, J[2] * g + q * ddf * y / 4, J[3] * g + q * ddf * z / 4) / 4
  end
  ρ = sqrt(ρ2)
  # The lateral surface itself is taken as its outside.
  ρ == R && (ρ = ρ + 1e-12 * R)
  αp, αm = 1 / sqrt(ζp^2 + (ρ + R)^2), 1 / sqrt(ζm^2 + (ρ + R)^2)
  βp, βm = ζp * αp, ζm * αm
  kp, km = sqrt(ζp^2 + (ρ - R)^2) * αp, sqrt(ζm^2 + (ρ - R)^2) * αm
  γ = (ρ - R) / (ρ + R)
  P1 = αp * cel(kp, one(kp), 1, -1) - αm * cel(km, one(km), 1, -1)
  cy, cz = y / ρ, z / ρ
  # axial part, as B of the equivalent solenoid
  Bx = R / (ρ + R) * (βp * cel(kp, γ^2, 1, -γ) - βm * cel(km, γ^2, 1, -γ))
  H = J[1] / π * SVector(Bx - inside * π, R * P1 * cy, R * P1 * cz)
  # transverse part, in the direction of the transverse polarization
  Jt = hypot(J[2], J[3])
  iszero(Jt) && return H
  c = (J[2] * cy + J[3] * cz)          # Jt cos φ
  s = (J[2] * cz - J[3] * cy)          # Jt sin φ
  Q3(k) = cel(k, one(k), 0, 1) - γ^2 * cel(k, γ^2, 0, 1)
  Q4(k) = γ * cel(k, γ^2, -1, 1) - cel(k, one(k), 1, -1)
  Hρ = R * c / (2π * ρ) * (βp * Q4(kp) - βm * Q4(km))
  Hφ = R * s / (π * ρ) * (βp * Q3(kp) - βm * Q3(km))
  Hx = R * c / π * P1
  return H + SVector(Hx, Hρ * cy - Hφ * cz, Hρ * cz + Hφ * cy)
end

# Nodes and weights on [-1, 1]
function _gaussLegendre(n)
  F = eigen(SymTridiagonal(zeros(n), [i / sqrt(4i^2 - 1) for i in 1:n-1]))
  return F.values, 2 .* F.vectors[1, :] .^ 2
end
