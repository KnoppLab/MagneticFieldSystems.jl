# Incomplete elliptic integrals F(φ|m) and E(φ|m) (parameter m = k²) via Carlson's symmetric
# forms R_F and R_D (Carlson, Numer. Algorithms 10 (1995) 13–26). Plain arithmetic only, so the
# functions are generic in the number type and ForwardDiff differentiates through them.
# Duplication stops once the scaled deviations fall below the thresholds; the truncated series
# is then accurate to about 1e-16.

function _carlsonRF(x, y, z)
  while true
    sx, sy, sz = sqrt(x), sqrt(y), sqrt(z)
    λ = sx * sy + sy * sz + sz * sx
    x, y, z = (x + λ) / 4, (y + λ) / 4, (z + λ) / 4
    A = (x + y + z) / 3
    X = 1 - x / A
    Y = 1 - y / A
    Z = -(X + Y)
    if max(abs(X), abs(Y), abs(Z)) < 0.0025
      E2 = X * Y - Z^2
      E3 = X * Y * Z
      return (1 - E2 / 10 + E3 / 14 + E2^2 / 24 - 3 * E2 * E3 / 44) / sqrt(A)
    end
  end
end

function _carlsonRD(x, y, z)
  s = zero(x + y + z)
  fac = one(s)
  while true
    sx, sy, sz = sqrt(x), sqrt(y), sqrt(z)
    λ = sx * sy + sy * sz + sz * sx
    s += fac / (sz * (z + λ))
    fac /= 4
    x, y, z = (x + λ) / 4, (y + λ) / 4, (z + λ) / 4
    A = (x + y + 3z) / 5
    X = (A - x) / A
    Y = (A - y) / A
    Z = -(X + Y) / 3
    if max(abs(X), abs(Y), abs(Z)) < 0.0015
      ea = X * Y
      eb = Z^2
      ec = ea - eb
      ed = ea - 6eb
      ee = ed + 2ec
      return 3s + fac * (1 + ed * (-3 / 14 + 9 / 88 * ed - 9 / 52 * Z * ee) +
                         Z * (ee / 6 + Z * (-9 / 22 * ec + 3 / 26 * Z * ea))) / (A * sqrt(A))
    end
  end
end

# F and E on the principal branch |φ| ≤ π/2
function _ellipticFE0(φ, m)
  s, c = sincos(φ)
  Δ2 = 1 - m * s^2
  F = s * _carlsonRF(c^2, Δ2, one(Δ2))
  E = F - m * s^3 * _carlsonRD(c^2, Δ2, one(Δ2)) / 3
  return F, E
end

"""
    ellipticFE(φ, m) -> (F(φ|m), E(φ|m))

Incomplete elliptic integrals of the first and second kind for any real amplitude, using
F(φ + kπ) = F(φ) + 2k K(m) and the same for E.
"""
function ellipticFE(φ, m)
  k = round(Int, φ / π)
  F0, E0 = _ellipticFE0(φ - k * π, m)
  iszero(k) && return F0, E0
  K, Ec = _ellipticFE0(oftype(F0, π) / 2, m)
  return F0 + 2k * K, E0 + 2k * Ec
end

"""
    ellipticPiMM(φ, m)

Π(m; φ|m), the incomplete integral of the third kind with characteristic equal to the
parameter, via Π(m; φ|m) = (E(φ|m) − m sin φ cos φ / √(1 − m sin²φ)) / (1 − m).
"""
function ellipticPiMM(φ, m)
  _, E = ellipticFE(φ, m)
  s, c = sincos(φ)
  return (E - m * s * c / sqrt(1 - m * s^2)) / (1 - m)
end
