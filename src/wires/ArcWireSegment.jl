export ArcWireSegment, sensitivity

"""
    ArcWireSegment(rho, theta_start, theta_end)

Circular arc of radius `rho` in the local x-y plane around the z axis, from `theta_start` to
`theta_end`. Its sensitivity is the closed-form Biot–Savart field in terms of incomplete
elliptic integrals; it is generic in the element type of the evaluation point.
"""
struct ArcWireSegment{T<:AbstractFloat}
    rho::T
    theta_start::T
    theta_end::T
end

m(arc::ArcWireSegment, r::Cylindrical) = 4 * arc.rho * r.r / ((arc.rho + r.r)^2 + r.z^2)

f3(arc::ArcWireSegment, r::Cylindrical, theta) =
    1 / sqrt(r.r^2 + arc.rho^2 + r.z^2 - 2 * arc.rho * r.r * cos(theta - r.θ))

# Antiderivatives of the radial (f4) and axial (f5) field components in theta. Both need
# F(φ|m) and Π(m; φ|m) at the amplitude φ = (theta − θ − π)/2, which leaves the principal
# branch as theta and the point azimuth θ vary; `ellipticFE` handles any amplitude.
function f45(arc::ArcWireSegment, r::Cylindrical, theta)
    _m = m(arc, r)
    φ = (theta - r.θ - pi) / 2
    F, E = ellipticFE(φ, _m)
    s, c = sincos(φ)
    Π = (E - _m * s * c / sqrt(1 - _m * s^2)) / (1 - _m)
    d2 = (r.r + arc.rho)^2 + r.z^2
    d = sqrt(d2)
    f4 = (arc.rho^2 + r.r^2 + r.z^2) / (d2 * d) * Π - F / d
    f5 = -(r.r^2 - arc.rho^2 + r.z^2) / (d2 * d) * Π + F / d
    return f4, f5
end

function f(arc::ArcWireSegment, r::Cylindrical, theta, e_theta, e_rho, e_z)
    f4, f5 = f45(arc, r, theta)
    return r.z / r.r * f4 * e_rho - r.z / r.r * f3(arc, r, theta) * e_theta + f5 * e_z
end

# Close to the arc axis the general form loses accuracy (it divides by the distance r.r), in the
# derivatives even more than in the field. There Biot–Savart is expanded to first order in the
# distance from the axis and integrated in closed form, which gives the field and its first
# derivatives on the axis exactly.
function sensitivityNearAxis(arc::ArcWireSegment, r::SVector{3})
    x, y, z = r
    ρ = arc.rho
    s1, c1 = sincos(arc.theta_start)
    s2, c2 = sincos(arc.theta_end)
    Δ = arc.theta_end - arc.theta_start
    C, S = s2 - s1, c1 - c2                        # ∫cos, ∫sin
    CC = (Δ + s2 * c2 - s1 * c1) / 2               # ∫cos²
    SS, CS = Δ - CC, (s2^2 - s1^2) / 2             # ∫sin², ∫sin·cos
    d2 = ρ^2 + z^2
    q = 3ρ / d2
    k = 1e-7 * ρ / (d2 * sqrt(d2))
    return k * SVector(z * (C + q * (x * CC + y * CS)),
                       z * (S + q * (x * CS + y * SS)),
                       ρ * Δ + (ρ * q - 1) * (x * C + y * S))
end

nearAxis(arc::ArcWireSegment, x, y) = x^2 + y^2 < (3e-6 * arc.rho)^2

function sensitivityOffAxis(arc::ArcWireSegment, r::Cylindrical)
    s, c = sincos(r.θ)
    z0 = zero(s)
    e_theta = SVector(-s, c, z0)
    e_rho = SVector(c, s, z0)
    e_z = SVector(z0, z0, one(z0))
    return 1e-7 * (f(arc, r, arc.theta_end, e_theta, e_rho, e_z) -
                   f(arc, r, arc.theta_start, e_theta, e_rho, e_z))
end

isFullCircle(arc::ArcWireSegment) = abs(abs(arc.theta_end - arc.theta_start) - 2π) < 1e-12

# A full circle needs complete elliptic integrals only. Written with `cel`, the components do not
# cancel near the axis (compare Ortner et al., Magnetism 3, 11, 2023).
function sensitivityCircle(arc::ArcWireSegment, r::SVector{3})
    x, y, z = r
    a = arc.rho
    ρ = sqrt(x^2 + y^2)
    β2 = (a + ρ)^2 + z^2
    β = sqrt(β2)
    kc = sqrt((a - ρ)^2 + z^2) / β
    C = cel(kc, kc^2, SVector(-one(ρ), a + ρ), SVector(one(ρ), a - ρ))
    k = copysign(4e-7, arc.theta_end - arc.theta_start) * a / (β2 * β)
    Bρ = k * z * C[1] / ρ
    return SVector(Bρ * x, Bρ * y, k * C[2])
end

function sensitivity(arc::ArcWireSegment, r::SVector{3})
    nearAxis(arc, r[1], r[2]) && return sensitivityNearAxis(arc, r)
    isFullCircle(arc) && return sensitivityCircle(arc, r)
    return sensitivityOffAxis(arc, CylindricalFromCartesian()(r))
end

sensitivity(arc::ArcWireSegment, r::Cylindrical) = sensitivity(arc, CartesianFromCylindrical()(r))
