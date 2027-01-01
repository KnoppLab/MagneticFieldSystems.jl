export StraightAnalyticWire

"""
    StraightAnalyticWire(start, direction, current = 1)

Straight wire segment from `start` to `start + direction` carrying `current` (relative weight;
the coil multiplies by its turn count and current). Sensitivity is the closed-form Biot–Savart
field of a finite segment, evaluated directly in global coordinates; it is generic in the
element type of the evaluation point, so ForwardDiff can differentiate through it.
"""
struct StraightAnalyticWire{T <: AbstractFloat} <: AbstractAnalyticWire
    start::SVector{3, T}
    direction::SVector{3, T}
    current::T
    function StraightAnalyticWire{T}(start, direction, current) where {T <: AbstractFloat}
        iszero(direction) && throw(DomainError(direction, "Direction vector cannot be zero."))
        new{T}(start, direction, current)
    end
end

StraightAnalyticWire(start::SVector{3, T}, direction::SVector{3, T}, current::T = one(T)) where {T <: AbstractFloat} =
    StraightAnalyticWire{T}(start, direction, current)

function pos(wire::StraightAnalyticWire{T}, t::T) where T <: AbstractFloat
    check_t(t)
    return wire.start + t * wire.direction
end

function tangent(wire::StraightAnalyticWire{T}, t::T) where T <: AbstractFloat
    check_t(t)
    return wire.direction
end

# B per unit current [T/A] with R₀, R₁ the vectors from the segment ends to r and p = R₀·R₁:
#   μ₀/4π · L×R₀ · (|R₀| + |R₁|) / (|R₀||R₁| (|R₀||R₁| + p)).
# Beside the segment p < 0 and the last factor cancels; there the identity
# (|R₀||R₁| + p)(|R₀||R₁| − p) = |L×R₀|² gives it without loss of accuracy. On the segment itself
# the field is undefined and taken as zero.
function sensitivity(wire::StraightAnalyticWire, r::SVector{3})
    L = wire.direction
    R0 = r - wire.start
    R1 = R0 - L
    a = cross(L, R0)
    n0, n1, p = norm(R0), norm(R1), dot(R0, R1)
    n = n0 * n1
    if p < 0
        a2 = dot(a, a)
        iszero(a2) && return zero(a)
        g = (n - p) / a2
    else
        iszero(n) && return zero(a)
        g = 1 / (n + p)
    end
    return (1e-7 * wire.current * (n0 + n1) / n * g) * a
end
