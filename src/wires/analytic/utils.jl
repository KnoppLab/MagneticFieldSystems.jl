function check_t(t::T) where T <: AbstractFloat
    if t < 0.0 || t > 1.0
        throw(DomainError("Parameter t must be between 0 and 1"))
    end
end