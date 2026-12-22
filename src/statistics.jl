"""Theoretical mean and standard deviation of surviving nuclei."""
function binomial_moments(N0::Integer, survival_probability::Real)
    q = survival_probability
    return N0 * q, sqrt(N0 * q * (1 - q))
end

"""Relative error in percent, with zero-safe handling."""
function relative_error_percent(estimate, reference)
    return [iszero(r) ? (iszero(e) ? 0.0 : Inf) : abs((e-r)/r)*100
            for (e, r) in zip(estimate, reference)]
end

"""Total variation distance between two discrete probability vectors."""
total_variation_distance(p, q) = 0.5 * sum(abs.(p .- q))
