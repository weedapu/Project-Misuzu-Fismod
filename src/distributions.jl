"""Binomial probability mass function for k = 0:n, evaluated recursively."""
function binomial_distribution(n::Integer, q::Real)
    n >= 0 || throw(ArgumentError("n must be non-negative"))
    0 <= q <= 1 || throw(ArgumentError("q must be between 0 and 1"))
    probabilities = zeros(Float64, n + 1)
    if q == 0
        probabilities[1] = 1.0
    elseif q == 1
        probabilities[end] = 1.0
    else
        probabilities[1] = exp(n * log1p(-q))
        for k in 0:n-1
            probabilities[k+2] = probabilities[k+1] * ((n-k)/(k+1)) * (q/(1-q))
        end
    end
    return probabilities
end

"""Poisson probability mass function for k = 0:nmax."""
function poisson_distribution(mu::Real, nmax::Integer)
    mu >= 0 || throw(ArgumentError("mu must be non-negative"))
    nmax >= 0 || throw(ArgumentError("nmax must be non-negative"))
    probabilities = zeros(Float64, nmax + 1)
    probabilities[1] = exp(-mu)
    for k in 1:nmax
        probabilities[k+1] = probabilities[k] * mu / k
    end
    return probabilities
end
