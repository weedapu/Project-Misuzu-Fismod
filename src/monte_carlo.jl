"""Run one stochastic radioactive-decay realization."""
function monte_carlo_decay(N0::Integer, decay_constant::Real, dt::Real, tmax::Real)
    N0 >= 0 || throw(ArgumentError("N0 must be non-negative"))
    decay_constant >= 0 || throw(ArgumentError("decay constant must be non-negative"))
    dt > 0 || throw(ArgumentError("dt must be positive"))
    tmax >= 0 || throw(ArgumentError("tmax must be non-negative"))
    nsteps_float = tmax / dt
    isapprox(nsteps_float, round(nsteps_float); atol=1e-10) ||
        throw(ArgumentError("tmax must be an integer multiple of dt"))

    nsteps = Int(round(nsteps_float))
    times = collect(0:nsteps) .* dt
    probability_decay = -expm1(-decay_constant * dt)
    alive = trues(N0)
    remaining = zeros(Int, nsteps + 1)
    remaining[1] = N0

    for step in 1:nsteps
        @inbounds for atom in eachindex(alive)
            if alive[atom] && rand() < probability_decay
                alive[atom] = false
            end
        end
        remaining[step + 1] = count(identity, alive)
    end
    return times, remaining
end

"""Run M independent realizations and calculate ensemble statistics."""
function repeated_monte_carlo_decay(N0, decay_constant, dt, tmax, M::Integer)
    M > 1 || throw(ArgumentError("M must be at least 2 to calculate sample standard deviation"))
    times, first_trial = monte_carlo_decay(N0, decay_constant, dt, tmax)
    results = Matrix{Int}(undef, length(times), M)
    results[:, 1] = first_trial
    for trial in 2:M
        _, trial_atoms = monte_carlo_decay(N0, decay_constant, dt, tmax)
        results[:, trial] = trial_atoms
    end
    mean_atoms = vec(mean(results, dims=2))
    std_atoms = vec(std(results, dims=2))
    return times, results, mean_atoms, std_atoms
end
