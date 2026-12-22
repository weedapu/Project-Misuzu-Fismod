# ============================================================
# PROJECT MISUZU - FISMOD
# Radioactive Decay: analytical, Monte Carlo, and statistics
# ============================================================

using Pkg
Pkg.activate(@__DIR__)
using Plots
using Statistics
using Random

include(joinpath(@__DIR__, "src", "analytical.jl"))
include(joinpath(@__DIR__, "src", "monte_carlo.jl"))
include(joinpath(@__DIR__, "src", "statistics.jl"))
include(joinpath(@__DIR__, "src", "distributions.jl"))

# --------------------------- Parameters ----------------------
const N0 = 1000
const HALF_LIFE = 10.0       # seconds
const DECAY_CONSTANT = log(2) / HALF_LIFE
const DT = 0.5               # seconds
const TMAX = 50.0            # seconds
const M = 1000               # independent Monte Carlo trials
const OBSERVATION_TIME = 50.0
const RANDOM_SEED = 42

0 <= OBSERVATION_TIME <= TMAX || error("OBSERVATION_TIME must be between 0 and TMAX")
isapprox(OBSERVATION_TIME / DT, round(OBSERVATION_TIME / DT); atol=1e-10) ||
    error("OBSERVATION_TIME must lie on the DT time grid")

Random.seed!(RANDOM_SEED)
mkpath(joinpath(@__DIR__, "results"))
result_path(name) = joinpath(@__DIR__, "results", name)

# --------------------------- Stage 1 --------------------------
println("\n=== ANALYTICAL MODEL ===")
println("Initial nuclei : $N0")
println("Half-life      : $HALF_LIFE s")
println("Decay constant : $DECAY_CONSTANT s^-1")

analytic_times = collect(0.0:10.0:100.0)
analytic_atoms = radioactive_decay(N0, DECAY_CONSTANT, analytic_times)
for (t, n) in zip(analytic_times, analytic_atoms)
    println("$(t) s | $(round(n, digits=2))")
end

p_analytic = plot(analytic_times, analytic_atoms;
    xlabel="Time (s)", ylabel="Remaining nuclei",
    title="Analytical Radioactive Decay", label="Analytical model", linewidth=3)
savefig(p_analytic, result_path("radioactive_decay.png"))

# --------------------------- Stages 2-3 -----------------------
times, results, mean_atoms, std_atoms = repeated_monte_carlo_decay(
    N0, DECAY_CONSTANT, DT, TMAX, M)
theory_atoms = radioactive_decay(N0, DECAY_CONSTANT, times)

println("\n=== REPEATED MONTE CARLO ===")
println("Trials: $M")
println("Time | Theory | MC mean | MC std")
for t in 0.0:10.0:TMAX
    idx = Int(round(t / DT)) + 1
    println("$t | $(round(theory_atoms[idx], digits=3)) | $(round(mean_atoms[idx], digits=3)) | $(round(std_atoms[idx], digits=3))")
end

errors = relative_error_percent(mean_atoms, theory_atoms)
println("\nRelative error at t=$(TMAX) s: $(round(errors[end], digits=4)) %")

p_mean = plot(times, theory_atoms; label="Analytical model", linewidth=3,
    xlabel="Time (s)", ylabel="Remaining nuclei",
    title="Analytical vs Repeated Monte Carlo")
plot!(p_mean, times, mean_atoms; ribbon=std_atoms, fillalpha=0.2,
    label="MC mean ± 1σ", linewidth=2)
savefig(p_mean, result_path("repeated_monte_carlo.png"))

p_trials = plot(; xlabel="Time (s)", ylabel="Remaining nuclei",
    title="Individual Monte Carlo Trials", label=false)
for trial in 1:min(M, 100)
    plot!(p_trials, times, results[:, trial]; alpha=0.15, label=false)
end
plot!(p_trials, times, theory_atoms; linewidth=3, label="Analytical model")
savefig(p_trials, result_path("individual_trials.png"))

# --------------------------- Stage 4 --------------------------
obs_idx = Int(round(OBSERVATION_TIME / DT)) + 1
final_atoms = results[obs_idx, :]
survival_probability = exp(-DECAY_CONSTANT * OBSERVATION_TIME)
mu = N0 * survival_probability

println("\n=== DISTRIBUTION AT t=$(OBSERVATION_TIME) s ===")
println("Empirical mean : $(mean(final_atoms))")
println("Empirical std  : $(std(final_atoms))")
println("Theoretical mean: $mu")

p_hist = histogram(final_atoms; bins=12, normalize=:pdf,
    xlabel="Remaining nuclei", ylabel="Probability density",
    title="Monte Carlo Distribution", label="Monte Carlo")
savefig(p_hist, result_path("decay_distribution.png"))

binomial_prob = binomial_distribution(N0, survival_probability)
poisson_prob = poisson_distribution(mu, N0)
k_values = 0:N0

p_binomial = plot(k_values, binomial_prob; seriestype=:sticks,
    xlabel="Remaining nuclei", ylabel="Probability",
    title="Theoretical Binomial Distribution", label="Binomial", xlims=(0, 70))
savefig(p_binomial, result_path("binomial_distribution.png"))

empirical_prob = [count(==(k), final_atoms) / M for k in k_values]
p_mc_binomial = plot(k_values, binomial_prob; seriestype=:sticks,
    xlabel="Remaining nuclei", ylabel="Probability",
    title="Monte Carlo vs Binomial", label="Binomial theory", xlims=(0, 70))
observed = findall(>(0), empirical_prob)
scatter!(p_mc_binomial, k_values[observed], empirical_prob[observed];
    label="Monte Carlo", markersize=3)
savefig(p_mc_binomial, result_path("monte_carlo_vs_binomial.png"))

# --------------------------- Stage 5 --------------------------
# The Poisson vector is evaluated on the same support k=0:N0.
mean_binomial = sum(k_values .* binomial_prob)
mean_poisson = sum(k_values .* poisson_prob)
var_binomial = sum((k_values .- mean_binomial).^2 .* binomial_prob)
var_poisson = sum((k_values .- mean_poisson).^2 .* poisson_prob)
tvd = total_variation_distance(binomial_prob, poisson_prob)

println("\n=== QUANTITATIVE VALIDATION ===")
println("Mean     | Binomial: $mean_binomial | Poisson: $mean_poisson")
println("Variance | Binomial: $var_binomial | Poisson: $var_poisson")
println("TVD      | $tvd")
println("PMF sum  | Binomial: $(sum(binomial_prob)) | Poisson: $(sum(poisson_prob))")

p_compare = plot(0:70, binomial_prob[1:71]; seriestype=:sticks,
    xlabel="Remaining nuclei", ylabel="Probability",
    title="Binomial vs Poisson", label="Binomial", xlims=(10, 55))
scatter!(p_compare, 0:70, poisson_prob[1:71]; label="Poisson", markersize=3)
savefig(p_compare, result_path("binomial_vs_poisson.png"))

p_difference = plot(0:70, abs.(binomial_prob[1:71] .- poisson_prob[1:71]);
    xlabel="Remaining nuclei", ylabel="Absolute probability difference",
    title="Binomial-Poisson Difference", label="Absolute difference")
savefig(p_difference, result_path("probability_difference.png"))

println("\nAll plots saved in: $(result_path(""))")
