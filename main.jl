# ==========================================
# PROJECT MISUZU - FISMOD
# Radioactive Decay Simulation
# ==========================================

using Plots
using Statistics
using Random

# ==========================================
# 1. PARAMETER SIMULASI
# ==========================================

N0 = 1000
T_half = 10.0

lambda = log(2) / T_half

dt = 0.5
tmax = 50.0

M = 1000

Random.seed!(42)


# ==========================================
# 2. FUNGSI MODEL ANALITIK
# ==========================================

function radioactive_decay(N0, lambda, t)

    return N0 * exp(-lambda * t)

end


# ==========================================
# 3. FUNGSI MONTE CARLO
# ==========================================

function monte_carlo_decay(N0, lambda, dt, tmax)

    p = 1 - exp(-lambda * dt)

    alive = trues(N0)

    nsteps = Int(round(tmax / dt))

    times = collect(0:dt:tmax)

    atoms = zeros(Int, nsteps + 1)

    atoms[1] = count(identity, alive)

    for step in 1:nsteps

        for i in eachindex(alive)

            if alive[i] && rand() < p

                alive[i] = false

            end

        end

        atoms[step + 1] = count(identity, alive)

    end

    return times, atoms

end


# ==========================================
# 4. REPEATED MONTE CARLO
# ==========================================


function repeated_monte_carlo_decay(
    N0, lambda, dt, tmax, M
)

    # Menentukan jumlah langkah simulasi
    nsteps = Int(round(tmax / dt))

    # Membuat rentang waktu sebelum perulangan
    times = collect(0:dt:tmax)

    # Membuat matriks hasil simulasi
    results = zeros(Int, nsteps + 1, M)

    # Melakukan simulasi berulang
    for trial in 1:M

        _, atoms = monte_carlo_decay(
            N0, lambda, dt, tmax
        )

        # Menyimpan hasil setiap percobaan
        results[:, trial] = atoms

    end

    # Menghitung rata-rata
    mean_atoms = vec(mean(results, dims=2))

    # Menghitung standar deviasi
    std_atoms = vec(std(results, dims=2))
    
    return times, results, mean_atoms, std_atoms

end



# ==========================================
# 5. TAHAP 1 - ANALYTICAL MODEL
# ==========================================

println("\n=== ANALYTICAL MODEL ===")

println("Initial atoms : ", N0)
println("Half-life     : ", T_half)
println("Lambda        : ", lambda)

time = collect(0:10:100)

atoms = radioactive_decay.(N0, lambda, time)

for i in eachindex(time)

    println(
        time[i], " s | ",
        round(atoms[i], digits=2)
    )

end


# ==========================================
# 6. TAHAP 2 - MONTE CARLO
# ==========================================

println("\n=== MONTE CARLO ===")

time_mc, atoms_mc = monte_carlo_decay(
    N0, lambda, dt, tmax
)

atoms_theory = radioactive_decay.(N0, lambda, time_mc)

for t in 0:10:tmax

    idx = Int(round(t / dt)) + 1

    println(
        t, " s | ",
        atoms_mc[idx]
    )

end


# ==========================================
# 7. TAHAP 3 - REPEATED MONTE CARLO
# ==========================================

println("\n=== REPEATED MONTE CARLO ===")

time_mc, results, mean_atoms, std_atoms =
    repeated_monte_carlo_decay(
        N0, lambda, dt, tmax, M
    )

println("Trials        : ", M)
println("Initial atoms : ", N0)

println("\nTime | Theory | MC Mean | Std Dev")

for t in 0:10:tmax

    idx = Int(round(t / dt)) + 1

    println(
        t, " | ",
        round(atoms_theory[idx], digits=2), " | ",
        round(mean_atoms[idx], digits=2), " | ",
        round(std_atoms[idx], digits=2)
    )

end


# ==========================================
# 8. ERROR ANALYSIS
# ==========================================

error_percent = abs.(
    (mean_atoms .- atoms_theory) ./
    atoms_theory
) .* 100

println("\n=== RELATIVE ERROR ===")

for t in 0:10:tmax

    idx = Int(round(t / dt)) + 1

    println(
        "Time ", t, " s : ",
        round(error_percent[idx], digits=3), "%"
    )

end


# ==========================================
# 9. VISUALIZATION
# ==========================================

p1 = plot(
    time_mc,
    atoms_theory,
    label="Analytical Model",
    linewidth=3,
    xlabel="Time (s)",
    ylabel="Remaining Atoms",
    title="Analytical vs Repeated Monte Carlo"
)

plot!(
    p1,
    time_mc,
    mean_atoms,
    ribbon=std_atoms,
    fillalpha=0.2,
    label="MC Mean ± 1σ",
    linewidth=2
)

display(p1)

savefig(p1, "repeated_monte_carlo.png")


# ==========================================
# 10. INDIVIDUAL MONTE CARLO TRIALS
# ==========================================

p2 = plot(
    xlabel="Time (s)",
    ylabel="Remaining Atoms",
    title="Individual Monte Carlo Trials",
    label=""
)

for trial in 1:M

    plot!(
        p2,
        time_mc,
        results[:, trial],
        alpha=0.15,
        label=""
    )

end

plot!(
    p2,
    time_mc,
    atoms_theory,
    linewidth=3,
    label="Analytical Model"
)

display(p2)

savefig(p2, "individual_trials.png")


# ==================================
# DEVIASI
# ==================================

idx = Int(round(50 / dt)) + 1

q = exp(-lambda * 50)

std_theory = sqrt(
    N0 * q * (1 - q)
)

println("=== STANDARD DEVIATION TEST ===")

println("Monte Carlo : ", std_atoms[idx])

println("Theory      : ", std_theory)



# ==========================================
# TAHAP 4: PROBABILITY DISTRIBUTION
# ==========================================

# Mengambil data atom tersisa pada t = 50 s

idx = Int(round(50 / dt)) + 1

final_atoms = results[idx, :]

# Membuat histogram

p4 = histogram(
    final_atoms,
    bins = 12,
    normalize = :pdf,
    xlabel = "Remaining Atoms",
    ylabel = "Probability Density",
    title = "Distribution of Radioactive Decay",
    label = "Monte Carlo Results"
)

display(p4)

savefig(p4, "decay_distribution.png")

# Menampilkan statistik

println("\n=== PROBABILITY DISTRIBUTION ===")

println("Mean : ", mean(final_atoms))

println("Std  : ", std(final_atoms))

println("Min  : ", minimum(final_atoms))

println("Max  : ", maximum(final_atoms))


# ==========================================
# BINOMIAL DISTRIBUTION
# ==========================================

# Parameter distribusi
q = exp(-lambda * 50)

# Rentang jumlah atom
k_values = 0:N0

# Menghitung probabilitas binomial

function binomial_pmf(n, k, q)

    if k < 0 || k > n
        return 0.0
    end

    # Menghitung kombinasi secara numerik stabil
    log_combination = sum(
        log(n - i + 1) - log(i)
        for i in 1:k;
        init = 0.0
    )

    return exp(
        log_combination +
        k * log(q) +
        (n-k) * log1p(-q)
    )

end

# Menghitung PMF
probabilities = [
    binomial_pmf(N0, k, q)
    for k in k_values
]


# ==========================================
# POISSON DISTRIBUTION
# ==========================================

function poisson_pmf(mu, kmax)

    probabilities = zeros(kmax + 1)

    # Probabilitas awal P(0)
    probabilities[1] = exp(-mu)

    # Menghitung probabilitas berikutnya
    for k in 1:kmax

        probabilities[k+1] =
            probabilities[k] * mu / k

    end

    return probabilities

end


# Parameter Poisson
mu = N0 * q

# Menghitung distribusi Poisson
k_values_poisson = 0:70

poisson_prob = poisson_pmf(mu, 70)


# ==========================================
# BINOMIAL VS POISSON
# ==========================================

p7 = plot(
    k_values,
    probabilities,
    seriestype = :sticks,
    label = "Binomial",
    linewidth = 2,
    xlabel = "Remaining Atoms",
    ylabel = "Probability",
    title = "Binomial vs Poisson Distribution",
    xlims = (15, 55)
)

plot!(
    p7,
    k_values_poisson,
    poisson_prob,
    seriestype = :scatter,
    markersize = 3,
    label = "Poisson"
)

display(p7)

savefig(p7, "binomial_vs_poisson.png")

# ==========================================
# IMPROVED BINOMIAL VISUALIZATION
# ==========================================

p5 = plot(
    k_values,
    probabilities,
    seriestype = :sticks,
    label = "Binomial Theory",
    linewidth = 2,
    xlabel = "Remaining Atoms",
    ylabel = "Probability",
    title = "Theoretical Binomial Distribution",
    xlims = (0, 70)
)

display(p5)

savefig(p5, "binomial_distribution_zoomed.png")

# Validasi normalisasi
println("\nTotal probability = ", sum(probabilities))



# Menghitung probabilitas empiris
empirical_prob = [
    count(==(k), final_atoms) / M
    for k in k_values
]

# Mengambil nilai yang benar-benar muncul
observed = findall(>(0), empirical_prob)

# Membandingkan teori dan simulasi
p6 = plot(
    k_values,
    probabilities,
    seriestype = :sticks,
    linewidth = 2,
    label = "Binomial Theory",
    xlabel = "Remaining Atoms",
    ylabel = "Probability",
    title = "Monte Carlo vs Binomial Distribution",
    xlims = (0, 70)
)

scatter!(
    p6,
    k_values[observed],
    empirical_prob[observed],
    label = "Monte Carlo",
    markersize = 3
)

display(p6)

savefig(p6, "monte_carlo_vs_binomial.png")



# ==========================================
# TAHAP 5: QUANTITATIVE VALIDATION
# ==========================================

# Parameter distribusi
q = exp(-lambda * 50)
mu = N0 * q

# ------------------------------------------
# 1. BINOMIAL DISTRIBUTION
# ------------------------------------------

function binomial_distribution(n, q)

    probabilities = zeros(n + 1)

    # Probabilitas P(0)
    probabilities[1] = (1 - q)^n

    # Menghitung probabilitas berikutnya
    for k in 0:n-1

        probabilities[k+2] =
            probabilities[k+1] *
            ((n-k)/(k+1)) *
            (q/(1-q))

    end

    return probabilities

end


# ------------------------------------------
# 2. POISSON DISTRIBUTION
# ------------------------------------------

function poisson_distribution(mu, nmax)

    probabilities = zeros(nmax + 1)

    # Probabilitas P(0)
    probabilities[1] = exp(-mu)

    for k in 1:nmax

        probabilities[k+1] =
            probabilities[k] * mu/k

    end

    return probabilities

end


# Membuat kedua distribusi
binomial_prob = binomial_distribution(N0, q)

poisson_prob = poisson_distribution(mu, N0)


# ------------------------------------------
# 3. MENGHITUNG STATISTIK
# ------------------------------------------

k = collect(0:N0)

# Mean
mean_binomial = sum(k .* binomial_prob)
mean_poisson = sum(k .* poisson_prob)

# Variance
var_binomial = sum(
    (k .- mean_binomial).^2 .* binomial_prob
)

var_poisson = sum(
    (k .- mean_poisson).^2 .* poisson_prob
)


# ------------------------------------------
# 4. TOTAL VARIATION DISTANCE
# ------------------------------------------

tvd = 0.5 * sum(abs.(
    binomial_prob .- poisson_prob
))


# ------------------------------------------
# 5. MENAMPILKAN HASIL
# ------------------------------------------

println("\n=== STAGE 5: STATISTICAL VALIDATION ===")

println("\n--- MEAN ---")
println("Binomial : ", mean_binomial)
println("Poisson  : ", mean_poisson)

println("\n--- VARIANCE ---")
println("Binomial : ", var_binomial)
println("Poisson  : ", var_poisson)

println("\n--- TOTAL VARIATION DISTANCE ---")
println("TVD : ", tvd)

println("\n--- NORMALIZATION ---")
println("Binomial : ", sum(binomial_prob))
println("Poisson  : ", sum(poisson_prob))



# ==========================================
# VISUALIZATION
# ==========================================

p8 = plot(
    0:70,
    binomial_prob[1:71],
    seriestype = :sticks,
    label = "Binomial",
    linewidth = 2,
    xlabel = "Remaining Atoms",
    ylabel = "Probability",
    title = "Binomial vs Poisson Validation",
    xlims = (10, 55)
)

plot!(
    p8,
    0:70,
    poisson_prob[1:71],
    seriestype = :scatter,
    markersize = 3,
    label = "Poisson"
)

display(p8)

savefig(p8, "distribution_validation.png")


# Grafik selisih probabilitas
p9 = plot(
    0:70,
    abs.(
        binomial_prob[1:71] .-
        poisson_prob[1:71]
    ),
    label = "Absolute Difference",
    linewidth = 2,
    xlabel = "Remaining Atoms",
    ylabel = "Absolute Probability Difference",
    title = "Binomial-Poisson Difference"
)

display(p9)

savefig(p9, "probability_difference.png")
