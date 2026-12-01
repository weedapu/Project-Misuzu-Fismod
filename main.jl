# Project Misuzu - Fismod
# Tahap 1: Model Analitik Peluruhan Radioaktif
using Plots

# 1. Parameter simulasi
N0 = 100.0       # Jumlah atom awal
T_half = 10.0    # Waktu paruh (sekon)

# 2. Menghitung konstanta peluruhan
lambda = log(2) / T_half

# 3. Menentukan persamaan peluruhan
function radioactive_decay(N0, lambda, t)
    return N0 * exp(-lambda * t)
end

# 4. Menampilkan informasi simulasi
println("=== SIMULASI PELURUHAN RADIOAKTIF ===")
println("Jumlah atom awal : ", N0)
println("Waktu paruh      : ", T_half, " sekon")
println("Konstanta lambda : ", lambda, " s^-1")

# 5. Menghitung jumlah atom pada waktu tertentu
println("\nWaktu (s) | Atom tersisa")

for t in 0:10:100
    N = radioactive_decay(N0, lambda, t)
    println(t, "        | ", round(N, digits=2))
end

# Membuat rentang waktu
time = 0:10:100

# Menghitung jumlah atom pada setiap waktu
atoms = radioactive_decay.(N0, lambda, time)

# Membuat grafik
p = plot(
    time,
    atoms,
    xlabel = "Waktu (sekon)",
    ylabel = "Jumlah Atom Tersisa",
    title = "Radioactive Decay Simulation",
    label = "Model Analitik",
    linewidth = 2
)

display(p)
savefig(p, "radioactive_decay.png")

# Tahap 2: Simulasi Monte-Carlo

using Random

# Mengatur seed agar hasil simulasi bisa diulang
Random.seed!(42)

function monte_carlo_decay(N0, lambda, dt, tmax)

    # Menghitung probabilitas peluruhan
    p = 1 - exp(-lambda * dt)

    # Membuat daftar atom yang masih hidup
    alive = trues(Int(N0))

    # Menentukan jumlah langkah simulasi
    nsteps = Int(round(tmax / dt))

    # Menyimpan waktu dan jumlah atom tersisa
    times = collect(0:dt:tmax)
    atoms = zeros(Int, nsteps + 1)

    # Kondisi awal
    atoms[1] = count(identity, alive)

    # Perulangan waktu
    for step in 1:nsteps

        # Memeriksa setiap atom
        for i in eachindex(alive)

            if alive[i] && rand() < p
                alive[i] = false
            end

        end

        # Menghitung atom yang masih hidup
        atoms[step + 1] = count(identity, alive)

    end

    return times, atoms
end


# Menjalankan simulasi Monte Carlo

dt = 10.0
tmax = 100.0

time_mc, atoms_mc = monte_carlo_decay(
    N0,
    lambda,
    dt,
    tmax
)

# Menampilkan hasil
println("\n=== HASIL MONTE CARLO ===")
println("Waktu (s) | Atom tersisa")

for i in eachindex(time_mc)
    if time_mc[i] % 10 == 0
        println(time_mc[i], "        | ", atoms_mc[i])
    end
end


# Menghitung model analitik pada waktu Monte Carlo
atoms_theory = radioactive_decay.(N0, lambda, time_mc)

# Membuat grafik perbandingan
p = plot(
    time_mc,
    atoms_theory,
    label = "Model Analitik",
    linewidth = 2,
    xlabel = "Waktu (sekon)",
    ylabel = "Jumlah Atom Tersisa",
    title = "Analytical vs Monte Carlo Simulation"
)

plot!(
    p,
    time_mc,
    atoms_mc,
    label = "Monte Carlo",
    linewidth = 2,
    marker = :circle,
    markersize = 3
)

display(p)

savefig(p, "monte_carlo_comparison.png")


