# Project Misuzu - Fismod
# Tahap 1: Model Analitik Peluruhan Radioaktif
using Plots

# 1. Parameter simulasi
N0 = 1000.0       # Jumlah atom awal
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

for t in 0:10:50
    N = radioactive_decay(N0, lambda, t)
    println(t, "        | ", round(N, digits=2))
end

# Membuat rentang waktu
time = 0:1:50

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