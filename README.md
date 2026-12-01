# ☢️ Project Misuzu - Fismod

### Radioactive Decay Simulation Using Julia

A computational physics project that models radioactive decay using mathematical equations and numerical simulation with the Julia programming language.

---

## 📖 About the Project

**Project Misuzu - Fismod** is a computational physics project developed to simulate and analyze the radioactive decay process.

The project begins with an analytical model based on the exponential decay equation and will be extended using the Monte Carlo method to simulate the probabilistic nature of radioactive decay.

The main goal is to understand the relationship between theoretical physics, mathematical modeling, and computational simulation.

## 🎯 Project Objectives

- Understand the mathematical model of radioactive decay.
- Implement exponential decay equations using Julia.
- Simulate radioactive decay using the Monte Carlo method.
- Compare analytical and numerical simulation results.
- Analyze the accuracy and statistical behavior of simulations.
- Develop programming skills for computational physics.

## 🧪 Physics Background

Radioactive decay describes the spontaneous transformation of unstable atomic nuclei.

The number of undecayed nuclei decreases exponentially with time.

### 1. Analytical Model

The radioactive decay equation is:

$$\
N(t)=N_0e^{-\lambda t}
\$$

Where:

| Symbol | Description |
|---|---|
| $$\(N(t)\)$$ | Number of remaining nuclei |
| $$\(N_0\)$$ | Initial number of nuclei |
| $$\(\lambda\)$$ | Decay constant |
| $$\(t\)$$ | Time |
| $$\(e\)$$ | Euler's number |

The decay constant is related to the half-life:

$$\
\lambda=\frac{\ln 2}{T_{1/2}}
\$$

### 2. Monte Carlo Model

The Monte Carlo simulation uses random numbers to determine whether individual nuclei decay during a given time interval.

The decay probability is calculated using:

$$\
p=1-e^{-\lambda\Delta t}
\$$

This approach allows the simulation to represent the stochastic nature of radioactive decay.

## 🛠️ Technologies

- **Programming Language:** Julia
- **Visualization:** Plots.jl
- **Random Simulation:** Random.jl
- **Development Environment:** Visual Studio Code
- **Version Control:** Git and GitHub

## 📊 Simulation Parameters

The initial simulation uses the following parameters:

| Parameter | Value |
|---|---:|
| Initial nuclei $$\(N_0\)$$ | 1,000 |
| Half-life $$\(T_{1/2}\)$$ | 10 seconds |
| Decay constant $$\(\lambda\)$$ | 0.069315 s⁻¹ |
| Simulation duration | 50 seconds |
| Time interval $$\(\Delta t\)$$ | 1 second |

## 📂 Project Structure

```text
Project-Misuzu-Fismod/
│
├── main.jl
├── Project.toml
├── Manifest.toml
│
├── radioactive_decay.png
├── monte_carlo_comparison.png
│
└── README.md
```

## 🚀 Getting Started

### Requirements

- Julia installed on your computer.
- Visual Studio Code (recommended).
- Git (optional, for version control).

### Installation

Clone this repository:

```bash
git clone https://github.com/weedapu/Project-Misuzu-Fismod.git
```

Enter the project directory:

```bash
cd Project-Misuzu-Fismod
```

Activate the Julia environment and install dependencies:

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()
```

If the environment does not yet contain Plots.jl, install it using:

```julia
Pkg.add("Plots")
```

### Run the Simulation

Execute the main program:

```julia
include("main.jl")
```

## 📚 Learning Topics

This project explores several topics in physics and computational science:

- Radioactive decay and nuclear physics.
- Differential equations.
- Exponential functions.
- Probability and statistics.
- Monte Carlo methods.
- Numerical modeling.
- Scientific data visualization.
