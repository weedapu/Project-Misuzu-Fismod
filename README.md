# Project Misuzu - Fismod

<p align="center">
  <img assets="results/cbcc40b2d38e0d9286ed863baa843a217703d38c.png" width="400">
  <img assets="results/misuzupeek.png" width="400">
</p>

**Radioactive Decay Simulation Using Julia**

Project Misuzu is an educational computational-physics project that studies radioactive decay using an analytical exponential model and stochastic Monte Carlo simulations. It compares simulation results with theoretical statistical distributions.

## Objectives

- Implement the exponential radioactive-decay model.
- Simulate individual nuclear decay events using Monte Carlo sampling.
- Repeat simulations to estimate the ensemble mean and standard deviation.
- Examine the distribution of surviving nuclei using a histogram and the binomial model.
- Compare the binomial distribution with its Poisson approximation using quantitative measures.

## Physical and statistical model

The analytical expectation for the number of surviving nuclei is

$$\
N(t)=N_0 e^{-\lambda t}, \qquad \lambda=\frac{\ln 2}{T_{1/2}}.
\$$

For a time step \(\Delta t\), the probability that a nucleus decays during that step, conditional on still being undecayed at its beginning, is

$$\
p_{\mathrm{decay}}=1-e^{-\lambda\Delta t}.
\$$

At a fixed observation time \(t\), each initial nucleus independently survives with probability \(q=e^{-\lambda t}\). Therefore the exact distribution of the number of surviving nuclei is

$$\
N(t)\sim\operatorname{Binomial}(N_0,q).
\$$

Its mean and variance are \(N_0q\) and \(N_0q(1-q)\), respectively. A Poisson distribution with parameter \(\mu=N_0q\) provides an approximation when \(N_0\) is large and \(q\) is small.

## Project structure

```text
Project-Misuzu-Fismod/
├── src/
│   ├── analytical.jl
│   ├── monte_carlo.jl
│   ├── statistics.jl
│   └── distributions.jl
├── results/                 # Generated plots
├── assets/                  # README images
├── main.jl                  # Main program
├── Project.toml              # Julia dependencies
├── Manifest.toml             # Locked dependency versions
└── README.md
```

## Requirements

- Julia (1.9 or newer recommended)
- Internet access on first setup to install package dependencies

## Installation and execution

1. Clone or download this repository.
2. Open a terminal in the project directory.
3. Start Julia and run:

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()
include("main.jl")
```

The program uses a fixed random seed (`42`) so that the Monte Carlo results are reproducible for the same Julia/package environment.

## Main parameters

The default parameters are defined near the top of `main.jl`:

| Parameter | Default | Meaning |
|---|---:|---|
| `N0` | 1000 | Initial number of nuclei |
| `HALF_LIFE` | 10.0 s | Half-life |
| `DT` | 0.5 s | Simulation time step |
| `TMAX` | 50.0 s | Simulation end time |
| `M` | 1000 | Number of independent trials |
| `OBSERVATION_TIME` | 50.0 s | Time used for distribution analysis |

`TMAX` must be an integer multiple of `DT`, and `OBSERVATION_TIME` must lie on the simulation time grid.

## Outputs

Running `main.jl` generates plots in `results/`, including:

- `radioactive_decay.png`
- `repeated_monte_carlo.png`
- `individual_trials.png`
- `decay_distribution.png`
- `binomial_distribution.png`
- `monte_carlo_vs_binomial.png`
- `binomial_vs_poisson.png`
- `probability_difference.png`

The terminal reports the ensemble statistics, relative error, distribution means and variances, normalization checks, and total variation distance.

## Scope and limitations

This is an educational model. It assumes identical, independent nuclei with a constant decay rate and does not model daughter-nucleus dynamics, detector efficiency, background radiation, or interactions between nuclei. The Poisson distribution is an approximation; the binomial distribution is the exact fixed-time survival-count model under the assumptions above.

## License

Add the license required by your course or choose an open-source license before public redistribution.
