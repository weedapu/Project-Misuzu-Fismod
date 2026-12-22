"""Analytical exponential radioactive-decay model."""
radioactive_decay(N0, decay_constant, t) = N0 .* exp.(-decay_constant .* t)
