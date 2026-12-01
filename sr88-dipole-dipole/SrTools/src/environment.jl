"""
    Environment

Noise is its own axis, so any layer can switch it on.

- `Closed()`: Schrödinger evolution, states are kets.
- `Lindblad(rates)`: master equation, states are density matrices.
  `rates` maps a name to (rate, jump-operator builder), defined by the layer.
- `ShotAveraged(sample, nshots)`: average over `nshots` closed runs, each with
  parameters drawn by `sample(rng)` (laser noise, temperature, ...).
"""
abstract type Environment end

struct Closed <: Environment end

struct Lindblad <: Environment
    rates::Dict{Symbol,Any}
end

struct ShotAveraged{F} <: Environment
    sample::F
    nshots::Int
end
