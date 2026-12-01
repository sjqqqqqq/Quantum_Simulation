# SrTools

Layered simulation framework for the ⁸⁸Sr dipole–dipole CZ gate. The design is in
[`../DESIGN.md`](../DESIGN.md).

Status: interfaces, metrics, comparison and plotting are in place; the Sr physics
(lin-θ-lin trap, entangling laser, dipole–dipole) is not written yet. A toy model in
`test/toy_model.jl` shows how pieces plug in.

```julia
using SrTools
p     = GateProtocol([trap, laser, dd, KineticEnergy(m)]; T = 1.0)
layer = Layer(QubitOnly(), ClassicalBO(); name = :classical)
r, traj = simulate(layer, p)            # GateResult + Trajectory
fidelity(r), conditional_phase(r), leakage(r)
compare([layerA, layerB], p)            # one row per layer
without(p, AbstractLaser)               # isolate a piece

using CairoMakie                        # loads the plotting extension
draw_scene(traj, 0.5)                   # every piece draws itself
plot_populations(traj); plot_phases(traj); plot_motion(traj); plot_map(r)
```

## What to implement for a new piece

| abstract type | required | optional |
|---|---|---|
| `AbstractTrap` | `potential(trap, m, R, t)`, `minima(trap, m, site, t)` | `trap_levels` |
| `AbstractLaser` | `rabi(laser, t)`, `detuning(laser, t)`, `coupled_levels(laser)` | `wavevector`, `beam_profile` |
| `AbstractInteraction` | `interaction_energy(int, (m₁, m₂), R₁, R₂)`, `interacting_levels(int)` | |
| any piece | `represent(layer, protocol, piece, t)` for each motional rep | `draw!(ax, piece, ctx)`, `zorder` |

## What to implement for a new motional representation

`hilbert_space`, `computational_embedding`, `position`, `represent` (per piece),
`propagate`, and the observers `internal_populations`, `amplitude`, `mean_position`,
`motional_density`. `ClassicalBO` (`src/motion/classical_bo.jl`) is the reference.

## Tests

```
julia --project=. -e 'using Pkg; Pkg.test()'
```
