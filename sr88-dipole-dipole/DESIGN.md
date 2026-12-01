# Design: layered simulation of the ⁸⁸Sr dipole–dipole CZ gate

Status: **draft for discussion**. Implemented as the `SrTools` package (interfaces, metrics, plotting; no Sr physics yet).

## Goal

Simulate the same two-qubit CZ gate at several levels of approximation and compare
the results side by side, with the same metrics and the same plots for every level.

Physical setup (as given so far):

- ⁸⁸Sr (I = 0), qubit in ³P₂: $|0\rangle = |m=-2\rangle$, $|1\rangle = |m=+2\rangle$.
- Spin-dependent lin-θ-lin trap (off the ³S₁ manifold) that splits $|0\rangle$ and $|1\rangle$ in space, so
  the $|1\rangle$ of one atom can be brought next to the $|0\rangle$ of its neighbour.
- An entangling laser acts **at the same time** as transport/trapping.
- The conditional phase comes from a dipole–dipole interaction.
- **Open:** which transition the entangling laser drives, and in which states $\hat V_{dd}$ is non-negligible.

## Overview

```
GateProtocol  (physics only: list of pieces + parameters, N sites)
   │
   │  Layer = InternalModel × MotionalRep × per-piece options × Environment
   ▼
represent(layer, piece) ──► operators on the layer's Hilbert space
   │   Ĥ(t) = Σ_pieces Ĥ_piece(t)   (all pieces act simultaneously)
   ▼
propagate ──► Trajectory  (ψ_k(t) or ρ̂_k(t) for the 4 computational inputs)
   │
   ├─► readout ──► GateResult (4×4 map M̂ or 4×4 channel)  ──► metrics, compare, sweep
   └─► observers ──► plots (Hamiltonian-agnostic)
```

## 1. Pieces: physics written once, as functions of position

Every piece of the gate is a separate object holding parameters and time dependence, with
no numerics. Its coefficients are written as functions of atom positions $R$, so the same
code works whether $R$ is a number or an operator.

$$
\hat H(t) = \hat H_{\rm trap}(t) + \hat H_{\rm laser}(t) + \hat H_{\rm int}
$$

| piece | content | position dependence |
|---|---|---|
| `TrapTransport` | lin-θ-lin potential, polarizabilities per $m$, schedule $\theta(t)$ | $V_m(R,\theta(t))$, one potential per internal state |
| `EntanglingLaser` | coupled levels, $\Omega_0(t)$, $\Delta(t)$, $\varphi(t)$, $\mathbf k$, beam profile | $\Omega(R,t)=\Omega_0(t)\,e^{i\mathbf k\cdot R}\,u(R)$ |
| `DipoleDipole` | which states interact, $C_3$, angular factor | $V_{dd}(R_1-R_2)$ |
| `KineticEnergy` | mass | $\hat P^2/2M$ (only in quantum motional reps) |

```julia
abstract type AbstractPiece end

struct GateProtocol
    nsites::Int                       # 2 for now, chain later (cluster states)
    pieces::Vector{AbstractPiece}
    T::Float64                        # total duration
    tsave::Vector{Float64}
end

# pieces can be switched off to isolate effects
without(p::GateProtocol, ::Type{<:AbstractPiece}) :: GateProtocol
only_pieces(p::GateProtocol, ::Type{<:AbstractPiece}...) :: GateProtocol
```

Switching pieces on and off isolates cross-talk: transport alone (motional fidelity),
laser alone with frozen atoms, and both together.

## 2. Motional representation: what $R$ is

The Hilbert space changes with the representation.

| representation | $R$ | Hilbert space |
|---|---|---|
| `ClassicalBO` | number on a prescribed path $R_m(t)$, one per internal branch | internal only |
| `QuantumHarmonic(nmax)` | $\hat R = R_0(t) + x_{\rm zpf}(\hat a + \hat a^\dagger)$ | internal ⊗ Fock |
| `QuantumGrid(N, L)` | $\hat R$ diagonal on a grid, $\hat P$ by FFT | internal ⊗ grid |

```julia
abstract type MotionalRep end
struct ClassicalBO       <: MotionalRep end
struct QuantumHarmonic   <: MotionalRep; nmax::Int; end
struct QuantumGrid       <: MotionalRep; N::Int; L::Float64; end

position(rep::MotionalRep, site::Int, t) # Real for ClassicalBO, operator otherwise
# piece code uses position(...) and Julia dispatch handles the rest:
#   V_dd(R::Real)        -> number
#   V_dd(R̂::Operator)    -> operator (diagonal on a grid; Ŵ f(D̂) Ŵ† in Fock)
```

**Caveat (classical BO).** The trap is spin dependent, so each internal branch has its
own path $R_m(t)$. When the laser couples states in different potentials, a classical $R$
misses the motional overlap $\langle\chi_m|\chi_{m'}\rangle$ (Franck–Condon factors, recoil).
The classical-versus-quantum comparison measures exactly this.

## 3. Layers

A layer is a choice of approximation for each axis, not one rung on a single ladder.

```julia
abstract type InternalModel end   # which levels are kept (qubit only, + excited, ...)
abstract type Environment end     # Closed, Lindblad(rates), ShotAveraged(noise, nshots)

struct Layer{I<:InternalModel, M<:MotionalRep, E<:Environment}
    internal::I
    motion::M
    env::E
    options::Dict{Type{<:AbstractPiece}, Any}  # per-piece approximations
    name::Symbol
end

hilbert_space(layer)                 # depends on internal × motion
represent(layer, piece, t)           # piece operator in this layer's space
computational_embedding(layer, k)    # |ab⟩ (classical) or |ab⟩⊗|χ_ab(0)⟩ (quantum)
propagate(layer, protocol) :: Trajectory
```

Noise is its own axis (`Environment`), so any layer can switch it on.

## 4. Common outputs

```julia
struct Trajectory
    layer::Symbol
    t::Vector{Float64}
    states::NTuple{4, Vector}   # ψ_k(t) or ρ̂_k(t), k ∈ (00, 01, 10, 11)
    rep::MotionalRep            # needed by the observers
    labels::Vector{String}      # internal-level labels
end

struct GateResult
    layer::Symbol
    M::Matrix{ComplexF64}       # 4×4 map, or 16×16 superoperator when open
    readout::Symbol             # :project or :trace_motion
    diagnostics::Dict{Symbol,Any}
end

readout(traj; mode = :project)  :: GateResult
```

Readout modes for quantum motion:

- `:project` projects onto the initial motional states. Any motional excitation counts as error.
- `:trace_motion` traces out motion and gives a 4×4 channel: is the qubit fine even if the atom heats?

## 5. Metrics (act only on `GateResult`)

With $\hat M = \hat P\,\hat U\,\hat P$ on $\{|00\rangle,|01\rangle,|10\rangle,|11\rangle\}$:

- Conditional phase $\phi_c = \phi_{00} - \phi_{01} - \phi_{10} + \phi_{11}$, with $\phi_{ab}=\arg M_{ab,ab}$.
- Leakage $L = 1 - \mathrm{Tr}(\hat M^\dagger \hat M)/4$.
- Average fidelity to CZ after the best local $\hat R_z$ rotations, $d=4$:
  $F_{\rm avg} = \dfrac{\mathrm{Tr}(\hat M'\hat M'^\dagger) + |\mathrm{Tr}\,\hat M'|^2}{d(d+1)}$, with $\hat M' = \hat U_{\rm CZ}^\dagger(\hat R_z\otimes\hat R_z)\hat M$.

```julia
conditional_phase(r::GateResult)
leakage(r::GateResult)
fidelity(r::GateResult; target = CZ, optimize_local_z = true)

compare(layers, protocol)                     # table: one row per layer
sweep(layers, protocol, :param => range)      # metric vs parameter, one curve per layer
```

## 6. Visualization (Hamiltonian agnostic)

Plots never touch $\hat H$. They only read a `Trajectory` through three observer functions that
every motional representation implements:

```julia
internal_populations(rep, layer, protocol, ψ, t)               # Dict(label => population), motion traced out
motional_density(rep, layer, protocol, ψ, t, site, level, xs)  # |χ(x)|²; nothing for ClassicalBO
mean_position(rep, layer, protocol, ψ, t, site, level)         # ⟨R̂⟩, or the path R_m(t)
amplitude(rep, layer, protocol, ψ, t, k)                       # ⟨computational k | ψ⟩ (for phases)
```

Standard plots (CairoMakie):

1. **Where each input goes:** 2×2 panels, one per input, populations of all internal levels vs $t$, plus leakage.
2. **Phases:** $\arg\langle ab|\psi_{ab}(t)\rangle$ for the four inputs and the running $\phi_c(t)$.
3. **Motion:** $x$–$t$ heatmap of each branch's wavepacket with trap minima overlaid (lines for `ClassicalBO`).
4. **Final map:** heatmaps of $|M_{jk}|$ and $\arg M_{jk}$ next to ideal CZ.
5. **Comparison overlay:** any of the above for several layers on shared axes.
6. Optional animation combining 1 and 3.

### 6a. Drawing the system at time $t$ (each piece draws itself)

Drawing is part of the `AbstractPiece` interface, so every piece defines how it is
interpreted visually and `draw_scene` never needs to know which pieces exist.

```julia
# context handed to every piece: where things are at time t, independent of the rep
struct SceneContext
    t::Float64
    positions::Dict{Tuple{Int,Symbol}, Float64}  # (site, internal branch) => x  (R_m(t) or ⟨R̂⟩)
    densities::Union{Nothing, Dict}               # |χ(x)|² per branch for quantum reps
    populations::Dict{String, Float64}            # internal-level populations
    xrange::Tuple{Float64, Float64}
end

draw!(ax, piece::AbstractPiece, ctx::SceneContext)   # required by the interface
draw!(ax, piece::AbstractPiece, ctx) = @warn "no drawing for $(typeof(piece))"  # fallback
zorder(::AbstractPiece) = 0                            # stacking order in the scene

draw_scene(protocol, traj::Trajectory, t; input = :all)  # atoms (from the rep) + every piece
animate_scene(protocol, traj; fps = 30)                   # same, over all saved times
```

| piece | drawing |
|---|---|
| `TrapTransport` | the potential $V_m(x,\theta(t))$ as a sinusoidal curve per internal state ($m=\pm2$ in two colours), minima marked |
| `EntanglingLaser` | a beam (shaded band) across the atoms, opacity $\propto|\Omega_0(t)|/\Omega_{\max}$, arrow along $\mathbf k$, colour by detuning |
| `DipoleDipole` | arrow(s) between interacting atoms: pointing apart for repulsion, together for attraction, width $\propto|V_{dd}|$, faded by the population of the interacting states |
| `KineticEnergy` | nothing |

Atoms themselves are drawn by the motional representation, as dots at $R_m(t)$ for
`ClassicalBO` and as wavepacket densities for the quantum reps, so the same scene works
for every layer. The scene can be drawn for one input $|ab\rangle$ or for all four in a 2×2 grid.

## Package layout: `SrTools`

```
sr88-dipole-dipole/SrTools/
  Project.toml             # deps: LinearAlgebra; Makie as a weak dependency
  src/
    SrTools.jl             # module + exports
    interface.jl           # NotImplemented error for missing interface methods
    protocol.jl            # AbstractPiece, GateProtocol, without / only_pieces
    pieces/                # trap.jl, laser.jl, interaction.jl, kinetic.jl (abstract types + required functions)
    internal.jl            # QubitOnly, InternalLevels
    motion/                # motion.jl (observer interface), classical_bo.jl, harmonic.jl, grid.jl
    environment.jl         # Closed, Lindblad, ShotAveraged
    layers.jl              # Layer, hilbert_space, represent, hamiltonian, propagate
    results.jl             # Trajectory, GateResult, readout, simulate
    metrics.jl             # conditional_phase, leakage, fidelity (best local Ẑ)
    compare.jl             # compare, sweep
    drawing.jl             # SceneContext, draw! interface, plot function stubs
  ext/SrToolsMakieExt.jl   # all plotting, loaded with any Makie backend
  test/                    # toy model + tests
  examples/                # toy_compare.jl: full pipeline and every plot
```

`ClassicalBO` is implemented generically (basis, observers, trap and interaction
operators, closed propagation) and is the reference for the other reps. Its laser
operator is left open: where a classical atom "sees" the laser when the lower and upper
levels sit in different wells is a physics choice to make together.

## Open questions

1. Which transition does the entangling laser drive, and when is $\hat V_{dd}$ on?
2. Fresh self-contained package (recommended) or reuse `RydbergUtils`?
3. Which layer to build first? Suggestion: `ClassicalBO` + qubit-only internal model, closed, since it is the simplest end-to-end test of the interfaces.

## References

- D. Jaksch et al., PRL 82, 1975 (1999), arXiv:quant-ph/9810087 (gate from spin-dependent transport).
- O. Mandel et al., Nature 425, 937 (2003), arXiv:quant-ph/0308080 (lin-θ-lin controlled collisions).
- M. Saffman, T. G. Walker, PRA 72, 022347 (2005), arXiv:quant-ph/0502051 (motional effects in a dipole–dipole gate).
- L. H. Pedersen, N. M. Møller, K. Mølmer, Phys. Lett. A 367, 47 (2007), arXiv:quant-ph/0701138 (average gate fidelity).
