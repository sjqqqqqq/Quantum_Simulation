"""
    SrTools

Layered simulation framework for the ⁸⁸Sr dipole–dipole CZ gate.

The same gate (a `GateProtocol`, built from physics `AbstractPiece`s) can be simulated
at several levels of approximation (`Layer`s). Every layer returns the same
`Trajectory` / `GateResult`, so metrics, comparisons and plots work for all of them.

See `../DESIGN.md` for the full design. This version contains the interfaces only:
concrete physics (trap potentials, laser, dipole–dipole) is still to be written.
"""
module SrTools

using LinearAlgebra

include("interface.jl")
include("protocol.jl")
include("pieces/trap.jl")
include("pieces/laser.jl")
include("pieces/interaction.jl")
include("pieces/kinetic.jl")
include("internal.jl")
include("motion/motion.jl")
include("environment.jl")
include("layers.jl")
include("results.jl")
include("motion/classical_bo.jl")
include("motion/harmonic.jl")
include("motion/grid.jl")
include("metrics.jl")
include("compare.jl")
include("drawing.jl")

# protocol and pieces
export AbstractPiece, GateProtocol, pieces, without, only_pieces, has_piece
export AbstractTrap, potential, minima, trap_levels
export AbstractLaser, rabi, detuning, wavevector, beam_profile, coupled_levels
export AbstractInteraction, interaction_energy, interacting_levels
export KineticEnergy

# internal levels, motion, environment, layers
export InternalModel, QubitOnly, InternalLevels, levels, nlevels, computational_labels
export MotionalRep, ClassicalBO, QuantumHarmonic, QuantumGrid
export position, mean_position, motional_density, internal_populations, amplitude
export Environment, Closed, Lindblad, ShotAveraged
export Layer, hilbert_space, represent, hamiltonian, computational_embedding, propagate

# results, metrics, comparison
export Trajectory, GateResult, readout, simulate
export COMPUTATIONAL_INPUTS, CZ, diagonal_phases, conditional_phase, leakage,
       fidelity, optimal_local_z
export compare, sweep

# drawing and plotting (implemented in the Makie extension)
export SceneContext, scene_context, draw!, zorder, draw_scene, animate_scene
export plot_populations, plot_phases, plot_motion, plot_map

end # module SrTools
