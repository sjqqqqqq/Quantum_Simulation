# Run the toy model (test/toy_model.jl) through the full pipeline and make every plot.
# Usage, from the SrTools folder:
#   julia --project=. -e 'using Pkg; Pkg.add("CairoMakie")'   # once (does not touch Project deps if you use a separate env)
#   julia --project=. examples/toy_compare.jl
using SrTools, CairoMakie
include(joinpath(@__DIR__, "..", "test", "toy_model.jl"))

p = toy_protocol(; C3 = 0.05)
layer = Layer(QubitOnly(), ClassicalBO(); name = :classical)
r, traj = simulate(layer, p)
@show fidelity(r) conditional_phase(r) leakage(r)

out = mkpath(joinpath(@__DIR__, "out"))
save(joinpath(out, "scene_mid.png"), draw_scene(traj, p.T / 2))
save(joinpath(out, "populations.png"), plot_populations(traj))
save(joinpath(out, "phases.png"), plot_phases(traj))
save(joinpath(out, "motion.png"), plot_motion(traj; input = 3))
save(joinpath(out, "map.png"), plot_map(r))
animate_scene(traj, joinpath(out, "scene.mp4"); input = 3)
