using CairoMakie
using QuantumOptics


# function bloch_path!(lscene::LScene, times::Vector{<:Real}, states::Vector{<:StateVector})
#     lines!(lscene, getindex.(blochs, 1), getindex.(blochs, 2), getindex.(blochs, 3), )
#     return lscene
# end

# function save_bloch_animation(times, states::Vector{<:StateVector}, length_seconds::Real, framerate::Int, filename::String; title="")
#     number_of_frames = Int(length_seconds * framerate)
#     number_of_time_steps = length(times)
#     times_between_frames = (number_of_time_steps-1) / number_of_frames

#     frame = Observable{Int}(1)

#     fig = Figure()
#     gp = fig[1,1]
#     lscene = LScene(gp, 
#         show_axis = false,
#         )

#     cam3d!(lscene)
#     mesh!(lscene, Sphere(Point3f(0), 1), color=(:gray, 0.2))
    
#     range = @lift(1:trunc(Int, times_between_frames*$frame+1))
#     times_i = @lift(times[$range])
#     states_i = @lift(states[$range])
#     blochs = @lift(statevectorToBlochvector.($states_i))

#     blochX = @lift(getindex.($blochs, 1))
#     blochY = @lift(getindex.($blochs, 2))
#     blochZ = @lift(getindex.($blochs, 3))
#     lines!(lscene, blochX, blochY, blochZ)
#     final_vec = @lift(Vec3f($blochs[end]))
#     arrows3d!(lscene, Point3f(0,0,0), final_vec , markerscale = 0.3, tiplength = 0.2)
#     text!(lscene, 0, 0, 1.25, text=title, align=(0.5,0))
    
#     anim = record(fig, filename, (0:number_of_frames), framerate=framerate) do frame_number
#         frame[] = frame_number
#     end
#     return anim
# end

"""
Takes in some sort of 2-Vector{ComplexF64} 
and makes a plot on a bloch Sphere
Right now it does not use the `times` input.
"""
function bloch_plot!(gp::GridPosition, times, states::Vector{<:StateVector}; title="")
    lscene = LScene(gp, 
        show_axis = false,
        # tellwidth = false,
        # tellheight = false
        )

    cam3d!(lscene)
    mesh!(lscene, Sphere(Point3f(0), 1), color=(:gray, 0.2))
    blochs = statevectorToBlochvectorXYZ.(states)
    lines!(lscene, getindex.(blochs, 1), getindex.(blochs, 2), getindex.(blochs, 3), )
    # CairoMakie.rotate!(lscene, Vec3f(0, 1, 0), 0.5) # 0.5 rad around the y axis
    final = blochs[end]
    arrows3d!(lscene, Point3f(0,0,0), Vec3f(final), markerscale = 0.3, tiplength = 0.2)
    text!(lscene, 0, 0, 1.25, text=title, align=(0.5,0))
    return lscene
end


"""
Takes in some sort of 2-Vector{ComplexF64} and 
plots the population in each over time 
"""
function population_plot!(gp::GridPosition, times::Vector{<:Real}, states::Vector{<:StateVector})
    ax = Axis(gp, xlabel = "Time", ylabel = "Population", 
              title = "Population over time", limits = (nothing, (0-0.1,1+0.1)))
    lines!(ax, times, abs2.(getindex.(states, 1)), label="spin up")
    lines!(ax, times, abs2.(getindex.(states, 2)), label="spin down")
    lines!(ax, times, abs2.(getindex.(states, 1)) .+ abs2.(getindex.(states, 2)), label="Total Probability")
    return ax
end

"""
I hate this function.
It is supposed to plot the amount of overlap the instantaneous state vector with an instantaneous eigenvector.
HamiltonianTD : Real -> Operator
"""
function alignment_plot!(gp::GridPosition, times::Vector{<:Real}, states::Vector{<:StateVector}, HamiltonianTD::Function)
    ax = Axis(gp, xlabel = "Time", ylabel = "Instantaneous Probability", 
              title = L"Probability Alignment with $\hat{H}$ Eigenvector", limits = (nothing, (0-0.1,1+0.1)))
    hamiltonian_eigenkets = getindex.(eigenstates.(dense.(HamiltonianTD.(times))), 2)
    bra_states = dagger.(states)
    for i in (1:length(hamiltonian_eigenkets[1])) # For each eigenstate at t
        lines!(ax, times, abs2.(bra_states .* getindex.(hamiltonian_eigenkets, i)))
    end
    return ax
end

function alignment_angle_plot!(gp::GridPosition, times::Vector{<:Real}, states::Vector{<:StateVector}, HamiltonianTD::Function)
    ax = Axis(gp, xlabel = "Time", ylabel = "Angular Distance", 
              title = L"Angular Alignment with $\hat{H}$ Eigenvector", 
              yticks = ([0, π/2, π], ["0", "π/2", "π"]), limits = (nothing, (0-0.1, π+0.1)))
    hamiltonian_eigenkets = getindex.(eigenstates.(dense.(HamiltonianTD.(times))), 2)
    bra_states = dagger.(states)
    for i in (1:length(hamiltonian_eigenkets[1])) # For each eigenstate at t
        probability = abs2.(bra_states .* getindex.(hamiltonian_eigenkets, i))
        lines!(ax, times, acos.(sqrt.(probability)))
    end
    return ax
end