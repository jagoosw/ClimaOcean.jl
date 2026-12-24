# # Two members of the single-precision OMIP experiment, stepped side by side
#
# Builds two one-degree OMIP simulations from the same initial state on one GPU, steps them together and prints
# the largest difference of each field and where it is, to find when and where two variants first separate:
#
#     julia --project lockstep_members.jl <variant> <variant> [steps] [Float64|Float32]
#
# A variant is `standard`, `treated` (the re-centered equation of state and compensated sums), `recentered`
# (the equation of state alone), `recentered_tabulated` (that with the expansion coefficients of TEOS-10, which
# cannot be paired with another re-centered variant) or `compensated` (the sums alone). The difference fields of the steps listed in
# `LOCKSTEP_SAVE` (default `1,16,160,480`) are written to `lockstep_<variant>_<variant>.jld2`.

include("member_simulation.jl")

using Oceananigans.Grids: λnode, φnode, znode
using Printf

variant_options = Dict("standard"    => NamedTuple(),
                       "recentered"  => (; equation_of_state = RecenteredTEOS10EquationOfState),
                       "recentered_tabulated" => (; equation_of_state = RecenteredTEOS10EquationOfState),
                       "compensated" => (; timestepper = SplitRungeKuttaTimeStepper(rounding = Compensated())),
                       "treated"     => (; equation_of_state = RecenteredTEOS10EquationOfState,
                                           timestepper = SplitRungeKuttaTimeStepper(rounding = Compensated())))

variants = ARGS[1:2]
"recentered_tabulated" in variants && include("tabulated_sensitivities.jl")
steps = length(ARGS) > 2 ? parse(Int, ARGS[3]) : 480
FT = length(ARGS) > 3 ? Dict("Float64" => Float64, "Float32" => Float32)[ARGS[4]] : Float64
saved_steps = parse.(Int, split(get(ENV, "LOCKSTEP_SAVE", "1,16,160,480"), ","))

output_directory = joinpath(get(ENV, "SINGLE_PRECISION_OUTPUT", "output"), "lockstep")

simulations = map(variants) do variant
    name = "lockstep_" * variant
    member_simulation(FT, "standard", 0; years = 1, name, output_directory = joinpath(output_directory, name),
                      conservation_record = false, diagnostics = false, configuration_options = variant_options[variant])
end

residual(ocean, name) = isnothing(ocean.timestepper.residuals) ? nothing : ocean.timestepper.residuals[name]
with_residual(c, ::Nothing) = Float64.(interior(c))
with_residual(c, r) = Float64.(interior(c)) .+ Float64.(interior(r))

tracer_diffusivity(fields::Tuple) = first(filter(!isnothing, map(tracer_diffusivity, fields)))
tracer_diffusivity(fields) = hasproperty(fields, :κc) ? fields.κc : nothing

# The compared fields of a simulation, each in Float64 with the residual of its compensated sum added
function state(simulation)
    ocean = simulation.model.ocean.model
    sea_ice = simulation.model.sea_ice.model

    return (T = with_residual(ocean.tracers.T, residual(ocean, :T)),
            S = with_residual(ocean.tracers.S, residual(ocean, :S)),
            e = Float64.(interior(ocean.tracers.e)),
            κ = Float64.(interior(tracer_diffusivity(ocean.closure_fields))),
            u = Float64.(interior(ocean.velocities.u)),
            v = Float64.(interior(ocean.velocities.v)),
            η = Float64.(interior(ocean.free_surface.displacement)),
            ice_thickness = Float64.(interior(sea_ice.ice_thickness)),
            ice_concentration = Float64.(interior(sea_ice.ice_concentration)),
            snow_thickness = Float64.(interior(sea_ice.snow_thickness)))
end

grid = simulations[1].model.ocean.model.grid
difference_file = joinpath(output_directory, "lockstep_$(variants[1])_$(variants[2]).jld2")
rm(difference_file, force = true)

function location(index)
    i, j, k = Tuple(index)
    k = min(k, size(grid, 3))
    λ, φ, z = CUDA.@allowscalar (λnode(i, j, k, grid, Center(), Center(), Center()),
                                 φnode(i, j, k, grid, Center(), Center(), Center()),
                                 znode(i, j, k, grid, Center(), Center(), Center()))
    return @sprintf("(%3d, %3d, %3d) %6.1f°E %5.1f°N %7.1f m", i, j, k, λ, φ, z)
end

function compare(step)
    a, b = map(state, simulations)
    differences = map((x, y) -> x .- y, a, b)

    println("step $step, day $(round(simulations[1].model.clock.time / 86400, digits = 3))")
    for name in keys(differences)
        difference, index = findmax(abs.(differences[name]))
        @printf("  %-18s max difference %.3e of max %.3e at %s\n", name, difference, maximum(abs, a[name]), location(index))
    end
    flush(stdout)

    if step in saved_steps
        jldopen(difference_file, "a+") do file
            for name in keys(differences)
                file["step_$step/$name"] = Float32.(Array(differences[name]))
            end
        end
    end

    return nothing
end

compare(0)

for step in 1:steps
    foreach(time_step!, simulations)
    (step ≤ 10 || step % 16 == 0 || step in saved_steps) && compare(step)
end
