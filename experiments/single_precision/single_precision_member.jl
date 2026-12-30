# # One member of the single-precision OMIP experiment
#
# The one-degree OMIP configuration under repeat-year forcing, in Float64 or Float32, with or without the
# single-precision treatment (the re-centered TEOS-10 equation of state and compensated tracer sums):
#
#     julia --project single_precision_member.jl <Float64|Float32> <standard|treated|recentered|recentered_tabulated|treated_tabulated> <member> [years]
#
# Member 0 is unperturbed; member n > 0 adds temperature noise drawn with seed n. A run that was stopped
# continues from its latest checkpoint. `SINGLE_PRECISION_PREFETCH=true` and `SINGLE_PRECISION_ASYNC_OUTPUT=true`
# move the forcing reads and the output writes to background tasks, and `SINGLE_PRECISION_STEP_OUTPUT=true` writes
# the surface state, the sea ice and their fluxes at every time step, for short runs.

include("member_simulation.jl")

FT = Dict("Float64" => Float64, "Float32" => Float32)[ARGS[1]]
treatment = ARGS[2]
member = parse(Int, ARGS[3])
years = length(ARGS) > 3 ? parse(Float64, ARGS[4]) : 50

# Methods are overwritten at top level, before the simulation that compiles them is built
endswith(treatment, "_tabulated") && include("tabulated_sensitivities.jl")

name = member_name(FT, treatment, member)
output_directory = joinpath(get(ENV, "SINGLE_PRECISION_OUTPUT", "output"), name)

simulation = member_simulation(FT, treatment, member; years, output_directory, name,
                               prefetch = parse(Bool, get(ENV, "SINGLE_PRECISION_PREFETCH", "false")),
                               async_output = parse(Bool, get(ENV, "SINGLE_PRECISION_ASYNC_OUTPUT", "false")),
                               step_output = parse(Bool, get(ENV, "SINGLE_PRECISION_STEP_OUTPUT", "false")))

checkpoints = filter(file -> occursin(name * "_checkpoint", file), readdir(output_directory))

try
    run!(simulation; pickup = !isempty(checkpoints))
finally
    flush_output!(simulation)
end
