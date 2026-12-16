# # One member of the single-precision OMIP experiment
#
# The one-degree OMIP configuration under repeat-year forcing, in Float64 or Float32, with or without the
# single-precision treatment (the re-centered TEOS-10 equation of state and compensated tracer sums):
#
#     julia --project single_precision_member.jl <Float64|Float32> <standard|treated> <member> [years]
#
# Member 0 is unperturbed; member n > 0 adds temperature noise drawn with seed n. A run that was stopped
# continues from its latest checkpoint.

using ClimaOcean
using NumericalEarth
using Oceananigans
using Oceananigans.Units
using Oceananigans.RoundingTreatments: Compensated
using Oceananigans.TimeSteppers: SplitRungeKuttaTimeStepper
using SeawaterPolynomials.TEOS10: RecenteredTEOS10EquationOfState
using CUDA
using Dates: DateTime
using JLD2
using Random: Xoshiro

include("conservation_record.jl")

FT = Dict("Float64" => Float64, "Float32" => Float32)[ARGS[1]]
treatment = ARGS[2]
member = parse(Int, ARGS[3])
years = length(ARGS) > 3 ? parse(Float64, ARGS[4]) : 50

treatment in ("standard", "treated") || throw(ArgumentError("the treatment is standard or treated, not $treatment"))

# Closures, buoyancy and Coriolis take their float type from the default, not from the grid
Oceananigans.defaults.FloatType = FT

name = string(lowercase(ARGS[1]), "_", treatment, "_", member)
output_directory = joinpath(get(ENV, "SINGLE_PRECISION_OUTPUT", "output"), name)
mkpath(output_directory)

options = treatment == "treated" ?
    (timestepper = SplitRungeKuttaTimeStepper(rounding = Compensated()),
     equation_of_state = RecenteredTEOS10EquationOfState) : NamedTuple()

configuration = OneDegree(; name, forcing_dataset = RepeatYearJRA55(), options...)

arch = get(ENV, "SINGLE_PRECISION_ARCHITECTURE", "GPU") == "CPU" ? CPU() : GPU()

forcing_directory = get(ENV, "SINGLE_PRECISION_FORCING", NumericalEarth.DataWrangling.JRA55.download_JRA55_cache)

simulation = omip_simulation(configuration; arch, output_directory, forcing_directory,
                             dates = (DateTime(1990, 1, 1), DateTime(1990, 12, 31, 21)),
                             stop_time = years * 365days,
                             checkpoint_interval = 365days)

ocean = simulation.model.ocean.model

# Refuse to run a member whose ocean is not in the float type it is named after
for (name, field) in pairs(merge(ocean.velocities, ocean.tracers, (; η = ocean.free_surface.displacement)))
    eltype(field) == FT || error("the ocean field $name is $(eltype(field)), not $FT")
end
eltype(ocean.grid) == FT || error("the ocean grid is $(eltype(ocean.grid)), not $FT")

# The perturbation decays with depth over 1000 m, as in the twin experiment of Oceananigans' validation
const perturbation_amplitude = parse(Float64, get(ENV, "SINGLE_PRECISION_PERTURBATION", "1e-3")) # K

if member > 0
    grid = ocean.grid
    Nx, Ny, Nz = size(grid)
    z = reshape(Array(znodes(grid, Center())), 1, 1, Nz)
    T = Float64.(Array(interior(ocean.tracers.T)))
    T .+= perturbation_amplitude .* randn(Xoshiro(member), Nx, Ny, Nz) .* exp.(z ./ 1000)
    set!(ocean, T = T)
end

add_callback!(simulation, ConservationRecord(simulation.model, joinpath(output_directory, name * "_conservation.jld2")),
              TimeInterval(5days); name = :conservation_record)

@info "Single-precision OMIP member" name FT treatment member years perturbation_amplitude eltype(ocean.grid) ocean.timestepper ocean.buoyancy

checkpoints = filter(file -> occursin(name * "_checkpoint", file), readdir(output_directory))
run!(simulation; pickup = !isempty(checkpoints))
