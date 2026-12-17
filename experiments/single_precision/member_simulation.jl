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
include("async_output_writers.jl")

# The perturbation decays with depth over 1000 m, as in the twin experiment of Oceananigans' validation
const perturbation_amplitude = parse(Float64, get(ENV, "SINGLE_PRECISION_PERTURBATION", "1e-3")) # K

member_name(FT, treatment, member) = string(lowercase(string(FT)), "_", treatment, "_", member)

"""
    member_simulation(FT, treatment, member; years, output_directory, name = member_name(FT, treatment, member),
                      prefetch = false, async_output = false, conservation_record = true, diagnostics = true,
                      configuration_options = NamedTuple())

The one-degree OMIP simulation under repeat-year forcing in the float type `FT`, with (`treatment = "treated"`) or
without (`"standard"`) the re-centered TEOS-10 equation of state and compensated tracer sums. Member 0 is
unperturbed; member n > 0 adds temperature noise drawn with seed n.

`prefetch` loads the next forcing records on a background task, `async_output` compresses and writes the output
on one, and `conservation_record` adds the `ConservationRecord` every five days: none changes the solution.
`configuration_options` are further keyword arguments of `OneDegree`.
"""
function member_simulation(FT, treatment, member; years, output_directory, name = member_name(FT, treatment, member),
                           prefetch = false, async_output = false, conservation_record = true, diagnostics = true,
                           configuration_options = NamedTuple())

    treatment in ("standard", "treated") || throw(ArgumentError("the treatment is standard or treated, not $treatment"))

    # Closures, buoyancy and Coriolis take their float type from the default, not from the grid
    Oceananigans.defaults.FloatType = FT

    mkpath(output_directory)

    options = treatment == "treated" ?
        (timestepper = SplitRungeKuttaTimeStepper(rounding = Compensated()),
         equation_of_state = RecenteredTEOS10EquationOfState) : NamedTuple()

    configuration = OneDegree(; name, forcing_dataset = RepeatYearJRA55(), options..., configuration_options...)

    arch = get(ENV, "SINGLE_PRECISION_ARCHITECTURE", "GPU") == "CPU" ? CPU() : GPU()

    forcing_directory = get(ENV, "SINGLE_PRECISION_FORCING", NumericalEarth.DataWrangling.JRA55.download_JRA55_cache)

    simulation = omip_simulation(configuration; arch, output_directory, forcing_directory, prefetch, diagnostics,
                                 dates = (DateTime(1990, 1, 1), DateTime(1990, 12, 31, 21)),
                                 stop_time = years * 365days,
                                 checkpoint_interval = 365days)

    ocean = simulation.model.ocean.model

    # Refuse to run a member whose ocean is not in the float type it is named after
    for (name, field) in pairs(merge(ocean.velocities, ocean.tracers, (; η = ocean.free_surface.displacement)))
        eltype(field) == FT || error("the ocean field $name is $(eltype(field)), not $FT")
    end
    eltype(ocean.grid) == FT || error("the ocean grid is $(eltype(ocean.grid)), not $FT")

    if member > 0
        grid = ocean.grid
        Nx, Ny, Nz = size(grid)
        z = reshape(Array(znodes(grid, Center())), 1, 1, Nz)
        T = Float64.(Array(interior(ocean.tracers.T)))
        T .+= perturbation_amplitude .* randn(Xoshiro(member), Nx, Ny, Nz) .* exp.(z ./ 1000)
        set!(ocean, T = T)
    end

    conservation_record &&
        add_callback!(simulation, ConservationRecord(simulation.model, joinpath(output_directory, name * "_conservation.jld2")),
                      TimeInterval(5days); name = :conservation_record)

    async_output && use_async_output!(simulation)

    @info "Single-precision OMIP member" name FT treatment member years perturbation_amplitude prefetch async_output conservation_record diagnostics eltype(ocean.grid) ocean.timestepper ocean.buoyancy

    return simulation
end
