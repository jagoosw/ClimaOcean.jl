using ClimaOcean
using NumericalEarth
using NumericalEarth.Diagnostics: frazil_temperature_flux, net_ocean_temperature_flux, sea_ice_ocean_temperature_flux,
                                  atmosphere_ocean_temperature_flux, sea_ice_ocean_salinity_flux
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

# `SINGLE_PRECISION_SEA_ICE_ROUNDING=compensated` compensates the sea ice sums of treated members too, which needs
# the ClimaSeaIce branch whose forward Euler time stepper has a `rounding`
function sea_ice_rounding()
    choice = get(ENV, "SINGLE_PRECISION_SEA_ICE_ROUNDING", "plain")
    choice in ("plain", "compensated") || throw(ArgumentError("the sea ice rounding is plain or compensated, not $choice"))
    return choice == "compensated" ? Compensated() : nothing
end

treated_options() = (timestepper = SplitRungeKuttaTimeStepper(rounding = Compensated()),
                     equation_of_state = RecenteredTEOS10EquationOfState,
                     sea_ice_rounding = sea_ice_rounding())

# The options of `OneDegree` for each treatment: `recentered` is the half of `treated` without the compensated sums,
# `treated_ice` is `treated` with the sea ice sums always compensated, `standard_ice` is `standard` with them, and a name ending in `_tabulated` is that
# treatment after `include("tabulated_sensitivities.jl")` at top level
treatment_options = Dict("standard"   => () -> NamedTuple(),
                         "standard_ice" => () -> (; sea_ice_rounding = Compensated()),
                         "recentered" => () -> (; equation_of_state = RecenteredTEOS10EquationOfState),
                         "recentered_tabulated" => () -> (; equation_of_state = RecenteredTEOS10EquationOfState),
                         "treated"    => treated_options,
                         "treated_tabulated" => treated_options,
                         "treated_ice" => () -> merge(treated_options(), (; sea_ice_rounding = Compensated())),
                         "treated_ice_tabulated" => () -> merge(treated_options(), (; sea_ice_rounding = Compensated())))

# The surface state, the sea ice and the fluxes between them at every coupled time step, not averaged, to find the
# step at which two members part
function add_step_output!(simulation, output_directory, name)
    coupled_model = simulation.model
    ocean = coupled_model.ocean.model
    sea_ice = coupled_model.sea_ice.model
    Nz = size(ocean.grid, 3)

    outputs = Dict{Symbol, Any}(:tos => view(ocean.tracers.T, :, :, Nz),
                                :sos => view(ocean.tracers.S, :, :, Nz),
                                :siconc => sea_ice.ice_concentration,
                                :sithick => sea_ice.ice_thickness,
                                :sisnthick => sea_ice.snow_thickness,
                                :sitemptop => sea_ice.snow_thermodynamics.top_surface_temperature,
                                :siu => sea_ice.velocities.u,
                                :siv => sea_ice.velocities.v,
                                :hfds => coupled_model.interfaces.net_fluxes.ocean.T,
                                :wfo => coupled_model.interfaces.net_fluxes.ocean.S,
                                :JTf => frazil_temperature_flux(coupled_model),
                                :JTn => net_ocean_temperature_flux(coupled_model),
                                :JTio => sea_ice_ocean_temperature_flux(coupled_model),
                                :JTao => atmosphere_ocean_temperature_flux(coupled_model),
                                :JSio => sea_ice_ocean_salinity_flux(coupled_model))

    # `SINGLE_PRECISION_FLUX_TERMS=true` adds every term of the air-sea flux computation and the states it is
    # computed from, to find the term in which two float types differ
    if get(ENV, "SINGLE_PRECISION_FLUX_TERMS", "false") == "true"
        interfaces = coupled_model.interfaces
        interface = interfaces.atmosphere_ocean_interface
        groups = (flux = interface.fluxes,
                  interface = (; temperature = interface.temperature, specific_humidity = interface.specific_humidity),
                  atmosphere = interfaces.exchanger.atmosphere.state,
                  radiation = interfaces.exchanger.radiation.state,
                  radiative_flux = coupled_model.radiation.interface_fluxes.ocean,
                  ocean = interfaces.exchanger.ocean.state)

        for (group, fields) in pairs(groups), field_name in propertynames(fields)
            field = getproperty(fields, field_name)
            field isa Field && (outputs[Symbol(group, :_, field_name)] = field)
        end

        @info "flux term outputs: $(sort(collect(keys(outputs))))"
    end

    simulation.output_writers[:steps] = JLD2Writer(ocean, outputs; including = Symbol[], dir = output_directory,
                                                   overwrite_files = true, schedule = IterationInterval(1),
                                                   filename = name * "_steps")

    return simulation
end

"""
    member_simulation(FT, treatment, member; years, output_directory, name = member_name(FT, treatment, member),
                      prefetch = false, async_output = false, conservation_record = true, diagnostics = true,
                      configuration_options = NamedTuple())

The one-degree OMIP simulation under repeat-year forcing in the float type `FT`, with (`treatment = "treated"`) or
without (`"standard"`) the re-centered TEOS-10 equation of state and compensated tracer sums, or with the equation
of state alone (`"recentered"`). Member 0 is
unperturbed; member n > 0 adds temperature noise drawn with seed n. A treated member also compensates the sums of
its sea ice when the environment variable `SINGLE_PRECISION_SEA_ICE_ROUNDING` is `compensated`.

`prefetch` loads the next forcing records on a background task, `async_output` compresses and writes the output
on one, and `conservation_record` adds the `ConservationRecord` every five days: none changes the solution.
`configuration_options` are further keyword arguments of `OneDegree`.
"""
function member_simulation(FT, treatment, member; years, output_directory, name = member_name(FT, treatment, member),
                           prefetch = false, async_output = false, conservation_record = true, diagnostics = true,
                           step_output = false, configuration_options = NamedTuple())

    treatment in keys(treatment_options) || throw(ArgumentError("the treatment is one of $(keys(treatment_options)), not $treatment"))

    # Closures, buoyancy and Coriolis take their float type from the default, not from the grid
    Oceananigans.defaults.FloatType = FT

    mkpath(output_directory)

    options = treatment_options[treatment]()

    # `SINGLE_PRECISION_FORCING_DATASET=multi_year` forces with JRA55-do from 1958 to 2018 in place of the repeat year
    forcing_choice = get(ENV, "SINGLE_PRECISION_FORCING_DATASET", "repeat_year")
    forcing_choice in ("repeat_year", "multi_year") || throw(ArgumentError("the forcing is repeat_year or multi_year, not $forcing_choice"))
    multi_year = forcing_choice == "multi_year"
    forcing_dataset = multi_year ? MultiYearJRA55() : RepeatYearJRA55()
    dates = multi_year ? (DateTime(1958, 1, 1), DateTime(2018, 1, 1)) : (DateTime(1990, 1, 1), DateTime(1990, 12, 31, 21))

    configuration = OneDegree(; name, forcing_dataset, options..., configuration_options...)

    arch = get(ENV, "SINGLE_PRECISION_ARCHITECTURE", "GPU") == "CPU" ? CPU() : GPU()

    forcing_directory = get(ENV, "SINGLE_PRECISION_FORCING", NumericalEarth.DataWrangling.JRA55.download_JRA55_cache)

    simulation = omip_simulation(configuration; arch, output_directory, forcing_directory, prefetch, diagnostics,
                                 dates,
                                 stop_time = years * 365days,
                                 checkpoint_interval = parse(Float64, get(ENV, "SINGLE_PRECISION_CHECKPOINT_YEARS", "1")) * 365days)

    ocean = simulation.model.ocean.model
    sea_ice = simulation.model.sea_ice.model

    # Refuse to run a member whose ocean is not in the float type it is named after
    for (name, field) in pairs(merge(ocean.velocities, ocean.tracers, (; η = ocean.free_surface.displacement)))
        eltype(field) == FT || error("the ocean field $name is $(eltype(field)), not $FT")
    end
    eltype(ocean.grid) == FT || error("the ocean grid is $(eltype(ocean.grid)), not $FT")

    # Every member computes its initial temperature, salinity and sea ice in double precision on the CPU, so that members of
    # both float types and on any device start from the same state: the climatology is interpolated in the single
    # precision of its own grid, and that sum differs in the last bit between the CPU and the GPU. A compensated
    # member in single precision rounds the state to `FT` and puts what the rounding drops into the residuals of
    # its compensated sums.
    #
    # `SINGLE_PRECISION_INITIAL_STATE=<output directory of Float64 members>` takes the state from the checkpoint of
    # the Float64 standard member with the same seed instead, to pair a member with one that started on the GPU
    twin_directory = get(ENV, "SINGLE_PRECISION_INITIAL_STATE", "")

    Oceananigans.defaults.FloatType = Float64
    initial_grid = ClimaOcean.omip_grid(configuration, CPU())
    h = Field{Center, Center, Nothing}(initial_grid)
    ℵ = Field{Center, Center, Nothing}(initial_grid)
    set!(h, configuration.sea_ice.initial_condition[:sea_ice_thickness])
    set!(ℵ, configuration.sea_ice.initial_condition[:sea_ice_concentration])

    if isempty(twin_directory)
        T = CenterField(initial_grid)
        S = CenterField(initial_grid)
        set!(T, Metadatum(:temperature; dataset = configuration.ocean.initial_condition_dataset))
        set!(S, Metadatum(:salinity; dataset = configuration.ocean.initial_condition_dataset))
        ClimaOcean.convert_to_teos10!(T, S)
        ClimaOcean.flatten_polar_cap!(T, S, configuration.grid.polar_cap_latitude)
        T = Array(interior(T))
        S = Array(interior(S))

        if member > 0
            Nx, Ny, Nz = size(initial_grid)
            z = reshape(Array(znodes(initial_grid, Center())), 1, 1, Nz)
            T .+= perturbation_amplitude .* randn(Xoshiro(member), Nx, Ny, Nz) .* exp.(z ./ 1000)
        end
    else
        twin = member_name(Float64, "standard_ice", member)
        Nx, Ny, Nz = size(ocean.grid)
        Hx, Hy, Hz = Oceananigans.Grids.halo_size(ocean.grid)
        T, S = jldopen(joinpath(twin_directory, twin, twin * "_checkpoint_iteration0.jld2")) do file
            map((:T, :S)) do tracer
                data = parent(file["simulation/model/ocean/model/tracers/$tracer/data"])
                Float64.(data[Hx+1:Hx+Nx, Hy+1:Hy+Ny, Hz+1:Hz+Nz])
            end
        end
    end

    Oceananigans.defaults.FloatType = FT
    h = Array(interior(h))
    ℵ = Array(interior(ℵ))

    rounded = (T = FT.(T), S = FT.(S), h = FT.(h), ℵ = FT.(ℵ))
    set!(ocean; T = rounded.T, S = rounded.S)
    set!(sea_ice; h = rounded.h, ℵ = rounded.ℵ)

    residuals = ocean.timestepper.residuals

    if FT != Float64 && !isnothing(residuals)
        set!(residuals.T, FT.(T .- Float64.(rounded.T)))
        set!(residuals.S, FT.(S .- Float64.(rounded.S)))
    end

    # The sea ice likewise: its compensated sums hold what the rounding of the concentration and of the ice content
    # `h * ℵ` drops
    sea_ice_residuals = sea_ice.timestepper.residuals

    if FT != Float64 && !isnothing(sea_ice_residuals)
        set!(sea_ice_residuals.ℵ, FT.(ℵ .- Float64.(rounded.ℵ)))
        set!(sea_ice_residuals.𝓋, FT.(h .* ℵ .- Float64.(rounded.h) .* Float64.(rounded.ℵ)))
    end

    @info "Initial ocean and sea ice state computed in Float64 on the CPU" twin_directory

    conservation_record &&
        add_callback!(simulation, ConservationRecord(simulation.model, joinpath(output_directory, name * "_conservation.jld2")),
                      TimeInterval(5days); name = :conservation_record)

    step_output && add_step_output!(simulation, output_directory, name)

    async_output && use_async_output!(simulation)

    # The sea ice kernels of a ClimaSeaIce with `rounding` take the time step in the float type of the sea ice grid,
    # and those of ClimaSeaIce 0.7.7 in the type of the coupled time step
    @info "Single-precision OMIP member" name FT treatment member years perturbation_amplitude prefetch async_output conservation_record diagnostics eltype(ocean.grid) ocean.timestepper ocean.buoyancy sea_ice_rounding=configuration.sea_ice.rounding sea_ice_timestepper=sea_ice.timestepper sea_ice_float_type=eltype(sea_ice.grid) coupled_Δt_type=typeof(simulation.Δt)

    return simulation
end
