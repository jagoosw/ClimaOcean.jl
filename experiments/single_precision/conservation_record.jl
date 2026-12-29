#####
##### Global integrals summed in Float64 on the CPU
#####
#
# The integrals of `add_omip_diagnostics!` are summed on the device in the float type of the model, which in
# Float32 resolves them to about one part in 10⁷. The comparison needs more, so the state is copied to the CPU
# and summed in Float64 here. This is analysis only: nothing is returned to the model.

using Oceananigans.Grids: static_column_depthᶜᶜᵃ
using Oceananigans.ImmersedBoundaries: inactive_node
using Oceananigans.Operators: Azᶜᶜᶜ, Δrᶜᶜᶜ

@inline wet_reference_volume(i, j, k, grid) =
    ifelse(inactive_node(i, j, k, grid, Center(), Center(), Center()), zero(grid), Azᶜᶜᶜ(i, j, k, grid) * Δrᶜᶜᶜ(i, j, k, grid))

@inline wet_area(i, j, k, grid) =
    ifelse(inactive_node(i, j, k, grid, Center(), Center(), Center()), zero(grid), Azᶜᶜᶜ(i, j, k, grid))

@inline column_depth(i, j, k, grid) = static_column_depthᶜᶜᵃ(i, j, grid)

host_array(operation) = Float64.(Array(interior(compute!(Field(operation)))))

# A compensated sum holds a quantity as its field plus the residual of the round-off of that field. A time stepper
# without compensated sums has no residuals, or no such property at all
host_interior(field) = Float64.(Array(interior(field)))
residuals(timestepper) = hasproperty(timestepper, :residuals) ? timestepper.residuals : nothing
host_residual(::Nothing, name) = 0.0
host_residual(residuals, name) = host_interior(residuals[name])

struct ConservationRecord
    path :: String
    reference_volume :: Array{Float64, 3} # of the cells at rest [m³]
    area :: Matrix{Float64}               # of the wet columns [m²]
    depth :: Matrix{Float64}              # of the columns at rest [m]
    series :: Dict{String, Any}
end

"""
    ConservationRecord(coupled_model, path)

A callback that appends the Float64 sums of the state of `coupled_model` to the JLD2 file at `path`: the volume
[m³], the heat content `∫ T dV` [K m³] and the salt content `∫ S dV` [g kg⁻¹ m³] of the ocean, the mean sea level
[m], the volume-weighted mean temperature and salinity of every level, and the sea ice and snow volumes [m³]. An
existing file is continued, dropping the records after the time of `coupled_model`.
"""
function ConservationRecord(coupled_model, path)
    grid = coupled_model.ocean.model.grid
    Nz = size(grid, 3)
    reference_volume = host_array(KernelFunctionOperation{Center, Center, Center}(wet_reference_volume, grid))
    area = host_array(KernelFunctionOperation{Center, Center, Center}(wet_area, grid))[:, :, Nz]
    depth = host_array(KernelFunctionOperation{Center, Center, Center}(column_depth, grid))[:, :, Nz]

    names = ("time", "volume", "heat_content", "salt_content", "mean_sea_level", "level_volume",
             "level_mean_temperature", "level_mean_salinity", "sea_ice_volume", "snow_volume")
    series = Dict{String, Any}(name => Any[] for name in names)

    return ConservationRecord(path, reference_volume, area, depth, series)
end

Oceananigans.prognostic_state(::ConservationRecord) = nothing

# Keep the records of an earlier segment of the run up to the time it restarts from
function continue_record!(record::ConservationRecord, time)
    isfile(record.path) || return record
    saved = load(record.path)
    kept = findall(≤(time), saved["time"])
    for name in keys(record.series)
        record.series[name] = Any[saved_record(saved[name], n) for n in kept]
    end
    return record
end

saved_record(values::Vector, n) = values[n]
saved_record(values::Matrix, n) = values[:, n]

level_sum(a) = vec(sum(a; dims = (1, 2)))

surface_residual(::Nothing, name) = 0.0
surface_residual(residuals, name) = host_interior(residuals[name])[:, :, 1]

function (record::ConservationRecord)(simulation)
    ocean = simulation.model.ocean.model
    sea_ice = simulation.model.sea_ice.model
    series = record.series

    isempty(series["time"]) && continue_record!(record, time(simulation))
    !isempty(series["time"]) && last(series["time"]) ≥ time(simulation) && return nothing

    T = host_interior(ocean.tracers.T) .+ host_residual(residuals(ocean.timestepper), :T)
    S = host_interior(ocean.tracers.S) .+ host_residual(residuals(ocean.timestepper), :S)
    ice_residuals = residuals(sea_ice.timestepper)
    η = Float64.(Array(interior(ocean.free_surface.displacement)))[:, :, 1]
    hⁱ = Float64.(Array(interior(sea_ice.ice_thickness)))[:, :, 1]
    hˢ = Float64.(Array(interior(sea_ice.snow_thickness)))[:, :, 1]
    ℵ = Float64.(Array(interior(sea_ice.ice_concentration)))[:, :, 1]

    # The cells of a z-star column stretch by σ = 1 + η / h
    wet = record.depth .> 0
    σ = ifelse.(wet, 1 .+ η ./ max.(record.depth, eps()), 1.0)
    volume = record.reference_volume .* σ
    level_volume = level_sum(volume)
    wet_levels = max.(level_volume, eps())

    push!(series["time"], time(simulation))
    push!(series["volume"], sum(volume))
    push!(series["heat_content"], sum(T .* volume))
    push!(series["salt_content"], sum(S .* volume))
    push!(series["mean_sea_level"], sum(η .* record.area) / sum(record.area))
    push!(series["level_volume"], level_volume)
    push!(series["level_mean_temperature"], level_sum(T .* volume) ./ wet_levels)
    push!(series["level_mean_salinity"], level_sum(S .* volume) ./ wet_levels)
    push!(series["sea_ice_volume"], sum((hⁱ .* ℵ .+ surface_residual(ice_residuals, :𝓋)) .* record.area))
    push!(series["snow_volume"], sum((hˢ .* ℵ .+ surface_residual(ice_residuals, :𝓋s)) .* record.area))

    jldsave(record.path; (Symbol(name) => stack_records(values) for (name, values) in series)...)

    return nothing
end

stack_records(values::Vector{Any}) = first(values) isa Number ? Float64.(values) : reduce(hcat, values)
