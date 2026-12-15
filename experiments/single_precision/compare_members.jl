# # Float32 members against the Float64 ensemble
#
#     julia --project compare_members.jl [output directory] [first year] [last year]
#
# For every diagnostic, the departure of each Float32 member from the mean of the Float64 ensemble, averaged over
# the years given (default: the last 20 years the members share), as a ratio to the standard deviation of the
# Float64 members. A ratio of order one is a member that could have been drawn from the ensemble. Written to
# `comparison.toml` in the output directory.

using ClimaOcean
using CairoMakie, GeoMakie # the overturning and strait transports are computed by ClimaOcean's Makie extension
using JLD2
using Statistics
using TOML

const year = 365 * 86400

directory = length(ARGS) > 0 ? ARGS[1] : get(ENV, "SINGLE_PRECISION_OUTPUT", "output")
members = filter(name -> isfile(joinpath(directory, name, name * "_conservation.jld2")), readdir(directory))
ensemble = filter(startswith("float64_standard"), members)
tests = filter(startswith("float32"), members)

records = Dict(name => load(joinpath(directory, name, name * "_conservation.jld2")) for name in members)
shared_years = minimum(last(records[name]["time"]) for name in members) / year
last_year = length(ARGS) > 2 ? parse(Float64, ARGS[3]) : shared_years
first_year = length(ARGS) > 1 ? parse(Float64, ARGS[2]) : max(0, last_year - 20)

window(times) = findall(t -> first_year * year ≤ t ≤ last_year * year, times)
window_mean(times, values::Vector) = mean(values[window(times)])
window_mean(times, values::Matrix) = vec(mean(values[:, window(times)]; dims = 2))

# Scalars per member: the conserved totals, the level means at a few depths, and the transports
function member_diagnostics(name)
    record = records[name]
    times = record["time"]
    diagnostics = Dict{String, Float64}()

    for key in ("volume", "heat_content", "salt_content", "mean_sea_level", "sea_ice_volume", "snow_volume")
        diagnostics[key] = window_mean(times, record[key])
    end

    T = window_mean(times, record["level_mean_temperature"])
    S = window_mean(times, record["level_mean_salinity"])
    volume = window_mean(times, record["level_volume"])
    diagnostics["mean_temperature"] = sum(T .* volume) / sum(volume)
    diagnostics["mean_salinity"] = sum(S .* volume) / sum(volume)

    # Levels count from the bottom; the bottom quarter, half and top quarter of the levels by volume
    for (label, range) in ("deep" => 1:25, "middle" => 26:75, "upper" => 76:100)
        diagnostics["temperature_" * label * "_levels"] = sum(T[range] .* volume[range]) / sum(volume[range])
        diagnostics["salinity_" * label * "_levels"] = sum(S[range] .* volume[range]) / sum(volume[range])
    end

    output = OMIPOutput(joinpath(directory, name); prefix = name, forcing_years = (1990, 1990),
                        averaging_window = (first_year, last_year) .* year)
    extension = Base.get_extension(ClimaOcean, :ClimaOceanMakieExt)
    overturning = extension.rapid_index_series(output)
    in_window = findall(t -> first_year ≤ t ≤ last_year, overturning.years)
    diagnostics["atlantic_overturning_at_rapid"] = mean(overturning.ψ[in_window])

    return diagnostics
end

diagnostics = Dict(name => member_diagnostics(name) for name in members)
comparison = Dict{String, Any}("first_year" => first_year, "last_year" => last_year,
                               "ensemble" => ensemble, "tests" => tests)

for key in sort(collect(keys(diagnostics[first(members)])))
    values = [diagnostics[name][key] for name in ensemble]
    μ, s = mean(values), std(values)
    entry = Dict{String, Any}("ensemble_mean" => μ, "ensemble_standard_deviation" => s,
                              "ensemble_members" => values)
    for name in tests
        departure = diagnostics[name][key] - μ
        entry[name] = Dict("value" => diagnostics[name][key], "departure" => departure,
                           "ratio_to_ensemble_standard_deviation" => departure / s)
    end
    comparison[key] = entry
    println(rpad(key, 34), " ensemble ", μ, " ± ", s, join(["; $name: $(round(entry[name]["ratio_to_ensemble_standard_deviation"], sigdigits = 3)) std" for name in tests]))
end

open(io -> TOML.print(io, comparison), joinpath(directory, "comparison.toml"), "w")
