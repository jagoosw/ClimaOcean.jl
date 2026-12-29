# # Float32 members against the Float64 ensemble
#
#     julia --project=plotting --threads=8 plotting/analyse_members.jl [first year] [last year] [stride]
#
# Run in the environment of this directory, which is apart from the one the members run in.
#
# Annual means of every metric below for every member found in the output directory, then, over the years
# `first year` to `last year` (default 28 to 47), the departure of each Float32 member from the mean of the
# Float64 ensemble as a ratio to the standard deviation of the Float64 members. Members that do not cover the
# window are left out of the comparison and named. `stride` (default 1) reads every `stride`-th record of the
# three-dimensional output for the transports, which are the slow part; `stride = 0` skips them. A stride above
# one samples the seasonal cycle of the transports unevenly from year to year, which adds noise to their annual means.
#
# Written to `<output directory>/analysis`: `annual_<metric>.csv` (one row per year, one column per member) and
# `comparison.csv` and `physical_comparison.csv`. Plot the errors with `plot_members.jl`.

using Oceananigans
using Oceananigans.Units
using Oceananigans.Grids: inactive_node, rnode, λnode, φnode
using Oceananigans.Operators: Azᶜᶜᶜ
using Oceananigans.OutputReaders: OnDisk
using DelimitedFiles: writedlm
using JLD2
using Printf
using Statistics: mean, std

const year = 365days

first_year = length(ARGS) > 0 ? parse(Int, ARGS[1]) : 28
last_year = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 47
stride = length(ARGS) > 2 ? parse(Int, ARGS[3]) : 1

directory = get(ENV, "SINGLE_PRECISION_OUTPUT", "output")
analysis_directory = joinpath(directory, "analysis")
mkpath(analysis_directory)

members = filter(name -> isfile(joinpath(directory, name, name * "_conservation.jld2")), readdir(directory))
@info "Members" members

#####
##### Geometry of the one-degree grid
#####

# The grid is the one saved with the output
function saved_grid()
    for name in members
        try
            return FieldTimeSeries(joinpath(directory, name, name * "_fields"), "vvol"; backend = OnDisk()).grid
        catch exception
            @warn "Could not read the grid from $name" exception
        end
    end
    error("no member has a readable grid")
end

grid = saved_grid()
Nx, Ny, Nz = size(grid)
c, f = Center(), Face()

longitude(λ) = mod(λ + 180, 360) - 180

λᶜᶜ = [longitude(λnode(i, j, Nz, grid, c, c, c)) for i in 1:Nx, j in 1:Ny]
φᶜᶜ = [φnode(i, j, Nz, grid, c, c, c) for i in 1:Nx, j in 1:Ny]
φᶜᶠ = [φnode(i, j, Nz, grid, c, f, c) for i in 1:Nx, j in 1:Ny]
λᶠᶜ = [longitude(λnode(i, j, Nz, grid, f, c, c)) for i in 1:Nx, j in 1:Ny]
area = [Azᶜᶜᶜ(i, j, Nz, grid) for i in 1:Nx, j in 1:Ny]
wet = [!inactive_node(i, j, Nz, grid, c, c, c) for i in 1:Nx, j in 1:Ny]
z = [rnode(1, 1, k, grid, c, c, c) for k in 1:Nz] # of the levels at rest, from the bottom level up

# The row of v points across the Atlantic closest to 26.5ᵒN, between Florida and Africa
atlantic(i, j) = -80.5 ≤ λᶜᶜ[i, j] ≤ -10
row_latitude(j) = mean(φᶜᶠ[i, j] for i in 1:Nx if atlantic(i, j))
rapid_j = argmin(j -> abs(row_latitude(j) - 26.5), filter(j -> any(i -> atlantic(i, j), 1:Nx), 1:Ny))
rapid_i = findall(i -> atlantic(i, rapid_j), 1:Nx)

# The column of u points across Drake Passage closest to 68ᵒW, from Antarctica to Cape Horn
reference_j = argmin(j -> abs(mean(φᶜᶜ[:, j]) + 60), 1:Ny)
drake_i = argmin(i -> abs(λᶠᶜ[i, reference_j] + 68), 1:Nx)
drake_j = findall(j -> -75 ≤ φᶜᶜ[drake_i, j] ≤ -54.5, 1:Ny)

@info "Sections" rapid_j row_latitude(rapid_j) extrema(λᶜᶜ[rapid_i, rapid_j]) length(rapid_i) drake_i λᶠᶜ[drake_i, reference_j] extrema(φᶜᶜ[drake_i, drake_j])

#####
##### Annual means
#####

# The mean of the records in each whole model year: a record at time t belongs to the year that ends at or after t
function annual_means(times, values)
    years = floor(Int, maximum(times) / year + 1e-6)
    means = fill(NaN, years)
    for n in 1:years
        records = findall(t -> (n - 1) * year < t ≤ n * year, times)
        isempty(records) || (means[n] = mean(values[records]))
    end
    return means
end

# Least-squares trend per century of annual values
function trend_per_century(values)
    n = length(values)
    t = collect(1:n) .- (n + 1) / 2
    return 100 * sum(t .* (values .- mean(values))) / sum(t .^ 2)
end

part_number(file) = parse(Int, match(r"part(\d+)\.jld2$", file)[1])

function part_files(name, group)
    pattern = Regex("^" * name * "_" * group * "_part\\d+\\.jld2\$")
    files = filter(file -> occursin(pattern, file), readdir(joinpath(directory, name)))
    return joinpath.(directory, name, sort(files; by = part_number))
end

saved_iterations(file, variable) = sort(parse.(Int, filter(key -> all(isdigit, key), collect(keys(file["timeseries/" * variable])))))

# Output is saved with halos: the interior of a horizontal slice and of a column of levels
function interior_slice(a, i, j)
    Hx = (size(a, 1) - Nx) ÷ 2
    Hy = max(0, (size(a, 2) - Ny) ÷ 2)
    return a[Hx .+ i, Hy .+ j, 1]
end

function interior_section(a, i, j)
    Hx = (size(a, 1) - Nx) ÷ 2
    Hy = max(0, (size(a, 2) - Ny) ÷ 2)
    Hz = (size(a, 3) - Nz) ÷ 2
    return a[Hx .+ i, Hy .+ j, Hz+1:Hz+Nz]
end

#####
##### Metrics from the conservation record: instantaneous Float64 sums every five days
#####

depth_bands = ("upper_700m" => findall(z .> -700),
               "700_to_2000m" => findall(-2000 .< z .≤ -700),
               "below_2000m" => findall(z .≤ -2000))

function conservation_metrics(name)
    record = load(joinpath(directory, name, name * "_conservation.jld2"))
    times = record["time"]
    metrics = Dict{String, Vector{Float64}}()

    for key in ("volume", "heat_content", "salt_content", "mean_sea_level", "snow_volume")
        metrics[key] = annual_means(times, record[key])
    end

    volume = record["level_volume"]            # level by record
    T = record["level_mean_temperature"]
    S = record["level_mean_salinity"]

    metrics["mean_temperature"] = annual_means(times, vec(sum(T .* volume; dims = 1) ./ sum(volume; dims = 1)))
    metrics["mean_salinity"] = annual_means(times, vec(sum(S .* volume; dims = 1) ./ sum(volume; dims = 1)))

    # The change of the annual-mean heat content from the year before [K m³ s⁻¹], to set against the surface flux
    heat_content = metrics["heat_content"]
    metrics["heat_content_tendency"] = [NaN; diff(heat_content) ./ year]

    for (label, levels) in depth_bands
        band_volume = sum(volume[levels, :]; dims = 1)
        metrics["temperature_" * label] = annual_means(times, vec(sum(T[levels, :] .* volume[levels, :]; dims = 1) ./ band_volume))
        metrics["salinity_" * label] = annual_means(times, vec(sum(S[levels, :] .* volume[levels, :]; dims = 1) ./ band_volume))
    end

    return metrics
end

#####
##### Metrics from the surface output: five-day means
#####

function surface_metrics(name)
    times = Float64[]
    series = Dict(key => Float64[] for key in ("sea_surface_temperature", "sea_surface_salinity",
                                               "northern_sea_ice_volume", "southern_sea_ice_volume",
                                               "northern_sea_ice_area", "southern_sea_ice_area",
                                               "surface_temperature_flux", "atmosphere_ocean_temperature_flux",
                                               "sea_ice_ocean_temperature_flux", "frazil_temperature_flux",
                                               "mixed_layer_depth"))
    wet_area = area .* wet
    north = φᶜᶜ .> 0

    for path in part_files(name, "surface")
        try
            jldopen(path) do file
                for iteration in saved_iterations(file, "tos")
                    tos = interior_slice(file["timeseries/tos/$iteration"], 1:Nx, 1:Ny)
                    sos = interior_slice(file["timeseries/sos/$iteration"], 1:Nx, 1:Ny)
                    thickness = interior_slice(file["timeseries/sithick/$iteration"], 1:Nx, 1:Ny)
                    concentration = interior_slice(file["timeseries/siconc/$iteration"], 1:Nx, 1:Ny)
                    temperature_flux = interior_slice(file["timeseries/JTn/$iteration"], 1:Nx, 1:Ny)
                    ice_area = Float64.(concentration) .* wet_area
                    ice_volume = Float64.(thickness) .* ice_area

                    push!(times, file["timeseries/t/$iteration"])
                    push!(series["sea_surface_temperature"], sum(Float64.(tos) .* wet_area) / sum(wet_area))
                    push!(series["sea_surface_salinity"], sum(Float64.(sos) .* wet_area) / sum(wet_area))
                    push!(series["surface_temperature_flux"], sum(Float64.(temperature_flux) .* wet_area)) # K m³ s⁻¹

                    mixed_layer = interior_slice(file["timeseries/mlotst/$iteration"], 1:Nx, 1:Ny)
                    push!(series["mixed_layer_depth"], sum(Float64.(mixed_layer) .* wet_area) / sum(wet_area)) # m

                    # The parts of that flux: through the open ocean surface, under the sea ice, and from frazil
                    for (key, variable) in ("atmosphere_ocean_temperature_flux" => "JTao", "sea_ice_ocean_temperature_flux" => "JTio",
                                            "frazil_temperature_flux" => "JTf")
                        part = interior_slice(file["timeseries/$variable/$iteration"], 1:Nx, 1:Ny)
                        push!(series[key], sum(Float64.(part) .* wet_area))
                    end
                    push!(series["northern_sea_ice_volume"], sum(ice_volume[north]) / 1e12)   # 10³ km³
                    push!(series["southern_sea_ice_volume"], sum(ice_volume[.!north]) / 1e12)
                    push!(series["northern_sea_ice_area"], sum(ice_area[north]) / 1e12)       # 10⁶ km²
                    push!(series["southern_sea_ice_area"], sum(ice_area[.!north]) / 1e12)
                end
            end
        catch exception
            @warn "Skipping $path" exception
        end
    end

    return Dict(key => annual_means(times, values) for (key, values) in series)
end

#####
##### Transports from the three-dimensional output: fifteen-day means
#####

function transport_metrics(name)
    times = Float64[]
    series = Dict(key => Float64[] for key in ("atlantic_overturning_26N", "drake_passage_transport"))
    below_ekman_layer = findall(z .< -300)
    record = 0

    for path in part_files(name, "fields")
        try
            jldopen(path) do file
                bolus = haskey(file["timeseries"], "vvolgm")
                for iteration in saved_iterations(file, "vvol")
                    record += 1
                    record % stride == 0 || continue

                    # Northward transport of each level across the section [m³ s⁻¹], and its sum from the surface down
                    V = vec(sum(Float64.(interior_section(file["timeseries/vvol/$iteration"], rapid_i, rapid_j)); dims = 1))
                    bolus && (V .+= vec(sum(Float64.(interior_section(file["timeseries/vvolgm/$iteration"], rapid_i, rapid_j)); dims = 1)))
                    Ψ = reverse(cumsum(reverse(V)))

                    U = interior_section(file["timeseries/uvol/$iteration"], drake_i, drake_j)

                    push!(times, file["timeseries/t/$iteration"])
                    push!(series["atlantic_overturning_26N"], maximum(Ψ[below_ekman_layer]) / 1e6) # Sv
                    push!(series["drake_passage_transport"], sum(Float64.(U)) / 1e6)
                end
            end
        catch exception
            @warn "Skipping $path" exception
        end
    end

    return Dict(key => annual_means(times, values) for (key, values) in series)
end

function member_metrics(name)
    metrics = merge(conservation_metrics(name), surface_metrics(name))
    stride > 0 && merge!(metrics, transport_metrics(name))
    @info "Analysed $name: $(length(metrics["volume"])) years"
    return metrics
end

metrics = Dict{String, Any}()
metrics_lock = ReentrantLock()

Threads.@threads for name in members
    member = member_metrics(name)
    lock(() -> metrics[name] = member, metrics_lock)
end

#####
##### Annual series
#####

metric_names = sort(collect(keys(metrics[first(members)])))

for metric in metric_names
    years = maximum(length(metrics[name][metric]) for name in members)
    table = fill(NaN, years, length(members))
    for (m, name) in enumerate(members)
        values = metrics[name][metric]
        table[1:length(values), m] .= values
    end
    open(joinpath(analysis_directory, "annual_" * metric * ".csv"), "w") do io
        println(io, join(["year"; members], ","))
        writedlm(io, hcat(1:years, table), ',')
    end
end

#####
##### The Float32 members against the Float64 ensemble over the window
#####

# A window past the years the members have, as for members still running, is cut back to the last year they all have
common_years = minimum(length(metrics[name]["volume"]) for name in members)
common_years > 0 || error("A member has less than one whole year: the annual series are written, there is no window to compare")

if last_year > common_years
    @warn "The members all have $common_years years: the window ends there, not at year $last_year"
    last_year = common_years
    first_year = min(first_year, last_year)
end

window = first_year:last_year
covers(name, metric) = length(metrics[name][metric]) ≥ last_year && !any(isnan, metrics[name][metric][window])

# For every metric the mean over the window, and for the drifting quantities also the trend
function window_statistics(name)
    statistics = Dict{String, Float64}()
    for metric in metric_names
        covers(name, metric) || continue
        values = metrics[name][metric][window]
        statistics[metric] = mean(values)
        (occursin("temperature", metric) || occursin("salinity", metric) || metric == "mean_sea_level") &&
            (statistics[metric * "_trend_per_century"] = trend_per_century(values))
    end
    return statistics
end

statistics = Dict(name => window_statistics(name) for name in members)
complete = filter(name -> haskey(statistics[name], "volume"), members)
ensemble = filter(startswith("float64_standard"), complete)
tests = filter(!startswith("float64_standard"), complete)   # the Float32 members, and any treated Float64 member
controls = filter(startswith("float64_treated"), complete) # the treatment without the change of precision

left_out = setdiff(members, complete)
isempty(left_out) || @warn "These members do not cover years $first_year to $last_year and are left out" left_out

# A further member of the ensemble departs from the mean of n members by less than this many of their standard
# deviations 95% of the time (Student's t with n - 1 degrees of freedom, times √(1 + 1/n))
n = length(ensemble)
student_t = (12.71, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228, 2.201, 2.179, 2.160, 2.145, 2.131,
             2.120, 2.110, 2.101, 2.093, 2.086, 2.080, 2.074, 2.069, 2.064, 2.060, 2.056, 2.052, 2.048, 2.045, 2.042)
quantile = n < 2 ? NaN : n - 1 ≤ length(student_t) ? student_t[n - 1] : 1.960 + 2.4 / (n - 1) # to 0.003 past the table
bound = quantile * sqrt(1 + 1 / n)

println("\n######## Years $first_year to $last_year: $n standard Float64 members, $(length(tests)) other members")
println("######## A Float64 member departs by less than $(round(bound, digits = 2)) ensemble standard deviations 95% of the time\n")
println(rpad("metric", 46), rpad("ensemble mean", 16), rpad("ensemble std", 14), join(rpad.(tests, 22)))

statistic_names = sort(collect(keys(statistics[first(complete)])))

open(joinpath(analysis_directory, "comparison.csv"), "w") do io
    println(io, join(["metric", "ensemble_mean", "ensemble_standard_deviation",
                      (name * "_value" for name in complete)..., (name * "_ratio" for name in tests)...], ","))

    for statistic in statistic_names
        all(name -> haskey(statistics[name], statistic), complete) || continue
        values = [statistics[name][statistic] for name in ensemble]
        μ, s = mean(values), std(values)
        ratios = [(statistics[name][statistic] - μ) / s for name in tests]

        println(io, join([statistic; string.([μ; s; [statistics[name][statistic] for name in complete]; ratios])], ","))
        println(rpad(statistic, 46), rpad(@sprintf("%.6g", μ), 16), rpad(@sprintf("%.3g", s), 14),
                join(rpad.([@sprintf("%+.2f std%s", ratio, abs(ratio) > bound ? " *" : "") for ratio in ratios], 22)))
    end
end

#####
##### The same departures in physical terms
#####

# The spread of an ensemble that differs only by a small perturbation of its initial state measures that
# perturbation, not the variability of the model. So the departures are also set against the year-to-year
# variability of each metric about its trend, its drift over the window, and, for the transports, the
# uncertainty of the observed annual mean: 0.9 Sv for the overturning at 26.5ᵒN from the RAPID array
# (McCarthy et al., 2015) and 10.7 Sv for Drake Passage (Donohue et al., 2016).
observed_uncertainty = Dict("atlantic_overturning_26N" => 0.9, "drake_passage_transport" => 10.7)

function detrended_standard_deviation(values)
    t = collect(1:length(values)) .- (length(values) + 1) / 2
    slope = sum(t .* (values .- mean(values))) / sum(t .^ 2)
    return std(values .- mean(values) .- slope .* t)
end

window_values(name, metric) = metrics[name][metric][window]

println("\n######## Departures from the standard Float64 mean, and as a ratio to the year-to-year variability")
isempty(controls) || println("######## In brackets: the departure of a treated Float32 member from the treated Float64 mean, the change of precision alone")
println()
println(rpad("metric", 30), rpad("Float64 mean", 14), rpad("year-to-year", 14), rpad("drift", 12), rpad("observed", 10), join(rpad.(tests, 34)))

open(joinpath(analysis_directory, "physical_comparison.csv"), "w") do io
    println(io, join(["metric", "ensemble_mean", "year_to_year_standard_deviation", "drift_over_window", "observed_uncertainty",
                      (name * suffix for name in tests for suffix in ("_departure", "_percent", "_ratio_to_year_to_year", "_departure_from_treated_float64"))...], ","))

    for metric in metric_names
        all(name -> covers(name, metric), complete) || continue

        μ = mean(mean(window_values(name, metric)) for name in ensemble)
        variability = mean(detrended_standard_deviation(window_values(name, metric)) for name in ensemble)
        drift = mean(trend_per_century(window_values(name, metric)) for name in ensemble) * length(window) / 100
        observed = get(observed_uncertainty, metric, NaN)
        control = isempty(controls) ? NaN : mean(mean(window_values(name, metric)) for name in controls)

        row = Any[metric, μ, variability, drift, observed]
        cells = String[]

        for name in tests
            departure = mean(window_values(name, metric)) - μ
            from_control = startswith(name, "float32_treated") ? mean(window_values(name, metric)) - control : NaN
            append!(row, [departure, 100 * departure / abs(μ), departure / variability, from_control])
            push!(cells, @sprintf("%+.3g (%+.2g)", departure, departure / variability) * (isnan(from_control) ? "" : @sprintf(" [%+.3g]", from_control)))
        end

        println(io, join(string.(row), ","))
        println(rpad(metric, 30), rpad(@sprintf("%.6g", μ), 14), rpad(@sprintf("%.3g", variability), 14), rpad(@sprintf("%+.3g", drift), 12),
                rpad(isnan(observed) ? "" : @sprintf("%.3g", observed), 10), join(rpad.(cells, 34)))
    end
end

println("\nWritten to ", analysis_directory)
