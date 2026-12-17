# # Float32 members against the Float64 ensemble
#
#     julia --project=plotting --threads=8 plotting/analyse_members.jl [first year] [last year] [stride]
#
# Run in the environment of this directory, which is apart from the one the members run in.
#
# Annual means of every metric below for every member found in the output directory, then, over the years
# `first year` to `last year` (default 28 to 47), the departure of each Float32 member from the mean of the
# Float64 ensemble as a ratio to the standard deviation of the Float64 members. Members that do not cover the
# window are left out of the comparison and named. `stride` (default 4) reads every `stride`-th record of the
# three-dimensional output for the transports, which are the slow part; `stride = 0` skips them.
#
# Written to `<output directory>/analysis`: `annual_<metric>.csv` (one row per year, one column per member) and
# `comparison.csv`. Plot them with `plot_members.jl`.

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
stride = length(ARGS) > 2 ? parse(Int, ARGS[3]) : 4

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
                                               "northern_sea_ice_area", "southern_sea_ice_area"))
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
                    ice_area = Float64.(concentration) .* wet_area
                    ice_volume = Float64.(thickness) .* ice_area

                    push!(times, file["timeseries/t/$iteration"])
                    push!(series["sea_surface_temperature"], sum(Float64.(tos) .* wet_area) / sum(wet_area))
                    push!(series["sea_surface_salinity"], sum(Float64.(sos) .* wet_area) / sum(wet_area))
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
tests = filter(startswith("float32"), complete)

left_out = setdiff(members, complete)
isempty(left_out) || @warn "These members do not cover years $first_year to $last_year and are left out" left_out

# A further member of the ensemble departs from the mean of n members by less than this many of their standard
# deviations 95% of the time (Student's t with n - 1 degrees of freedom, times √(1 + 1/n))
n = length(ensemble)
student_t = Dict(2 => 12.71, 3 => 4.303, 4 => 3.182, 5 => 2.776, 6 => 2.571)
bound = haskey(student_t, n) ? student_t[n] * sqrt(1 + 1 / n) : NaN

println("\n######## Years $first_year to $last_year: $n Float64 members, $(length(tests)) Float32 members")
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

println("\nWritten to ", analysis_directory)
