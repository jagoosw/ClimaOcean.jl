# # Annual errors of the members
#
#     julia --project=plotting plotting/plot_members.jl
#
# Run in the environment of this directory, which is apart from the one the members run in.
#
# One panel per `annual_<metric>.csv` that `analyse_members.jl` wrote: every member less the mean of the standard
# Float64 members of the same year. The standard Float64 members are grey, a treated Float64 member black, the
# treated Float32 members blue and the standard Float32 member red. Saved beside the tables as
# `member_errors.png`, and as `member_errors_treated.png` without the standard Float32 member, whose errors hide
# the others. `member_values.png` has the members themselves, each for every year it has, which the errors cannot
# show past the last year of the standard Float64 members.
#
# `SINGLE_PRECISION_HIGHLIGHT=<member>` draws that member in orange over the others and shows only the years it
# has: for a short test run beside the 50-year members, which otherwise look the same as it.
#
# `SINGLE_PRECISION_EXCLUDE=<member>,<member>` leaves members out of the plots and of the Float64 mean.
# `SINGLE_PRECISION_COMPARE=<output directory>` adds the standard Float64 members of another experiment in green,
# from the tables of its `analysis` directory, less the Float64 mean of this one.

using CairoMakie
using DelimitedFiles: readdlm

directory = joinpath(get(ENV, "SINGLE_PRECISION_OUTPUT", "output"), "analysis")
files = sort(filter(file -> startswith(file, "annual_") && endswith(file, ".csv"), readdir(directory)))

reference(name) = startswith(name, "float64_standard")

highlight = get(ENV, "SINGLE_PRECISION_HIGHLIGHT", "")
excluded = split(get(ENV, "SINGLE_PRECISION_EXCLUDE", ""), ','; keepempty = false)
compared_directory = get(ENV, "SINGLE_PRECISION_COMPARE", "")

# The standard Float64 members of the other experiment over the years of this one, with NaN where it has none
function compared_members(file, years)
    path = joinpath(compared_directory, "analysis", file)
    (isempty(compared_directory) || !isfile(path)) && return zeros(length(years), 0)
    table, header = readdlm(path, ','; header = true)
    columns = findall(reference, string.(vec(header)))
    values = fill(NaN, length(years), length(columns))
    for (row, year) in enumerate(years)
        r = findfirst(==(year), table[:, 1])
        isnothing(r) || (values[row, :] .= Float64.(table[r, columns]))
    end
    return values
end

member_color(name) = name == highlight ? :darkorange : reference(name) ? (:grey50, 0.8) : occursin("tabulated", name) ? :purple :
                     startswith(name, "float64_treated") ? :black :
                     startswith(name, "float32_treated") ? :dodgerblue : :firebrick

# The mean of the members that have the year
function reference_mean(values)
    present = filter(!isnan, values)
    return isempty(present) ? NaN : sum(present) / length(present)
end

function plot_members(filename, shown; errors = true)
    columns = 4
    rows = cld(length(files), columns)
    figure = Figure(size = (420 * columns, 260 * rows))

    for (n, file) in enumerate(files)
        table, header = readdlm(joinpath(directory, file), ','; header = true)
        kept = findall(name -> !(name in excluded), string.(vec(header))[2:end])
        names = string.(vec(header))[2:end][kept]
        years = table[:, 1]
        values = Float64.(table[:, 2:end])[:, kept]
        ensemble_mean = [reference_mean(values[year, reference.(names)]) for year in axes(values, 1)]

        title = replace(file, "annual_" => "", ".csv" => "")
        axis = Axis(figure[cld(n, columns), mod1(n, columns)]; title, xlabel = "year", ylabel = errors ? "member − Float64 mean" : "member")
        errors && hlines!(axis, 0; color = :black, linewidth = 0.5)
        offset = errors ? ensemble_mean : zero(ensemble_mean)

        # the highlighted member, if any, sets the years shown
        h = findfirst(==(highlight), names)
        last_year = isnothing(h) ? length(years) : something(findlast(!isnan, values[:, h]), length(years))
        shown_years = 1:last_year

        compared = compared_members(file, years)
        for m in axes(compared, 2)
            lines!(axis, years[shown_years], compared[shown_years, m] .- offset[shown_years]; color = (:seagreen, 0.8), linewidth = 1)
        end

        # the other members are drawn over the ensemble, and the highlighted one over them all
        for m in sortperm(names; by = name -> (name == highlight, !reference(name)))
            shown(names[m]) || continue
            scatterlines!(axis, years[shown_years], values[shown_years, m] .- offset[shown_years];
                          color = member_color(names[m]), linewidth = names[m] == highlight ? 2.5 : reference(names[m]) ? 1 : 1.5,
                          markersize = last_year ≤ 5 ? 8 : 0)
        end
    end

    heading = (errors ? "Member less the standard Float64 mean" : "Members") * ": standard Float64 grey, treated Float64 black, treated Float32 blue, standard Float32 red, tabulated coefficients purple"
    isempty(highlight) || (heading *= ", $highlight orange")
    isempty(compared_directory) || (heading *= ", standard Float64 of $(basename(compared_directory)) green")
    Label(figure[0, :], heading; fontsize = 18)

    save(joinpath(directory, filename), figure)
    println("Saved ", joinpath(directory, filename))
    return nothing
end

plot_members("member_errors.png", name -> true)
plot_members("member_errors_treated.png", name -> !startswith(name, "float32_standard"))
plot_members("member_values.png", name -> true; errors = false)
