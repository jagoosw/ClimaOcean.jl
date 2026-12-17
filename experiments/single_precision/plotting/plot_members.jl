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
# the others.

using CairoMakie
using DelimitedFiles: readdlm

directory = joinpath(get(ENV, "SINGLE_PRECISION_OUTPUT", "output"), "analysis")
files = sort(filter(file -> startswith(file, "annual_") && endswith(file, ".csv"), readdir(directory)))

reference(name) = startswith(name, "float64_standard")

member_color(name) = reference(name) ? (:grey50, 0.8) : startswith(name, "float64_treated") ? :black :
                     startswith(name, "float32_treated") ? :dodgerblue : :firebrick

# The mean of the members that have the year
function reference_mean(values)
    present = filter(!isnan, values)
    return isempty(present) ? NaN : sum(present) / length(present)
end

function plot_errors(filename, shown)
    columns = 4
    rows = cld(length(files), columns)
    figure = Figure(size = (420 * columns, 260 * rows))

    for (n, file) in enumerate(files)
        table, header = readdlm(joinpath(directory, file), ','; header = true)
        names = string.(vec(header))[2:end]
        years = table[:, 1]
        values = Float64.(table[:, 2:end])
        ensemble_mean = [reference_mean(values[year, reference.(names)]) for year in axes(values, 1)]

        title = replace(file, "annual_" => "", ".csv" => "")
        axis = Axis(figure[cld(n, columns), mod1(n, columns)]; title, xlabel = "year", ylabel = "member − Float64 mean")
        hlines!(axis, 0; color = :black, linewidth = 0.5)

        # the other members are drawn last, over the ensemble
        for m in sortperm(names; by = !reference)
            shown(names[m]) || continue
            lines!(axis, years, values[:, m] .- ensemble_mean; color = member_color(names[m]), linewidth = reference(names[m]) ? 1 : 1.5)
        end
    end

    Label(figure[0, :], "Member less the standard Float64 mean: standard Float64 grey, treated Float64 black, treated Float32 blue, standard Float32 red"; fontsize = 18)

    save(joinpath(directory, filename), figure)
    println("Saved ", joinpath(directory, filename))
    return nothing
end

plot_errors("member_errors.png", name -> true)
plot_errors("member_errors_treated.png", name -> !startswith(name, "float32_standard"))
