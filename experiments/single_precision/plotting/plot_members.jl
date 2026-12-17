# # Annual series of the members
#
#     julia --project=plotting plotting/plot_members.jl
#
# Run in the environment of this directory, which is apart from the one the members run in.
#
# One panel per `annual_<metric>.csv` that `analyse_members.jl` wrote: the standard Float64 members in grey, the treated
# Float32 members in blue, the standard Float32 member in red and a treated Float64 member in black. Saved as `members.png` beside them.

using CairoMakie
using DelimitedFiles: readdlm

directory = joinpath(get(ENV, "SINGLE_PRECISION_OUTPUT", "output"), "analysis")
files = sort(filter(file -> startswith(file, "annual_") && endswith(file, ".csv"), readdir(directory)))

member_color(name) = startswith(name, "float64_standard") ? (:grey50, 0.8) : startswith(name, "float64_treated") ? :black :
                     startswith(name, "float32_treated") ? :dodgerblue : :firebrick

columns = 4
rows = cld(length(files), columns)
figure = Figure(size = (420 * columns, 260 * rows))

for (n, file) in enumerate(files)
    table, header = readdlm(joinpath(directory, file), ','; header = true)
    names = string.(vec(header))[2:end]
    title = replace(file, "annual_" => "", ".csv" => "")
    axis = Axis(figure[cld(n, columns), mod1(n, columns)]; title, xlabel = "year")

    # the Float32 members are drawn last, over the ensemble
    for m in sortperm(names; by = name -> !startswith(name, "float64_standard"))
        lines!(axis, table[:, 1], table[:, m + 1]; color = member_color(names[m]), linewidth = startswith(names[m], "float64_standard") ? 1 : 1.5)
    end
end

Label(figure[0, :], "Standard Float64 members grey, treated Float64 black, treated Float32 blue, standard Float32 red"; fontsize = 18)

save(joinpath(directory, "members.png"), figure)
println("Saved ", joinpath(directory, "members.png"))
