# # Where the wall time of a member goes
#
# Runs the same member several times in one process, changing only what happens on the CPU between time steps,
# and records the wall time of every step:
#
#     julia --project --threads=4 benchmark_variants.jl <Float64|Float32> <standard|treated> [days] [variants]
#
# The median step is the time stepping alone; the mean less the median is what the stalls for forcing reads,
# output and callbacks add. `variants` is a comma-separated subset of the names below.

include("member_simulation.jl")

using Printf
using Statistics: mean, median, quantile

FT = Dict("Float64" => Float64, "Float32" => Float32)[ARGS[1]]
treatment = ARGS[2]
days_run = length(ARGS) > 2 ? parse(Float64, ARGS[3]) : 90

variants = (baseline         = (prefetch = false, async_output = false, conservation_record = true,  diagnostics = true),
            prefetch         = (prefetch = true,  async_output = false, conservation_record = true,  diagnostics = true),
            prefetch_async   = (prefetch = true,  async_output = true,  conservation_record = true,  diagnostics = true),
            no_record        = (prefetch = true,  async_output = true,  conservation_record = false, diagnostics = true),
            no_output        = (prefetch = true,  async_output = false, conservation_record = false, diagnostics = false))

# Changes of the model itself, all without output: the buoyancy gradients stored, and the sea ice computed only
# poleward of 50ᵒS and 35ᵒN, as in the OAEMIP runs
stepping = (prefetch = true, async_output = false, conservation_record = false, diagnostics = false)

variants = merge(variants,
                 (stored_gradients = merge(stepping, (; configuration_options = (; materialize_buoyancy_gradients = true))),
                  banded_sea_ice   = merge(stepping, (; configuration_options = (; sea_ice_immersed_latitudes = (-50, 35)))),
                  stored_banded    = merge(stepping, (; configuration_options = (; materialize_buoyancy_gradients = true,
                                                                                    sea_ice_immersed_latitudes = (-50, 35))))))

# With the environment in ./performance, whose Oceananigans can replay the barotropic substeps from a CUDA graph:
# `capture_launches` turns that on, alone and with the two options above
variants = merge(variants,
                 (graphs        = merge(stepping, (; capture_launches = true)),
                  graphs_stored_banded = merge(variants.stored_banded, (; capture_launches = true))))

selected = length(ARGS) > 3 ? Symbol.(split(ARGS[4], ",")) : collect(keys(variants))

mutable struct StepTimes
    last :: UInt64
    seconds :: Vector{Float64}
end

function (times::StepTimes)(simulation)
    CUDA.functional() && CUDA.synchronize()
    now = time_ns()
    push!(times.seconds, 1e-9 * (now - times.last))
    times.last = time_ns()
    return nothing
end

const warmup_steps = 250 # past compilation, the first forcing reloads and the first write of every output

function capture_launches!(capture)
    isdefined(Oceananigans.Utils, :capture_launches) && (Oceananigans.Utils.capture_launches[] = capture)
    return nothing
end

function run_variant(variant, options)
    capture_launches!(get(options, :capture_launches, false))
    options = Base.structdiff(options, NamedTuple{(:capture_launches,)})
    name = string(member_name(FT, treatment, 0), "_", variant)
    output_directory = joinpath(get(ENV, "SINGLE_PRECISION_OUTPUT", "output"), name)
    simulation = member_simulation(FT, treatment, 0; years = days_run / 365, output_directory, name, options...)

    times = StepTimes(time_ns(), Float64[])
    add_callback!(simulation, times, IterationInterval(1); name = :step_times)

    try
        run!(simulation)
    finally
        flush_output!(simulation)
    end

    return times.seconds[warmup_steps+2:end] # the first entry is the callback's call at iteration 0
end

results = Dict{Symbol, Vector{Float64}}()

for variant in selected
    @info "######## benchmark variant $variant" variants[variant]
    try
        results[variant] = run_variant(variant, variants[variant])
    catch exception
        @error "benchmark variant $variant failed" exception = (exception, catch_backtrace())
    end
    GC.gc(true)
    CUDA.functional() && CUDA.reclaim()
end

println("\n######## benchmark summary: ", FT, " ", treatment, ", ", Threads.nthreads(), " threads, steps after the first ", warmup_steps)
@printf("%-16s %6s %9s %9s %9s %9s %9s %10s %8s\n", "variant", "steps", "mean ms", "median ms", "p90 ms", "p99 ms", "max ms", "stall ms", "stall %")

for variant in filter(variant -> haskey(results, variant), selected)
    seconds = results[variant]
    stall = mean(seconds) - median(seconds)
    @printf("%-16s %6d %9.1f %9.1f %9.1f %9.1f %9.1f %10.1f %8.1f\n", variant, length(seconds), 1e3 * mean(seconds),
            1e3 * median(seconds), 1e3 * quantile(seconds, 0.9), 1e3 * quantile(seconds, 0.99), 1e3 * maximum(seconds),
            1e3 * stall, 100 * stall / mean(seconds))
end

jldsave(joinpath(get(ENV, "SINGLE_PRECISION_OUTPUT", "output"), string("benchmark_", member_name(FT, treatment, 0), ".jld2"));
        results = Dict(string(variant) => seconds for (variant, seconds) in results))
