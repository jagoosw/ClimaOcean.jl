# Single-precision OMIP experiment

Does the one-degree OMIP simulation in `Float32` stay inside the spread of a `Float64` ensemble? This is the
global test of the single-precision work in Oceananigans (CliMA/Oceananigans.jl#6699 to #6702) and
SeawaterPolynomials (CliMA/SeawaterPolynomials.jl#59).

## Members

All members are `OneDegree(forcing_dataset = RepeatYearJRA55())`: the 1990 repeat year, so every member sees the
same forcing every year and the spread between members is internal variability alone.

| Members | Float type | Equation of state | Tracer sums | Purpose |
|---|---|---|---|---|
| `float64_standard_0` to `_4` | `Float64` | TEOS-10 | plain | the ensemble that bounds each diagnostic |
| `float32_treated_0` to `_2` | `Float32` | re-centered TEOS-10 | `Compensated()` | the test |
| `float32_standard_0` | `Float32` | TEOS-10 | plain | shows that the diagnostics detect a failure |

Member 0 is unperturbed. Member `n > 0` adds `1e-3 K × randn × exp(z / 1000 m)` to the initial temperature with
seed `n` (`SINGLE_PRECISION_PERTURBATION` changes the amplitude). The re-centered equation of state takes its
reference profiles from the unperturbed initial state, so they are the same in every treated member.

## Running

The environment takes Oceananigans, SeawaterPolynomials and NumericalEarth from the branches named in
`Project.toml`.

```
bash link_data.sh                                                  # link the input data already on Bouchet into ./data
mkdir -p logs && sbatch instantiate.sh                             # instantiate and precompile on a GPU node
YEARS=1 sbatch --array=0,5 --time=6:00:00 submit_members.sh        # a one-year Float64 and treated Float32 pair
sbatch submit_members.sh                                           # all nine members for 50 years
sbatch submit_analysis.sh                                          # the comparison below, then its plot
```

`link_data.sh` links the repeat-year JRA55-do forcing, the eORCA1 mesh, the World Ocean Atlas, SeaWiFS and ECCO
sea ice files from the OAEMIP data directory into `./data`, and the jobs set `NUMERICALEARTH_DATA_DIRECTORY` to
it, so nothing is downloaded.

Each member writes the output of `add_omip_diagnostics!`, a checkpoint every year, and
`<name>_conservation.jld2`: the volume, heat and salt content, mean sea level, level-mean temperature and
salinity, and sea ice and snow volume every 5 days, summed in `Float64` on the CPU from a copy of the state. The
integrals of `add_omip_diagnostics!` are summed on the device in the model's float type, which in `Float32` is too
coarse for this comparison.

`plotting/analyse_members.jl` takes annual means of the conserved totals, the temperature and salinity of three depth
bands, the sea surface, the sea ice of each hemisphere, the Atlantic overturning at 26.5ᵒN and the Drake Passage
transport, and reports, over a window of years, the departure of every `Float32` member from the `Float64`
ensemble mean as a ratio to the ensemble standard deviation. `plotting/plot_members.jl` draws the annual series;
`plotting` is an environment of its own, apart from the one the members run in, and both scripts run in it.

## What the configuration needed

- `OMIPConfiguration` has `timestepper` and `equation_of_state` settings, and `omip_ocean` builds the equation of
  state from the initial temperature and salinity.
- The biharmonic timescale and `henyey_diffusivity` are computed in the float type of the grid.
- `Oceananigans.defaults.FloatType` is set before the configuration is built, because the closures are built
  with it.
- In NumericalEarth, `TotalWaterNormalization` adds its rescaling of temperature and salinity as an increment
  through the time stepper's `rounding` when one is set. In `Float32` the rescaling factor rounds to one in deep
  columns.
