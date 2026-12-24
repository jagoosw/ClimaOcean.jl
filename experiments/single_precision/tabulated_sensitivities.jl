# # Tabulated expansion coefficients for the re-centered equation of state
#
# `TEOS10EquationOfState` takes the thermal expansion and haline contraction coefficients from their own
# polynomials, which differ from the derivatives of its density polynomial by a few parts in 10⁹, where the
# re-centered equation of state differentiates the density polynomial. Including this file makes the re-centered
# equation of state take its coefficients from the polynomials of `TEOS10EquationOfState` too, which leaves the
# level-relative buoyancy as its only difference. This is a diagnostic for Float64 members, and overwrites methods
# of Oceananigans.

using Oceananigans.BuoyancyFormulations: BuoyancyFormulations, RecenteredEquationOfState, Zᶜᶜᶜ, Zᶜᶜᶠ, θ_and_sᴬ
using Oceananigans.Operators: ℑxᶠᵃᵃ, ℑyᵃᶠᵃ, ℑzᵃᵃᶠ
using SeawaterPolynomials: SeawaterPolynomials

for coefficient in (:thermal_expansion, :haline_contraction)
    ccc = Symbol(coefficient, :ᶜᶜᶜ)
    fcc = Symbol(coefficient, :ᶠᶜᶜ)
    cfc = Symbol(coefficient, :ᶜᶠᶜ)
    ccf = Symbol(coefficient, :ᶜᶜᶠ)

    @eval begin
        @inline BuoyancyFormulations.$ccc(i, j, k, grid, eos::RecenteredEquationOfState, θ, sᴬ) =
            SeawaterPolynomials.$coefficient(θ_and_sᴬ(i, j, k, θ, sᴬ)..., Zᶜᶜᶜ(i, j, k, grid), eos)

        @inline BuoyancyFormulations.$fcc(i, j, k, grid, eos::RecenteredEquationOfState, θ, sᴬ) =
            SeawaterPolynomials.$coefficient(ℑxᶠᵃᵃ(i, j, k, grid, θ), ℑxᶠᵃᵃ(i, j, k, grid, sᴬ), Zᶜᶜᶜ(i, j, k, grid), eos)

        @inline BuoyancyFormulations.$cfc(i, j, k, grid, eos::RecenteredEquationOfState, θ, sᴬ) =
            SeawaterPolynomials.$coefficient(ℑyᵃᶠᵃ(i, j, k, grid, θ), ℑyᵃᶠᵃ(i, j, k, grid, sᴬ), Zᶜᶜᶜ(i, j, k, grid), eos)

        @inline BuoyancyFormulations.$ccf(i, j, k, grid, eos::RecenteredEquationOfState, θ, sᴬ) =
            SeawaterPolynomials.$coefficient(ℑzᵃᵃᶠ(i, j, k, grid, θ), ℑzᵃᵃᶠ(i, j, k, grid, sᴬ), Zᶜᶜᶠ(i, j, k, grid), eos)
    end
end
