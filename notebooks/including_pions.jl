param2 = Zablocki.ParametersMaslov()

@time Zablocki.pressure_fluctuation_pi(0.1, 0.0, param2)
@time Zablocki.pressure_boosted_pi(0.1, 0.0, param2)


using Revise

gap_mean = gap_mean_field(0.01, 0.0, param2)

@time gap_fluctuations(0.01, 0.0, param2, guess=gap_mean)

@time Zablocki.gap_fluctuations2(0.01, 0.0, param2, guess=gap_mean)

@time potential_mean_field(0.01, 0.0, 0.3, param2)
@time potential_fluctuations(0.01, 0.0, 0.3, param2)

### now plotting at different values of temperature
gap_mean1 = gap_mean_field(0.01, 0.0, param1)
@time gap_fluctuations(0.01, 0.0, param1, guess=gap_mean1)

trange = range(0.01, 0.17, length=16)

param3 = Zablocki.ParametersMaslov(m0=0.00001)

LD1 = 1.0
data_mean = zeros(length(trange))
data_gen = zeros(length(trange))

using ProgressMeter

@showprogress Threads.@threads for i in eachindex(trange)
    data_mean[i] = gap_mean_field(trange[i], 0.0, param3)
    data_gen[i] = Zablocki.gap_fluctuations(trange[i], 0.0, param3, guess=data_mean[i], rtol=1e-3, LD=1.0)
end

Zablocki.gap_fluctuations(0.01, 0.0, param3)

plot(trange, data_mean)
plot!(trange, data_gen)

using Roots

mrange = range(0.01, 0.5, length=16);

using UsefulFunctions

gap_mean_field(0.03, 0.0, param3)

pot_tot(m) = potential_total(0.03, 0.0, m, param3, rtol=1e-3)
pot_tot_der(m) = UsefulFunctions._first_derivative_smooth(x->potential_total(0.03, 0.0, x, param3, rtol=1e-3), m, dx=1e-3)

@time pot_tot_der(0.001)

pots = zeros(length(mrange));

@showprogress Threads.@threads for i in eachindex(mrange)
    pots[i] = pot_tot_der(mrange[i])
end

plot!(mrange, pots)

@time UsefulFunctions.NewtonRaphson(pot_tot_der, 0.3)
using Roots
@time find_zero(pot_tot_der, (0.001, 0.5), xatol=1e-2)

@time UsefulFunctions.bisection(pot_tot_der, 0.1, 0.5, 15)

pot_tot_der(0.301)

