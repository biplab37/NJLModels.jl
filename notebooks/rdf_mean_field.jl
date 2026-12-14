using NJLModels, NJLModels.Zablocki

# 1. Parameters
param = Zablocki.ParametersRDF4(m0=0)   # also ParametersRDF2(), ParametersRDF3(), ParametersRDF4()
pyp = PolyakovParameters(T0=0.208) # default T0 = 0.27 (or e.g. PolyakovParameters(T0=0.208))

# 2. Single point (T, mu) in GeV
T = 0.15
mu = 0.0

res = Zablocki.massgap_rdf(T, mu, param, pyp)
condensate, Phi, Phibar = res.zero
m = Zablocki._get_mass(condensate, param)

# 3. Temperature scan at fixed mu
trange = 0.01:0.001:0.2
cond_T, Phi_T, Phibar_T = Zablocki.massgap_rdf(trange, 0.0, param, plp)
m_T = Zablocki._get_mass.(cond_T, Ref(param))

using Plots

plot(trange[2:end], diff(m_T))

plot(trange, cond_T/cond_T[1] )
plot!(trange, [1 - exp(-m_T[i]/trange[i]) for i in eachindex(trange)])


# vanilla NJL model
param1 = Zablocki.Parameters1(m0 = 0.0)

sol = massgap(0.01, 0.0, param1).zero

function _get_cond(m, param)
    return - (m -param.m0) /(2*param.Gs)
end

ms, oms = massgap(trange, 0.0, param1)

conds = _get_cond.(ms, Ref(param1))

plot(trange, conds/conds[1])

using LsqFit


plot!(trange, [1 - 1.2*exp(-ms[i]/trange[i]) for i in eachindex(trange)])


## MEan field level is done. plotting will be done later below if things work out!