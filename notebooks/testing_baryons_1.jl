# checking if I can make the baryons work for the last time before the defense.

using NJLModels, NJLModels.Zablocki

# quark mass calculation

param = Zablocki.ParametersRDF4()
plp = Zablocki.PolyakovParameters(T0=0.208)

m1, phi1, phibar1 = Zablocki.gap_rdf(0.01, 0.0, param, plp)

cond, _, _ = Zablocki.massgap_rdf(0.01, 0.0, param, plp).zero

cond0, _, _ = Zablocki.massgap_rdf(0.001, 0.0, param, plp).zero

_, _, GS, GPS = Zablocki._get_rdf_couplings(cond, cond0, param.a, param.D0)


param1 = Zablocki.Parameters1(m0 = param.m0, Λ=param.Λ, GD = 5.165, Gs=GS )
# get baryon mass
@time Zablocki._get_baryon_mass_spectral(0.01, 0.0, m1, param1, phi1, phibar1)

spec1 = Zablocki._get_interpolated_spectral_rdf(0.01, 0.0, m1, param1, phi1, phibar1)

@time Zablocki.spectral_function_D_normal_rdf(0.01, 0.0, 1.0, 0.1, m1, param1, phi1, phibar1)
spec1(1.0, 0.1)

@time imag1 = Zablocki._get_interpolated_imagpart_baryon_q0_rdf(spec1, 0.01, 0.0, m1, param1, phi1, phibar1)

using Plots

plot(0.0:0.01:3.0, imag1)

## differnet temp
t2 = 0.19
c2, phi2, phibar2 = Zablocki.massgap_rdf(t2, 0.0, param, plp).zero
m2 = Zablocki._get_mass(c2, param)

spec2 = Zablocki._get_interpolated_spectral_rdf(t2, 0.0, m2, param1, phi2, phibar2);

imag2 = Zablocki._get_interpolated_imagpart_baryon_q0_rdf(spec2, t2, 0.0, m2, param1, phi2, phibar2)

plot(0.0:0.01:3.0, imag2)

Zablocki.find_diquark_energy_q_rdf(t2, 0.0, 0.0, m2, param1, phi2, phibar2)

# diquark checking

Zablocki.find_mass_D_q0_rdf(0.01, 0.0, m1, param1, phi1, phibar1)

function get_mass_D(t)
    M, Ph, PhB = Zablocki.gap_rdf(t, 0.0, param, plp)
    return Zablocki.find_mass_D_q0_rdf(t, 0.0, M, param1, Ph, PhB)
end

trange = 0.01:0.001:0.25
data_massesD = zeros(length(trange))
initD = 2*m1
gammD = 0.1

Zablocki.gap_rdf(0.2, 0.0, param, plp)

for i in eachindex(trange)
    data_massesD[i] = Zablocki.find_mass_D_q0_rdf(trange[i], 0.0, m_T[i], param1, Phi_T[i], Phibar_T[i], [initD, 0.1])[1]
    initD = data_massesD[i]
end

massesD = [get_mass_D(t)[1] for t in trange]

plot(trange, massesD)

plot(trange, data_massesD)
plot!(trange, 2*m_T)

