# Crank-Nicolson e greche per Black-Scholes: versione Julia del
# progetto in ../progetto-crank-nicolson (MATLAB/Octave).
module CrankNicolson

import ForwardDiff
using LinearAlgebra: Tridiagonal, ldiv!, lu
using Printf: @printf
using SpecialFunctions: erfc

export Parametri
export Opzione, Call, Put, Binaria, bs_esatta
export thomas, thomas!
export risolvi_theta, errore_griglia, greche_griglia, greche_ad
export stampa_tabella

include("parametri.jl")
include("bs_esatta.jl")
include("thomas.jl")
include("risolvi_theta.jl")
include("griglia.jl")
include("greche_ad.jl")
include("stampa_tabella.jl")

end # module
