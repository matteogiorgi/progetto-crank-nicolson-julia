# MAIN  Punto di ingresso del progetto: test, poi esperimenti (come
# main.m nel progetto MATLAB).
#
# Si lancia dalla radice del progetto:
#
#     julia main.jl
#
# Ogni esperimento gira in un processo Julia separato, con l'ambiente di
# exp/: gli script non vedono le definizioni l'uno dell'altro e i tempi
# misurati non risentono degli esperimenti precedenti. Il costo e' la
# compilazione ripetuta di CairoMakie a ogni processo.

const RADICE = @__DIR__
const ESPERIMENTI = [
    "exp01_convergenza",
    "exp02_greche",
    "exp03_binaria",
    "exp04_efficienza",
    "exp05_rannacher",
    "exp06_esplicito",
    "exp07_greche_ad",
]

julia = Base.julia_cmd()
run(`$julia --project=$RADICE -e 'using Pkg; Pkg.test()'`)
for e in ESPERIMENTI
    println("\n=== ", e)
    run(`$julia --project=$(joinpath(RADICE, "exp")) $(joinpath(RADICE, "exp", e * ".jl"))`)
end
