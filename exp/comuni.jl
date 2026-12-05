# Codice comune agli esperimenti: ogni script lo include con
# include("comuni.jl"). Gli esperimenti hanno un ambiente proprio
# (exp/Project.toml), cosi' CairoMakie non e' una dipendenza del
# pacchetto. Si lanciano dalla radice del progetto:
#
#     julia --project=exp exp/exp02_greche.jl

using CrankNicolson
using CairoMakie
using Printf

# schemi confrontati negli esperimenti
const SCHEMI = [
    (nome="implicito", theta=1.0, nRann=0),
    (nome="Crank-Nicolson", theta=0.5, nRann=0),
    (nome="CN + Rannacher", theta=0.5, nRann=2),
]

"""
    salva_figura(f, nome)

Salva la figura `f` in `fig/<nome>` (PNG). Con `px_per_unit = 2` un
pannello di 600 x 450 punti diventa un'immagine di 1200 x 900 pixel,
simile ai PNG a 150 dpi del progetto MATLAB.
"""
function salva_figura(f, nome)
    percorso = joinpath(@__DIR__, "..", "fig", nome)
    save(percorso, f; px_per_unit=2)
    println("salvata fig/", nome)
end

# componente `g` (:V, :Delta, ...) di bs_esatta su un vettore di prezzi
bs(opz, g, S, par, tau=par.T) = getproperty.(bs_esatta.(opz, S, Ref(par), tau), g)

# errore massimo |x - y| nei nodi con E/2 <= S <= 3E/2
function errore_vicino(x, y, Sv, E)
    k = 0.5 * E .<= Sv .<= 1.5 * E
    return maximum(abs, x[k] - y[k])
end

"""
    tempo_minimo(fun; nRip=3, tRip=0.5)

Tempo di esecuzione di `fun()` in secondi: minimo su `nRip` esecuzioni,
ma una sola se dura piu' di `tRip` secondi (li' il rumore del timer e'
trascurabile). Come tic/toc in exp04_efficienza.m. Restituisce anche il
risultato dell'ultima esecuzione. La prima chiamata di una funzione in
Julia include la compilazione: va fatta prima di misurare.
"""
function tempo_minimo(fun; nRip=3, tRip=0.5)
    t = Inf
    k = 0
    risultato = nothing
    while k == 0 || (k < nRip && t < tRip)
        t0 = time_ns()
        risultato = fun()
        t = min(t, (time_ns() - t0) / 1e9)
        k += 1
    end
    return t, risultato
end

# tacche di un asse logaritmico nei valori del passo (dt o dS): su un
# intervallo stretto le tacche automatiche sono potenze frazionarie di 10
tacche(v) = (v, [@sprintf("%.3g", x) for x in v])
