# EXP01_CONVERGENZA  Ordini di convergenza di implicito, CN e CN + Rannacher.
#
# Port di exp/exp01_convergenza.m. E' la versione theta di
# convergenzafd.m del laboratorio, sulla stessa call europea
# (Parametri(), Smax = 4E, strike su un nodo).
#
# Parte 1, errore in tempo: NS grande (errore in S trascurabile), Nt che
# raddoppia. Attesi rapporti ~2 per l'implicito, ~4 per CN.
# Parte 2, errore in S: Nt grande, NS che raddoppia. Attesi rapporti ~4
# per tutti gli schemi (le derivate in S sono le stesse).
#
# Stampa le tabelle e salva fig/exp01_tempo.png e fig/exp01_spazio.png.

include("comuni.jl")

# errore nel nodo S0
function errore_S0(par, NS, Nt, Smax, sc)
    Sv, U = risolvi_theta(Call(), par, NS, Nt, Smax, sc.theta; nRann=sc.nRann)
    return errore_griglia(Sv, U, bs(Call(), :V, Sv, par), par.S0)[2]
end

function exp01_convergenza()
    par = Parametri()
    Smax = 4 * par.E
    nomi = [sc.nome for sc in SCHEMI]

    # Parte 1: convergenza in tempo
    NS = 4001  # dS = 0.1
    NtV = [26, 51, 101, 201, 401, 801]
    eT = [errore_S0(par, NS, Nt, Smax, sc) for Nt in NtV, sc in SCHEMI]
    dtV = par.T ./ (NtV .- 1)
    stampa_tabella("Errore in S0 contro dt (NS = $NS)", "Nt", NtV, eT, nomi)

    f = Figure(; size=(600, 450))
    ax = Axis(f[1, 1]; xscale=log10, yscale=log10, xlabel="\u0394t", xticks=tacche(dtV),
        ylabel=rich("errore in S", subscript("0")), title="Convergenza in tempo (NS = $NS)")
    for (s, nome) in enumerate(nomi)
        scatterlines!(ax, dtV, eT[:, s]; label=nome)
    end
    lines!(ax, dtV, eT[end, 1] * (dtV / dtV[end]); color=:black, linestyle=:dash,
        label="pendenza 1")
    lines!(ax, dtV, eT[end-2, 3] * (dtV / dtV[end-2]) .^ 2; color=:black,
        linestyle=:dot, label="pendenza 2")
    axislegend(ax; position=:rb)
    salva_figura(f, "exp01_tempo.png")

    # Parte 2: convergenza in S
    Nt = 2001
    NSV = [101, 201, 401, 801]  # strike su un nodo: (NS - 1) multiplo di 4
    eS = [errore_S0(par, NS, Nt, Smax, sc) for NS in NSV, sc in SCHEMI]
    dSV = Smax ./ (NSV .- 1)
    stampa_tabella("Errore in S0 contro dS (Nt = $Nt)", "NS", NSV, eS, nomi)

    f = Figure(; size=(600, 450))
    ax = Axis(f[1, 1]; xscale=log10, yscale=log10, xlabel="\u0394S", xticks=tacche(dSV),
        ylabel=rich("errore in S", subscript("0")), title="Convergenza in S (Nt = $Nt)")
    for (s, nome) in enumerate(nomi)
        scatterlines!(ax, dSV, eS[:, s]; label=nome)
    end
    lines!(ax, dSV, eS[end, 3] * (dSV / dSV[end]) .^ 2; color=:black, linestyle=:dot,
        label="pendenza 2")
    axislegend(ax; position=:rb)
    salva_figura(f, "exp01_spazio.png")
end

exp01_convergenza()
