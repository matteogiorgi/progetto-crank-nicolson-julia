# EXP03_BINARIA  Opzione binaria (payoff discontinuo): CN contro CN + Rannacher.
#
# Port di exp/exp03_binaria.m. Cash-or-nothing call di Parametri() (paga
# 1 se S > E), Smax = 4E. Con il payoff discontinuo le oscillazioni di CN
# compaiono gia' sul prezzo, non solo sul Gamma come per la call
# (exp02_greche).
#
# Nello strike le oscillazioni quasi si annullano, quindi l'errore in
# S0 = E non le vede: nelle parti 1 e 2 si misura l'errore massimo su
# [E/2, 3E/2].
#
# Parte 1, profili: prezzo e Delta intorno allo strike (NS = 1601,
# Nt = 51).
# Parte 2, raffinamento in S a Nt fisso: errore massimo su prezzo e Delta.
# Parte 3, valore del payoff nel nodo S = E: 1/2 (media sulla cella, il
# default di risolvi_theta) contro 0, con dt proporzionale a dS.
#
# Salva fig/exp03_profili.png e fig/exp03_raffinamento.png.

include("comuni.jl")

# errore massimo su prezzo e Delta nei nodi con E/2 <= S <= 3E/2
function errori_vicino(par, NS, Nt, Smax, sc)
    Sv, U = risolvi_theta(Binaria(), par, NS, Nt, Smax, sc.theta; nRann=sc.nRann)
    D, _ = greche_griglia(Sv, U)
    eV = errore_vicino(U, bs(Binaria(), :V, Sv, par), Sv, par.E)
    eD = errore_vicino(D, bs(Binaria(), :Delta, Sv, par), Sv, par.E)
    return eV, eD
end

function exp03_binaria()
    par = Parametri()
    E = par.E
    Smax = 4 * E
    nomi = [sc.nome for sc in SCHEMI]
    ns = length(SCHEMI)

    # Parte 1: profili di prezzo e Delta
    NS, Nt = 1601, 51
    f = Figure(; size=(1200, 700))
    for (s, sc) in enumerate(SCHEMI)
        Sv, U = risolvi_theta(Binaria(), par, NS, Nt, Smax, sc.theta; nRann=sc.nRann)
        D, _ = greche_griglia(Sv, U)
        k = 0.8 * E .<= Sv .<= 1.2 * E
        ax = Axis(f[1, s]; xlabel="S", ylabel="V", title=sc.nome)
        lines!(ax, Sv[k], U[k]; linewidth=1.0, label="griglia")
        lines!(ax, Sv[k], bs(Binaria(), :V, Sv[k], par); color=:black, linestyle=:dash,
            linewidth=1.0, label="esatto")
        s == 1 && axislegend(ax; position=:lt)
        ax = Axis(f[2, s]; xlabel="S", ylabel="\u0394")
        lines!(ax, Sv[k], D[k]; linewidth=1.0)
        lines!(ax, Sv[k], bs(Binaria(), :Delta, Sv[k], par); color=:black,
            linestyle=:dash, linewidth=1.0)
    end
    salva_figura(f, "exp03_profili.png")

    # Parte 2: raffinamento in S con Nt fisso
    Nt = 51
    NSV = [101, 201, 401, 801, 1601, 3201]
    eV = zeros(length(NSV), ns)
    eD = zeros(length(NSV), ns)
    for (j, NS) in enumerate(NSV), (s, sc) in enumerate(SCHEMI)
        eV[j, s], eD[j, s] = errori_vicino(par, NS, Nt, Smax, sc)
    end
    stampa_tabella("Errore massimo sul prezzo in [E/2, 3E/2] (Nt = $Nt)", "NS", NSV, eV,
        nomi)
    stampa_tabella("Errore massimo sul Delta in [E/2, 3E/2] (Nt = $Nt)", "NS", NSV, eD,
        nomi)

    dSV = Smax ./ (NSV .- 1)
    f = Figure(; size=(600, 450))
    # da sinistra a destra la griglia si raffina
    ax = Axis(f[1, 1]; xscale=log10, yscale=log10, xreversed=true, xlabel="\u0394S",
        xticks=tacche(dSV),
        ylabel="errore massimo sul prezzo",
        title="Binaria, raffinamento in S con Nt = $Nt fisso")
    for (s, nome) in enumerate(nomi)
        scatterlines!(ax, dSV, eV[:, s]; label=nome)
    end
    axislegend(ax; position=:lt)
    salva_figura(f, "exp03_raffinamento.png")

    # Parte 3: payoff nel nodo dello strike, 1/2 contro 0
    NSV = [101, 201, 401, 801, 1601]
    # (theta, binNodo), con Rannacher (nRann = 2) per CN
    casi = [(1.0, 0.5), (0.5, 0.5), (0.5, 0.0)]
    nomiCasi = ["implicito, nodo 1/2", "CN + R, nodo 1/2", "CN + R, nodo 0"]
    e0 = zeros(length(NSV), length(casi))
    for (j, NS) in enumerate(NSV), (c, (th, binNodo)) in enumerate(casi)
        Nt = div(NS - 1, 4) + 1
        nRann = th < 1 ? 2 : 0
        Sv, U = risolvi_theta(Binaria(), par, NS, Nt, Smax, th; nRann, binNodo)
        e0[j, c] = errore_griglia(Sv, U, bs(Binaria(), :V, Sv, par), par.S0)[2]
    end
    stampa_tabella("Errore in S0 = E, Nt - 1 = (NS - 1)/4", "NS", NSV, e0, nomiCasi)
end

exp03_binaria()
