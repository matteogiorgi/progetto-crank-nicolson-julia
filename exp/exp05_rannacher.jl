# EXP05_RANNACHER  Quanti passi di Rannacher servono? nR = 0, 1, 2, 3, 4, 8.
#
# Port di exp/exp05_rannacher.m. Crank-Nicolson in cui i primi nR passi
# sono sostituiti, ciascuno, da due mezzi passi impliciti. Si confrontano
# i valori di nR su call e binaria di Parametri(), Smax = 4E.
#
# Parte 1, regime critico (NS = 1601, Nt = 51): errore massimo su
# [E/2, 3E/2] di prezzo, Delta e Gamma per ogni nR.
# Parte 2, dt proporzionale a dS: errore della binaria in S0 = E, per
# vedere se nR cambia l'ordine.
#
# Salva fig/exp05_rannacher.png.

include("comuni.jl")

function exp05_rannacher()
    par = Parametri()
    E = par.E
    Smax = 4 * E
    nRV = [0, 1, 2, 3, 4, 8]
    nn = length(nRV)
    nomiR = ["nR = $n" for n in nRV]

    # Parte 1: errori nel regime critico
    NS, Nt = 1601, 51
    tipi = [("call", Call()), ("binaria", Binaria())]
    eG = zeros(nn, length(tipi))
    for (q, (nome, opz)) in enumerate(tipi)
        e = zeros(nn, 3)
        for (j, nR) in enumerate(nRV)
            Sv, U = risolvi_theta(opz, par, NS, Nt, Smax, 0.5; nRann=nR)
            D, G = greche_griglia(Sv, U)
            e[j, 1] = errore_vicino(U, bs(opz, :V, Sv, par), Sv, E)
            e[j, 2] = errore_vicino(D, bs(opz, :Delta, Sv, par), Sv, E)
            e[j, 3] = errore_vicino(G, bs(opz, :Gamma, Sv, par), Sv, E)
        end
        eG[:, q] = e[:, 3]
        @printf("\n%s, NS = %d, Nt = %d: errore massimo su [E/2, 3E/2]\n", nome, NS, Nt)
        @printf("%6s %12s %12s %12s\n", "nR", "prezzo", "Delta", "Gamma")
        for j in 1:nn
            @printf("%6d %12.3e %12.3e %12.3e\n", nRV[j], e[j, 1], e[j, 2], e[j, 3])
        end
    end

    f = Figure(; size=(600, 450))
    ax = Axis(f[1, 1]; yscale=log10,
        xlabel=rich("n", subscript("R"),
            " (passi sostituiti da due mezzi passi impliciti)"),
        ylabel="errore massimo sul \u0393", title="Rannacher, NS = $NS, Nt = $Nt")
    for (q, (nome, _)) in enumerate(tipi)
        scatterlines!(ax, nRV, eG[:, q]; label=nome)
    end
    axislegend(ax; position=:rt)
    salva_figura(f, "exp05_rannacher.png")

    # Parte 2: ordine con dt proporzionale a dS
    NSV = [201, 401, 801, 1601]
    e0 = zeros(length(NSV), nn)
    for (i, NS) in enumerate(NSV), (j, nR) in enumerate(nRV)
        Nt = div(NS - 1, 4) + 1
        Sv, U = risolvi_theta(Binaria(), par, NS, Nt, Smax, 0.5; nRann=nR)
        e0[i, j] = errore_griglia(Sv, U, bs(Binaria(), :V, Sv, par), par.S0)[2]
    end
    stampa_tabella("Binaria, errore in S0 = E, Nt - 1 = (NS - 1)/4", "NS", NSV, e0, nomiR)
end

exp05_rannacher()
