# EXP02_GRECHE  Delta e Gamma sulla griglia: implicito, CN, CN + Rannacher.
#
# Port di exp/exp02_greche.m. Call europea di Parametri(), Smax = 4E.
# Delta e Gamma si calcolano dalla soluzione con differenze centrate
# (greche_griglia) e si confrontano con le formule chiuse. L'errore e' il
# massimo su [E/2, 3E/2].
#
# Parte 1, profili: Gamma intorno allo strike su una griglia con pochi
# passi temporali grandi (NS = 801, Nt = 51).
# Parte 2, raffinamento in S a Nt fisso: dt/dS^2 cresce e CN peggiora.
# Accanto all'errore si stampa |g|^(Nt-1), lo smorzamento previsto per le
# alte frequenze vicino allo strike, con g = (1 - x)/(1 + x) e
# x = sig^2 E^2 dt / dS^2 (fattore di amplificazione di CN).
# Parte 3, raffinamento con dt proporzionale a dS: tutti convergono.
#
# Salva fig/exp02_profili.png e fig/exp02_raffinamento.png.

include("comuni.jl")

# errore massimo su Delta e Gamma nei nodi con E/2 <= S <= 3E/2
function errori_greche(par, NS, Nt, Smax, sc)
    Sv, U = risolvi_theta(Call(), par, NS, Nt, Smax, sc.theta; nRann=sc.nRann)
    D, G = greche_griglia(Sv, U)
    k = 0.5 * par.E .<= Sv .<= 1.5 * par.E
    eD = maximum(abs, D[k] - bs(Call(), :Delta, Sv[k], par))
    eG = maximum(abs, G[k] - bs(Call(), :Gamma, Sv[k], par))
    return eD, eG
end

function exp02_greche()
    par = Parametri()
    E = par.E
    Smax = 4 * E
    nomi = [sc.nome for sc in SCHEMI]
    ns = length(SCHEMI)

    # Parte 1: profili del Gamma
    NS, Nt = 801, 51
    f = Figure(; size=(1200, 380))
    for (s, sc) in enumerate(SCHEMI)
        Sv, U = risolvi_theta(Call(), par, NS, Nt, Smax, sc.theta; nRann=sc.nRann)
        _, G = greche_griglia(Sv, U)
        k = 0.7 * E .<= Sv .<= 1.3 * E
        ax = Axis(f[1, s]; xlabel="S", ylabel="\u0393", title=sc.nome)
        lines!(ax, Sv[k], G[k]; linewidth=1.0, label="griglia")
        lines!(ax, Sv[k], bs(Call(), :Gamma, Sv[k], par); color=:black,
            linestyle=:dash, linewidth=1.2, label="esatto")
        s == 1 && axislegend(ax; position=:cb)
    end
    salva_figura(f, "exp02_profili.png")

    # Parte 2: raffinamento in S con Nt fisso
    Nt = 51
    NSV = [101, 201, 401, 801, 1601]
    eG = zeros(length(NSV), ns)
    smorz = zeros(length(NSV))
    for (j, NS) in enumerate(NSV)
        for (s, sc) in enumerate(SCHEMI)
            eG[j, s] = errori_greche(par, NS, Nt, Smax, sc)[2]
        end
        dS = Smax / (NS - 1)
        x = par.sig^2 * E^2 * (par.T / (Nt - 1)) / dS^2
        smorz[j] = abs((1 - x) / (1 + x))^(Nt - 1)
    end
    stampa_tabella("Errore sul Gamma, raffinamento in S (Nt = $Nt)", "NS", NSV, eG, nomi)
    @printf("\n%6s %12s %12s\n", "NS", "dt/dS^2", "|g|^(Nt-1)")
    for (j, NS) in enumerate(NSV)
        dS = Smax / (NS - 1)
        @printf("%6d %12.3e %12.3e\n", NS, (par.T / (Nt - 1)) / dS^2, smorz[j])
    end

    dSV = Smax ./ (NSV .- 1)
    f = Figure(; size=(600, 450))
    # da sinistra a destra la griglia si raffina
    ax = Axis(f[1, 1]; xscale=log10, yscale=log10, xreversed=true, xlabel="\u0394S",
        xticks=tacche(dSV),
        ylabel="errore massimo sul \u0393", title="Raffinamento in S con Nt = $Nt fisso")
    for (s, nome) in enumerate(nomi)
        scatterlines!(ax, dSV, eG[:, s]; label=nome)
    end
    # Gamma esatto nello strike, per scala
    GE = bs_esatta(Call(), E, par).Gamma
    lines!(ax, dSV, fill(GE, length(dSV)); color=:black, linestyle=:dot,
        label="\u0393(E) esatto")
    axislegend(ax; position=:lt)
    salva_figura(f, "exp02_raffinamento.png")

    # Parte 3: raffinamento con dt proporzionale a dS
    eD = zeros(length(NSV), ns)
    eG = zeros(length(NSV), ns)
    for (j, NS) in enumerate(NSV)
        Nt = div(NS - 1, 4) + 1
        for (s, sc) in enumerate(SCHEMI)
            eD[j, s], eG[j, s] = errori_greche(par, NS, Nt, Smax, sc)
        end
    end
    stampa_tabella("Errore sul Delta, Nt - 1 = (NS - 1)/4", "NS", NSV, eD, nomi)
    stampa_tabella("Errore sul Gamma, Nt - 1 = (NS - 1)/4", "NS", NSV, eG, nomi)
end

exp02_greche()
