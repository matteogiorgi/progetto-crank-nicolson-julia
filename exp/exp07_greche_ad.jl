# EXP07_GRECHE_AD  Theta, Vega e Rho dallo schema con la differenziazione
# automatica (ForwardDiff). Esperimento nuovo, senza equivalente MATLAB.
#
# Call europea di Parametri(), Smax = 4E. greche_ad risolve una volta
# sola con numeri duali e restituisce su tutta la griglia le derivate
# esatte della soluzione discreta rispetto a sig, r e T. L'errore e' il
# massimo su [E/2, 3E/2].
#
# Parte 1, profili: Theta, Vega e Rho intorno allo strike con pochi passi
# temporali grandi (NS = 801, Nt = 51, come exp02 parte 1), per i tre
# schemi.
# Parte 2, raffinamento con dt proporzionale a dS (CN + Rannacher): le
# greche AD convergono alle esatte con l'ordine dello schema.
# Parte 3, AD contro differenze finite sullo schema (bump-and-revalue):
# differenza fra le due al variare del passo h, e tempo di calcolo.
#
# Salva fig/exp07_profili.png e fig/exp07_passo.png.

include("comuni.jl")

const GRECHE = [
    (campo=:Theta, etichetta="\u0398", parametro=:T, segno=-1),
    (campo=:Vega, etichetta="Vega", parametro=:sig, segno=1),
    (campo=:Rho, etichetta="\u03c1", parametro=:r, segno=1),
]

# differenze finite centrate sullo schema: due risoluzioni per greca
function greca_fd(par, gr, h, NS, Nt, Smax, sc)
    v = getfield(par, gr.parametro)
    _, Up = risolvi_theta(Call(), Parametri(par; gr.parametro => v + h), NS, Nt, Smax,
        sc.theta; nRann=sc.nRann)
    _, Um = risolvi_theta(Call(), Parametri(par; gr.parametro => v - h), NS, Nt, Smax,
        sc.theta; nRann=sc.nRann)
    return gr.segno * (Up - Um) / (2h)
end

function exp07_greche_ad()
    par = Parametri()
    E = par.E
    Smax = 4 * E
    cn = SCHEMI[3]  # CN + Rannacher

    # Parte 1: profili
    NS, Nt = 801, 51
    f = Figure(; size=(1200, 1000))
    for (s, sc) in enumerate(SCHEMI)
        g = greche_ad(Call(), par, NS, Nt, Smax, sc.theta; nRann=sc.nRann)
        k = 0.7 * E .<= g.Svet .<= 1.3 * E
        Label(f[0, s], sc.nome; font=:bold, tellwidth=false)
        for (i, gr) in enumerate(GRECHE)
            ax = Axis(f[i, s]; xlabel="S", ylabel=gr.etichetta)
            lines!(ax, g.Svet[k], getproperty(g, gr.campo)[k]; linewidth=1.0, label="AD")
            lines!(ax, g.Svet[k], bs(Call(), gr.campo, g.Svet[k], par); color=:black,
                linestyle=:dash, linewidth=1.2, label="esatto")
            (i, s) == (1, 1) && axislegend(ax; position=:lb)
        end
    end
    salva_figura(f, "exp07_profili.png")

    # Parte 2: raffinamento con dt proporzionale a dS, CN + Rannacher
    NSV = [101, 201, 401, 801, 1601]
    err = zeros(length(NSV), length(GRECHE))
    for (j, NS) in enumerate(NSV)
        Nt = div(NS - 1, 4) + 1
        g = greche_ad(Call(), par, NS, Nt, Smax, cn.theta; nRann=cn.nRann)
        k = 0.5 * E .<= g.Svet .<= 1.5 * E
        for (i, gr) in enumerate(GRECHE)
            esatta = bs(Call(), gr.campo, g.Svet[k], par)
            err[j, i] = maximum(abs, getproperty(g, gr.campo)[k] - esatta)
        end
    end
    stampa_tabella("Errore delle greche AD, CN + Rannacher, Nt - 1 = (NS - 1)/4", "NS",
        NSV, err, [String(gr.campo) for gr in GRECHE])

    # Parte 3: AD contro differenze finite sullo stesso schema
    NS, Nt = 401, 101
    g = greche_ad(Call(), par, NS, Nt, Smax, cn.theta; nRann=cn.nRann)
    k = 0.5 * E .<= g.Svet .<= 1.5 * E
    hv = 10.0 .^ (-1:-1:-9)
    dfa = zeros(length(hv), length(GRECHE))
    for (j, h) in enumerate(hv), (i, gr) in enumerate(GRECHE)
        fd = greca_fd(par, gr, h, NS, Nt, Smax, cn)
        dfa[j, i] = maximum(abs, fd[k] - getproperty(g, gr.campo)[k])
    end
    @printf("\nDifferenze finite contro AD sullo schema (NS = %d, Nt = %d)\n", NS, Nt)
    @printf("%8s", "h")
    foreach(gr -> @printf(" %12s", gr.campo), GRECHE)
    println()
    for (j, h) in enumerate(hv)
        @printf("%8.0e", h)
        foreach(i -> @printf(" %12.3e", dfa[j, i]), eachindex(GRECHE))
        println()
    end

    f = Figure(; size=(600, 450))
    ax = Axis(f[1, 1]; xscale=log10, yscale=log10, xreversed=true, xlabel="passo h",
        xticks=10.0 .^ (-9:2:-1),
        xtickformat=vs -> [rich("10", superscript(string(round(Int, log10(v)))))
                           for v in vs],
        ylabel="max |differenze finite - AD|",
        title="Differenze finite centrate contro AD")
    for (i, gr) in enumerate(GRECHE)
        scatterlines!(ax, hv, dfa[:, i]; label=gr.etichetta)
    end
    # pendenza 2: errore di troncamento delle differenze centrate
    lines!(ax, hv[1:5], dfa[1, 2] * (hv[1:5] / hv[1]) .^ 2; color=:gray,
        linestyle=:dash, label=rich("O(h", superscript("2"), ")"))
    axislegend(ax; position=:rt)
    salva_figura(f, "exp07_passo.png")

    # tempo: una risoluzione con duali contro una in Float64 e le sei
    # delle differenze finite (h = 1e-4)
    tempo(fun) = minimum(@elapsed(fun()) for _ in 1:5)
    tAD = tempo(() -> greche_ad(Call(), par, NS, Nt, Smax, cn.theta; nRann=cn.nRann))
    t1 = tempo(() -> risolvi_theta(Call(), par, NS, Nt, Smax, cn.theta; nRann=cn.nRann))
    tFD = tempo(() -> foreach(gr -> greca_fd(par, gr, 1e-4, NS, Nt, Smax, cn), GRECHE))
    @printf("\nTempo (NS = %d, Nt = %d, minimo su 5 esecuzioni)\n", NS, Nt)
    @printf("%-40s %10.2f ms\n", "una risoluzione in Float64", 1e3 * t1)
    @printf("%-40s %10.2f ms\n", "greche_ad (una risoluzione con duali)", 1e3 * tAD)
    @printf("%-40s %10.2f ms\n", "differenze finite (sei risoluzioni)", 1e3 * tFD)
end

exp07_greche_ad()
