# Controlli di correttezza: gli stessi di test/test_tutti.m nel progetto
# MATLAB, con la libreria standard Test al posto di controlla().
# Si lancia con `julia --project -e 'using Pkg; Pkg.test()'`.

using CrankNicolson
using ForwardDiff: derivative
using LinearAlgebra: Tridiagonal, norm
using Random: Xoshiro
using Test

par = Parametri()

# componente `g` (:V, :Delta, ...) di bs_esatta su un vettore di prezzi
bs(opz, g, S, par, tau=par.T) = getproperty.(bs_esatta.(opz, S, Ref(par), tau), g)

@testset "CrankNicolson" begin
    @testset "Thomas" begin
        # 1. contro backslash su un sistema a dominanza diagonale
        rng = Xoshiro(1)
        n = 50
        a, c, d = rand(rng, n), rand(rng, n), rand(rng, n)
        b = 2 .+ a .+ c
        A = Tridiagonal(a[2:n], b, c[1:(n-1)])
        @test norm(thomas(a, b, c, d) - A \ d, Inf) <= 1e-12

        # stesso codice, aritmetica esatta: con i razionali la soluzione
        # coincide con quella di backslash, senza tolleranza (BigInt: con
        # Int64 numeratori e denominatori vanno in overflow, e Julia lo
        # segnala con un errore)
        ar, br, cr, dr = (rationalize.(BigInt, v; tol=1e-6) for v in (a, b, c, d))
        Ar = Tridiagonal(ar[2:n], br, cr[1:(n-1)])
        @test thomas(ar, br, cr, dr) == Ar \ dr

        # la versione in-place non alloca memoria
        x, cp = similar(d), similar(d)
        thomas!(x, cp, a, b, c, d)
        @test (@allocated thomas!(x, cp, a, b, c, d)) == 0
    end

    @testset "parita' put-call" begin
        # 2. con dividendi
        S = range(1, 300; length=50)
        C = bs(Call(), :V, S, par)
        P = bs(Put(), :V, S, par)
        parita = C - P - (S * exp(-par.q * par.T) .- par.E * exp(-par.r * par.T))
        @test norm(parita, Inf) <= 1e-12
    end

    @testset "greche esatte contro differenze finite: $opz" for opz in
        (Call(), Put(), Binaria())
        # 3. derivate numeriche delle formule chiuse
        S = range(50, 200; length=31)
        h = 1e-3
        V = bs(opz, :V, S, par)
        Vp = bs(opz, :V, S .+ h, par)
        Vm = bs(opz, :V, S .- h, par)
        @test norm(bs(opz, :Delta, S, par) - (Vp - Vm) / (2h), Inf) <= 1e-6
        @test norm(bs(opz, :Gamma, S, par) - (Vp - 2V + Vm) / h^2, Inf) <= 1e-4

        # Theta = dV/dt = -dV/dtau
        Vtp = bs(opz, :V, S, par, par.T + h)
        Vtm = bs(opz, :V, S, par, par.T - h)
        @test norm(bs(opz, :Theta, S, par) + (Vtp - Vtm) / (2h), Inf) <= 1e-6

        # passo piu' piccolo: la Vega ha derivata terza grande in sig
        hs = 1e-4
        Vsp = bs(opz, :V, S, Parametri(par; sig=par.sig + hs))
        Vsm = bs(opz, :V, S, Parametri(par; sig=par.sig - hs))
        @test norm(bs(opz, :Vega, S, par) - (Vsp - Vsm) / (2hs), Inf) <= 1e-5

        # Rho (non c'e' in bs_esatta.m), stesso passo della Vega
        Vrp = bs(opz, :V, S, Parametri(par; r=par.r + hs))
        Vrm = bs(opz, :V, S, Parametri(par; r=par.r - hs))
        @test norm(bs(opz, :Rho, S, par) - (Vrp - Vrm) / (2hs), Inf) <= 1e-5
    end

    @testset "greche esatte contro AD delle formule chiuse: $opz" for opz in
        (Call(), Put(), Binaria())
        # la stessa verifica del test 3 con la differenziazione automatica:
        # niente passo, quindi l'accordo e' all'arrotondamento
        for S in range(50, 200; length=31)
            V(S, par=par, tau=par.T) = bs_esatta(opz, S, par, tau).V
            g = bs_esatta(opz, S, par)
            @test isapprox(derivative(x -> V(x), S), g.Delta; rtol=1e-10, atol=1e-14)
            @test isapprox(derivative(y -> derivative(x -> V(x), y), S), g.Gamma;
                rtol=1e-10, atol=1e-14)
            @test isapprox(-derivative(t -> V(S, par, t), par.T), g.Theta;
                rtol=1e-10, atol=1e-14)
            @test isapprox(derivative(x -> V(S, Parametri(par; sig=x)), par.sig), g.Vega;
                rtol=1e-10, atol=1e-14)
            @test isapprox(derivative(x -> V(S, Parametri(par; r=x)), par.r), g.Rho;
                rtol=1e-10, atol=1e-14)
        end
    end

    @testset "nodo S = 0" begin
        # limiti delle formule per S -> 0+ (la put differisce di circa S)
        for opz in (Call(), Put(), Binaria())
            z = bs_esatta(opz, 0.0, par)
            p = bs_esatta(opz, 1e-14, par)
            @test isapprox(z.V, p.V; atol=1e-12)
            @test isapprox(z.Delta, p.Delta; atol=1e-12)
            @test isapprox(z.Theta, p.Theta; atol=1e-12)
        end
    end

    # 4. con theta = 1 si ritrova risolvifdthomas.m del laboratorio.
    # Valori ottenuti eseguendo il codice del laboratorio (dati.m,
    # Smax = 4E): errore massimo e valore nel nodo S0 (indice i0)
    casi = [
        (101, 101, 4.191808015298371e-02, 1.240072831541306e+01, 26),
        (201, 401, 1.044747759139852e-02, 1.243219891797465e+01, 51),
    ]
    @testset "implicito = laboratorio (NS = $NS, Nt = $Nt)" for (NS, Nt, eLab, uLab, i0) in casi
        Sv, U = risolvi_theta(Call(), par, NS, Nt, 4 * par.E, 1)
        eMax, _ = errore_griglia(Sv, U, bs(Call(), :V, Sv, par), par.S0)
        @test abs(eMax - eLab) <= 1e-12
        @test abs(U[i0] - uLab) <= 1e-12
    end

    @testset "thomas = backslash nel solutore (theta = $th)" for th in (1, 0.5)
        # 5. le due vie di soluzione coincidono
        _, Ut = risolvi_theta(Call(), par, 201, 101, 4 * par.E, th; nRann=2)
        _, Ub = risolvi_theta(Call(), par, 201, 101, 4 * par.E, th; nRann=2,
            risolutore=:backslash)
        @test norm(Ut - Ub, Inf) <= 1e-10
    end

    @testset "CN + Rannacher batte l'implicito" begin
        # 6. con NS = 2001, Nt = 51 l'errore in S0 dell'implicito e' circa
        # 3.4e-2, quello di CN + Rannacher circa 5.9e-4 (vedi exp01): si
        # chiede almeno un fattore 10
        Sv, U1 = risolvi_theta(Call(), par, 2001, 51, 4 * par.E, 1)
        _, U2 = risolvi_theta(Call(), par, 2001, 51, 4 * par.E, 0.5; nRann=2)
        Ues = bs(Call(), :V, Sv, par)
        _, e1 = errore_griglia(Sv, U1, Ues, par.S0)
        _, e2 = errore_griglia(Sv, U2, Ues, par.S0)
        @test e2 <= 1e-3
        @test e2 <= e1 / 10
    end

    @testset "ciclo temporale senza allocazioni" begin
        # la memoria allocata non dipende dal numero di passi temporali:
        # con 10000 passi in piu' restano solo pochi byte fissi (il boxing
        # di Nt, che Julia non tiene in cache se e' grande), cioe' meno di
        # un byte ogni 100 passi
        alloc(Nt) = @allocated risolvi_theta(Call(), par, 201, Nt, 400.0, 0.5; nRann=2)
        alloc(11)  # prima chiamata: compilazione
        @test alloc(10_011) - alloc(11) < 100
    end

    @testset "greche AD dello schema: $opz" for opz in (Call(), Put(), Binaria())
        NS, Nt, Smax = 401, 101, 4 * par.E
        g = greche_ad(opz, par, NS, Nt, Smax, 0.5; nRann=2)
        k = 0.5 * par.E .<= g.Svet .<= 1.5 * par.E

        # la parte reale dei numeri duali e' la soluzione in Float64, bit per bit
        _, U = risolvi_theta(opz, par, NS, Nt, Smax, 0.5; nRann=2)
        @test g.V == U

        # AD contro differenze finite centrate sullo stesso schema
        # (bump-and-revalue): con h = 1e-4 l'accordo e' O(h^2)
        h = 1e-4
        for (greca, campo, segno, tol) in ((:Vega, :sig, 1, 1e-5), (:Rho, :r, 1, 1e-5),
            (:Theta, :T, -1, 1e-6))
            v = getfield(par, campo)
            _, Up = risolvi_theta(opz, Parametri(par; campo => v + h), NS, Nt, Smax, 0.5;
                nRann=2)
            _, Um = risolvi_theta(opz, Parametri(par; campo => v - h), NS, Nt, Smax, 0.5;
                nRann=2)
            fd = segno * (Up - Um) / (2h)
            @test norm(fd[k] - getproperty(g, greca)[k], Inf) <= tol
        end
    end

    @testset "greche AD convergono alle esatte" begin
        # call, CN + Rannacher, errore massimo su [E/2, 3E/2]: con NS = 801,
        # Nt = 201 e' sotto 2e-3 per tutte le greche
        g = greche_ad(Call(), par, 801, 201, 4 * par.E, 0.5; nRann=2)
        k = 0.5 * par.E .<= g.Svet .<= 1.5 * par.E
        for greca in (:V, :Delta, :Gamma, :Theta, :Vega, :Rho)
            esatta = bs(Call(), greca, g.Svet[k], par)
            @test norm(getproperty(g, greca)[k] - esatta, Inf) <= 2e-3
        end
    end
end
