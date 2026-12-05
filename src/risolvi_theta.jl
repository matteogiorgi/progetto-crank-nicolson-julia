"""
    risolvi_theta(opz, par, NS, Nt, Smax, theta;
                  nRann = 0, risolutore = :thomas, binNodo = 1//2)

Black-Scholes con differenze finite in S e theta-schema in tempo.

- `opz`: `Call()`, `Put()` o `Binaria()` (vedi [`bs_esatta`](@ref))
- `par`: parametri (vedi [`Parametri`](@ref))
- `NS`: numero di nodi in S (griglia uniforme su `[0, Smax]`)
- `Nt`: numero di nodi in tau (i passi temporali sono `Nt - 1`)
- `Smax`: estremo destro del dominio troncato
- `theta`: 0 = esplicito, 1 = implicito (laboratorio), 1/2 =
  Crank-Nicolson
- `nRann`: numero di passi iniziali sostituiti, ciascuno, da due mezzi
  passi impliciti (smoothing di Rannacher)
- `risolutore`: `:thomas` (default) o `:backslash`. Con `:thomas` il
  sistema tridiagonale e' risolto da [`thomas!`](@ref), con
  `:backslash` dalla fattorizzazione LU di `LinearAlgebra`, calcolata
  una volta sola. I due danno lo stesso risultato (vedi i test). In
  Octave conveniva il backslash, perche' il ciclo for di thomas.m e'
  interpretato; in Julia il ciclo e' compilato e Thomas e' il piu'
  veloce.
- `binNodo`: valore del payoff della binaria nel nodo `S = E` (in
  MATLAB e' il campo facoltativo `par.binNodo`)

Restituisce `(Svet, U)`: i nodi in S e il prezzo approssimato a
`tau = par.T` (cioe' oggi) nei nodi.

Con `tau = T - t` l'equazione e'

    dU/dtau = L U,  L U = 1/2 sig^2 S^2 U_SS + (r - q) S U_S - r U,

e il theta-schema e'

    (I - theta dt L) U^{k+1} = (I + (1 - theta) dt L) U^k.

Con `theta = 1` si ritrovano esattamente i coefficienti `ax`, `bx`,
`cx` di `risolvifdthomas.m`.

Il ciclo temporale non alloca memoria: le matrici non sono mai
costruite, il prodotto per la matrice di destra e' un ciclo sui nodi e
i vettori di lavoro sono allocati una volta sola. Il tipo numerico
segue quello di `par` e `Smax` (`Float64`, `BigFloat`, numeri duali).
"""
function risolvi_theta(opz::Opzione, par::Parametri, NS::Integer, Nt::Integer, Smax::Real,
    theta::Real; nRann::Integer=0, risolutore::Symbol=:thomas,
    binNodo::Real=1 // 2)
    risolutore in (:thomas, :backslash) ||
        throw(ArgumentError("risolvi_theta: risolutore $risolutore non riconosciuto"))
    T = float(promote_type(typeof(par.E), typeof(Smax), typeof(theta)))
    (; sig, r, q) = par
    g = r - q

    dS = Smax / (NS - 1)
    Svet = [T(i * dS) for i in 0:(NS-1)]
    dt = par.T / (Nt - 1)

    # coefficienti dell'operatore L:
    # (L U)_i = al_i U_{i-1} + be_i U_i + ga_i U_{i+1}
    al = @. sig^2 * Svet^2 / (2 * dS^2) - g * Svet / (2 * dS)
    be = @. -sig^2 * Svet^2 / dS^2 - r
    ga = @. sig^2 * Svet^2 / (2 * dS^2) + g * Svet / (2 * dS)
    # nelle righe di bordo L e' nulla: li' valgono le condizioni di Dirichlet
    for v in (al, be, ga)
        v[1] = v[NS] = 0
    end
    L = (al, be, ga)

    # passo theta (ampiezza dt) e mezzo passo implicito (Rannacher)
    passoTheta = prepara(L, theta, dt, risolutore)
    passoImpl = prepara(L, 1, dt / 2, risolutore)

    U = payoff.(opz, Svet, par.E, T(binNodo))
    avanza!(U, L, passoTheta, passoImpl, opz, Smax, par, Nt, dt, nRann)
    return Svet, U
end

# Ciclo temporale, separato da risolvi_theta come "function barrier": il
# tipo dei passi (con o senza fattorizzazione LU) dipende dal valore di
# `risolutore`, noto solo a runtime; qui dentro invece i tipi sono
# concreti e il ciclo e' compilato senza dispatch dinamico, quindi senza
# allocazioni.
function avanza!(U, L, passoTheta, passoImpl, opz, Smax, par, Nt, dt, nRann)
    # vettori di lavoro: termini noti e spazio per Thomas
    d = similar(U)
    cp = similar(U)
    for k in 1:(Nt-1)
        tau0 = (k - 1) * dt
        if k <= nRann
            esegui!(U, d, cp, L, passoImpl, opz, Smax, tau0 + dt / 2, par)
            esegui!(U, d, cp, L, passoImpl, opz, Smax, tau0 + dt, par)
        else
            esegui!(U, d, cp, L, passoTheta, opz, Smax, tau0 + dt, par)
        end
    end
    return U
end

# Dati di un passo del theta-schema con passo h:
# A = I - th h L (sinistra, diagonali a, b, c come in thomas),
# B = I + w L con w = (1 - th) h (destra, applicata senza costruirla).
# Con il risolutore :backslash, F e' la fattorizzazione LU di A.
function prepara((al, be, ga), th, h, risolutore)
    a = @. -th * h * al
    b = @. 1 - th * h * be
    c = @. -th * h * ga
    w = (1 - th) * h
    F = risolutore === :backslash && !iszero(th) ?
        lu(Tridiagonal(a[2:end], b, c[1:(end-1)])) : nothing
    return (; th, a, b, c, w, F)
end

# un passo del theta-schema, da tauNew - h a tauNew; sovrascrive U
function esegui!(U, d, cp, (al, be, ga), P, opz, Smax, tauNew, par)
    NS = length(U)
    # d = B U, solo nei nodi interni
    @inbounds for i in 2:(NS-1)
        d[i] = U[i] + P.w * (al[i] * U[i-1] + be[i] * U[i] + ga[i] * U[i+1])
    end
    d[1], d[NS] = bordo(opz, Smax, tauNew, par)

    if iszero(P.th)
        copyto!(U, d)  # esplicito: nessun sistema da risolvere
    elseif P.F === nothing
        thomas!(U, cp, P.a, P.b, P.c, d)
    else
        ldiv!(U, P.F, d)
    end
    return U
end

# Payoff a scadenza nel nodo S. La binaria e' discontinua in S = E, che
# e' un nodo: li' si usa binNodo. Con 1/2 (media del payoff sulla cella
# [E - dS/2, E + dS/2]) l'errore in S resta di ordine 2; con 0 o 1
# scende all'ordine 1 (vedi exp03_binaria.m).
payoff(::Call, S, E, _) = max(S - E, zero(S))
payoff(::Put, S, E, _) = max(E - S, zero(S))
function payoff(::Binaria, S, E, binNodo)
    abs(S - E) < 1e-12 * E && return binNodo
    return S > E ? one(S) : zero(S)
end

# condizioni al contorno (v0, vmax) in S = 0 e S = Smax
bordo(::Call, Smax, tau, par) =
    (zero(Smax), Smax * exp(-par.q * tau) - par.E * exp(-par.r * tau))
bordo(::Put, Smax, tau, par) = (par.E * exp(-par.r * tau), zero(Smax))
bordo(::Binaria, Smax, tau, par) = (zero(Smax), exp(-par.r * tau))
