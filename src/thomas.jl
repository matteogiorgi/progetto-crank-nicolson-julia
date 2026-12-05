"""
    thomas(a, b, c, d)

Risolve un sistema lineare tridiagonale con l'algoritmo di Thomas.

- `a`: diagonale inferiore (conta da `a[2]` ad `a[n]`; `a[1]` e' ignorato)
- `b`: diagonale principale
- `c`: diagonale superiore (conta da `c[1]` a `c[n-1]`; `c[n]` e' ignorato)
- `d`: termini noti

Stessa convenzione di `thomas.m` del laboratorio. Costo O(n). Non fa
pivoting: e' sicuro se la matrice e' a dominanza diagonale, come quelle
del theta-schema con theta > 0.

Il tipo del risultato e' quello comune agli ingressi: con `Rational` la
soluzione e' esatta, con `BigFloat` e' in precisione estesa.
"""
function thomas(a, b, c, d)
    T = typeof(one(eltype(d)) / one(eltype(b)))
    x = similar(d, T)
    cp = similar(d, T)
    return thomas!(x, cp, a, b, c, d)
end

"""
    thomas!(x, cp, a, b, c, d)

Come [`thomas`](@ref), ma scrive la soluzione in `x` e usa `cp` come
spazio di lavoro, senza allocare memoria: nel ciclo temporale del
solutore gli stessi vettori servono a ogni passo. Restituisce `x`.

`x` contiene anche i termini modificati dell'eliminazione in avanti
(`dp` in `thomas.m`), che la sostituzione all'indietro sovrascrive;
`x` e `d` possono essere lo stesso vettore.
"""
function thomas!(x, cp, a, b, c, d)
    n = length(d)
    length(a) == length(b) == length(c) == length(x) == length(cp) == n ||
        throw(DimensionMismatch("thomas!: vettori di lunghezze diverse"))
    n == 0 && return x

    # eliminazione in avanti
    @inbounds begin
        cp[1] = c[1] / b[1]
        x[1] = d[1] / b[1]
        for i in 2:n
            den = b[i] - a[i] * cp[i-1]
            cp[i] = c[i] / den
            x[i] = (d[i] - a[i] * x[i-1]) / den
        end

        # sostituzione all'indietro
        for i in (n-1):-1:1
            x[i] -= cp[i] * x[i+1]
        end
    end
    return x
end
