"""
    stampa_tabella(titolo, nomeN, Nv, err, nomi; io=stdout)

Tabella di errori e rapporti tra errori successivi.

- `titolo`: titolo della tabella
- `nomeN`: intestazione della prima colonna (es. `"Nt"`)
- `Nv`: valori della prima colonna, uno per riga
- `err`: matrice degli errori, una riga per valore di `Nv` e una
  colonna per schema
- `nomi`: nome di ogni schema

Il rapporto `err[j-1] / err[j]` stima l'ordine: ~2 per l'ordine 1 e ~4
per l'ordine 2 quando il passo si dimezza.
"""
function stampa_tabella(titolo, nomeN, Nv, err, nomi; io::IO=stdout)
    @printf(io, "\n%s\n", titolo)
    @printf(io, "%6s", nomeN)
    for nome in nomi
        @printf(io, " | %-24s", nome)
    end
    @printf(io, "\n%6s", "")
    for _ in nomi
        @printf(io, " | %11s %12s", "errore", "rapporto")
    end
    println(io)
    for j in eachindex(Nv)
        @printf(io, "%6d", Nv[j])
        for s in eachindex(nomi)
            if j == firstindex(Nv)
                @printf(io, " | %11.3e %12s", err[j, s], "")
            else
                @printf(io, " | %11.3e %12.2f", err[j, s], err[j-1, s] / err[j, s])
            end
        end
        println(io)
    end
end
