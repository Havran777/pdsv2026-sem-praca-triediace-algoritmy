/**
 * @file insertion_sort.hpp
 * @brief Modul implementujúci algoritmus InsertionSort (triedenie priamym vkladaním).
 *
 * Charakteristika algoritmu:
 *   - Najlepší prípad (vzostupne usporiadané pole, M_inv = 1): Theta(n) porovnaní a presunov
 *   - Priemerný a najhorší prípad: Theta(n^2) porovnaní a presunov
 *   - Priestorová zložitosť: Theta(1) (triedenie na mieste / in-place)
 *   - Prístup do pamäte: prísne sekvenčný (vynikajúca priestorová lokalita v L1 cache)
 *
 * Poznamenávame, že šablónový parameter `CountOps` umožňuje pri preklade s hodnotou
 * `false` úplne odstrániť inkrementáciu počítadiel operácií zo strojového kódu,
 * čím sa zabráni skresleniu časových meraní.
 */

#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace triedenie_alg {

/**
 * @brief Štruktúra na uchovanie počtu elementárnych operácií vykonaných algoritmom.
 */
struct StatistikaOperacii {
    uint64_t porovnania = 0; ///< Počet porovnaní dvoch kľúčov C(n)
    uint64_t presuny    = 0; ///< Počet zápisov a presunov prvkov v poli M(n)
};

/**
 * @brief Porovnanie dvoch kľúčov (a < b) s voliteľným započítaním operácie.
 */
template <bool CountOps>
inline bool je_mensie(int32_t a, int32_t b, StatistikaOperacii& ops) {
    if constexpr (CountOps) {
        ++ops.porovnania;
    }
    return a < b;
}

/**
 * @brief Výmena dvoch prvkov v poli (ekvivalent 3 presunov do pamäte).
 */
template <bool CountOps>
inline void vymen_prvky(int32_t& a, int32_t& b, StatistikaOperacii& ops) {
    int32_t docasny = a;
    a = b;
    b = docasny;
    if constexpr (CountOps) {
        ops.presuny += 3;
    }
}

/**
 * @brief Usporiada uzavretý podinterval pole[lavy .. pravy] priamym vkladaním.
 *        Túto funkciu opätovne využíva aj hybridný algoritmus Introsort.
 */
template <bool CountOps>
void insertion_sort_rozsah(int32_t* pole, ptrdiff_t lavy, ptrdiff_t pravy, StatistikaOperacii& ops) {
    for (ptrdiff_t i = lavy + 1; i <= pravy; ++i) {
        int32_t kluc = pole[i];
        if constexpr (CountOps) {
            ++ops.presuny; // Načítanie vkladaného prvku do dočasnej premennej
        }

        ptrdiff_t j = i;
        // Posúvanie väčších prvkov o jednu pozíciu doprava, kým sa nenájde správne miesto
        while (j > lavy && je_mensie<CountOps>(kluc, pole[j - 1], ops)) {
            pole[j] = pole[j - 1];
            if constexpr (CountOps) {
                ++ops.presuny;
            }
            --j;
        }
        pole[j] = kluc;
        if constexpr (CountOps) {
            ++ops.presuny; // Uloženie kľúča na finálnu pozíciu
        }
    }
}

/**
 * @brief Hlavná vstupná funkcia algoritmu InsertionSort pre celý vektor.
 */
template <bool CountOps>
void insertion_sort(std::vector<int32_t>& pole, StatistikaOperacii& ops) {
    if (pole.size() <= 1) return;
    insertion_sort_rozsah<CountOps>(pole.data(), 0, static_cast<ptrdiff_t>(pole.size()) - 1, ops);
}

} // namespace triedenie_alg
