/**
 * @file heap_sort.hpp
 * @brief Modul implementujúci algoritmus HeapSort (triedenie haldou).
 *
 * Charakteristika algoritmu:
 *   - Časová zložitosť: Theta(n log n) vo všetkých prípadoch (najlepší, priemerný aj najhorší)
 *   - Priestorová zložitosť: Theta(1) (triedenie na mieste / in-place)
 *   - Stabilita: nestabilný
 *   - Prístup do pamäte: skokový (prístup k potomkom 2i+1 a 2i+2 narúša priestorovú
 *     lokalitu a spôsobuje vyšší počet výpadkov vyrovnávacej pamäte L2/L3 cache)
 */

#pragma once

#include "insertion_sort.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace triedenie_alg {

/**
 * @brief Obnoví vlastnosť maximovej binárnej haldy smerom nadol od uzla `koren` (sift-down).
 *
 * @param pole          Ukazovateľ na začiatok poľa reprezentujúceho haldu.
 * @param velkost_haldy Aktuálny počet prvkov v halde.
 * @param koren         Index uzla, v ktorom môže byť porušená vlastnosť haldy.
 * @param ops           Štruktúra na zaznamenávanie porovnaní a presunov.
 */
template <bool CountOps>
void oprava_haldy_nadol(int32_t* pole, size_t velkost_haldy, size_t koren, StatistikaOperacii& ops) {
    while (true) {
        size_t najvacsi  = koren;
        size_t lavy_syn  = 2 * koren + 1;
        size_t pravy_syn = 2 * koren + 2;

        // Nájdenie najväčšieho prvku spomedzi rodiča a jeho dvoch potomkov
        if (lavy_syn < velkost_haldy && je_mensie<CountOps>(pole[najvacsi], pole[lavy_syn], ops)) {
            najvacsi = lavy_syn;
        }
        if (pravy_syn < velkost_haldy && je_mensie<CountOps>(pole[najvacsi], pole[pravy_syn], ops)) {
            najvacsi = pravy_syn;
        }

        // Ak je rodič väčší alebo rovný obom potomkom, vlastnosť haldy je obnovená
        if (najvacsi == koren) {
            break;
        }

        vymen_prvky<CountOps>(pole[koren], pole[najvacsi], ops);
        koren = najvacsi;
    }
}

/**
 * @brief Usporiada uzavretý podinterval pole[lavy .. pravy] pomocou maximovej haldy.
 *        Túto funkciu využíva aj Introsort ako poistku pri prekročení hĺbky rekurzie.
 */
template <bool CountOps>
void heap_sort_rozsah(int32_t* pole, ptrdiff_t lavy, ptrdiff_t pravy, StatistikaOperacii& ops) {
    size_t n = static_cast<size_t>(pravy - lavy + 1);
    if (n <= 1) return;

    int32_t* zaklad = pole + lavy;

    // 1. Fáza: Floydova výstavba maximovej haldy zdola nahor v lineárnom čase O(n)
    for (ptrdiff_t i = static_cast<ptrdiff_t>(n / 2) - 1; i >= 0; --i) {
        oprava_haldy_nadol<CountOps>(zaklad, n, static_cast<size_t>(i), ops);
    }

    // 2. Fáza: Postupné presúvanie maxima z koreňa haldy na koniec neutriedenej časti
    for (size_t koniec = n - 1; koniec > 0; --koniec) {
        vymen_prvky<CountOps>(zaklad[0], zaklad[koniec], ops);
        oprava_haldy_nadol<CountOps>(zaklad, koniec, 0, ops);
    }
}

/**
 * @brief Hlavná vstupná funkcia algoritmu HeapSort pre celý vektor.
 */
template <bool CountOps>
void heap_sort(std::vector<int32_t>& pole, StatistikaOperacii& ops) {
    if (pole.size() <= 1) return;
    heap_sort_rozsah<CountOps>(pole.data(), 0, static_cast<ptrdiff_t>(pole.size()) - 1, ops);
}

} // namespace triedenie_alg
