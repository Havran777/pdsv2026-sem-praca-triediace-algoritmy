/**
 * @file quick_sort.hpp
 * @brief Modul implementujúci algoritmus QuickSort (Hoareho schéma delenia + medián z troch).
 *
 * Charakteristika algoritmu:
 *   - Priemerná časová zložitosť: Theta(n log n) s nízkou multiplikatívnou konštantou
 *   - Najhorší prípad: O(n^2) (potlačený výberom pivota ako mediánu z troch prvkov)
 *   - Priestorová zložitosť: O(log n) na zásobníku vďaka eliminácii chvostovej rekurzie
 *   - Správanie pri duplicite kľúčov: Hoareho obojstranné delenie zastavuje oba ukazovatele
 *     aj pri rovnosti s pivotom, čím rozdeľuje zhodné prvky rovnomerne na obe polovice.
 */

#pragma once

#include "insertion_sort.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace triedenie_alg {

/**
 * @brief Zvolí hodnotu pivota ako medián z prvého, stredného a posledného prvku intervalu.
 *        Zabraňuje kvadratickej degradácii na už usporiadaných vstupoch (M_inv -> 1 alebo 0).
 */
template <bool CountOps>
int32_t vyber_pivot_median_z_troch(int32_t* pole, ptrdiff_t lavy, ptrdiff_t pravy, StatistikaOperacii& ops) {
    ptrdiff_t stred = lavy + (pravy - lavy) / 2;

    if (je_mensie<CountOps>(pole[stred], pole[lavy], ops)) {
        vymen_prvky<CountOps>(pole[lavy], pole[stred], ops);
    }
    if (je_mensie<CountOps>(pole[pravy], pole[lavy], ops)) {
        vymen_prvky<CountOps>(pole[lavy], pole[pravy], ops);
    }
    if (je_mensie<CountOps>(pole[pravy], pole[stred], ops)) {
        vymen_prvky<CountOps>(pole[stred], pole[pravy], ops);
    }
    return pole[stred];
}

/**
 * @brief Rozdelí uzavretý interval pole[lavy .. pravy] podľa Hoareho schémy delenia.
 * @return Index `j` oddeľujúci ľavú časť [lavy .. j] a pravú časť [j + 1 .. pravy].
 */
template <bool CountOps>
ptrdiff_t hoare_rozdelenie(int32_t* pole, ptrdiff_t lavy, ptrdiff_t pravy, StatistikaOperacii& ops) {
    int32_t pivot = vyber_pivot_median_z_troch<CountOps>(pole, lavy, pravy, ops);
    ptrdiff_t i = lavy - 1;
    ptrdiff_t j = pravy + 1;

    while (true) {
        // Posun ľavého indexu doprava, kým sú prvky ostro menšie ako pivot
        do {
            ++i;
        } while (je_mensie<CountOps>(pole[i], pivot, ops));

        // Posun pravého indexu doľava, kým sú prvky ostro väčšie ako pivot
        do {
            --j;
        } while (je_mensie<CountOps>(pivot, pole[j], ops));

        if (i >= j) {
            return j;
        }
        vymen_prvky<CountOps>(pole[i], pole[j], ops);
    }
}

/**
 * @brief Rekurzívne jadro QuickSortu s uprednostnením menšieho podpoľa.
 *        Garantuje logaritmickú hĺbku zásobníka O(log n) v každom vstupe.
 */
template <bool CountOps>
void quick_sort_rekurzivne(int32_t* pole, ptrdiff_t lavy, ptrdiff_t pravy, StatistikaOperacii& ops) {
    while (lavy < pravy) {
        ptrdiff_t hranica = hoare_rozdelenie<CountOps>(pole, lavy, pravy, ops);

        // Rekurzívne spracujeme menšie podpole a väčšie podpole vyriešime iteratívne
        if (hranica - lavy < pravy - (hranica + 1)) {
            quick_sort_rekurzivne<CountOps>(pole, lavy, hranica, ops);
            lavy = hranica + 1;
        } else {
            quick_sort_rekurzivne<CountOps>(pole, hranica + 1, pravy, ops);
            pravy = hranica;
        }
    }
}

/**
 * @brief Hlavná vstupná funkcia algoritmu QuickSort pre celý vektor.
 */
template <bool CountOps>
void quick_sort(std::vector<int32_t>& pole, StatistikaOperacii& ops) {
    if (pole.size() <= 1) return;
    quick_sort_rekurzivne<CountOps>(pole.data(), 0, static_cast<ptrdiff_t>(pole.size()) - 1, ops);
}

} // namespace triedenie_alg
