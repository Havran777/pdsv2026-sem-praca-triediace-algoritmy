/**
 * @file intro_sort.hpp
 * @brief Modul implementujúci hybridný algoritmus Introsort (Musserov algoritmus).
 *
 * Architektúra hybridného triedenia (kombinuje predchádzajúce tri moduly):
 *   1. QuickSort (Hoareho delenie) pre rýchle rozdeľovanie veľkých podpolí v L1/L2 cache.
 *   2. HeapSort sa aktivuje pri vyčerpaní limitu hĺbky rekurzie 2 * floor(log2(n)),
 *      čím garantuje asymptotickú hornú hranicu O(n log n) aj v patologických vstupoch.
 *   3. InsertionSort sa vykoná v jedinom finálnom prechode nad celým poľom na dočistenie
 *      malých lokálnych podpolí s dĺžkou <= 16 prvkov.
 */

#pragma once

#include "heap_sort.hpp"
#include "insertion_sort.hpp"
#include "quick_sort.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace triedenie_alg {

/**
 * @brief Introspektívne rozdeľovanie poľa s poistkou proti prekročeniu hĺbky rekurzie.
 */
template <bool CountOps>
void introsort_jadro(int32_t* pole, ptrdiff_t lavy, ptrdiff_t pravy, int limit_hlbky, StatistikaOperacii& ops) {
    constexpr ptrdiff_t PRAH_INSERTION_SORT = 16;

    while (pravy - lavy > PRAH_INSERTION_SORT) {
        // Pri vyčerpaní rozpočtu hĺbky rekurzie prepneme dané podpole na HeapSort
        if (limit_hlbky == 0) {
            heap_sort_rozsah<CountOps>(pole, lavy, pravy, ops);
            return;
        }
        --limit_hlbky;

        ptrdiff_t hranica = hoare_rozdelenie<CountOps>(pole, lavy, pravy, ops);
        if (hranica - lavy < pravy - (hranica + 1)) {
            introsort_jadro<CountOps>(pole, lavy, hranica, limit_hlbky, ops);
            lavy = hranica + 1;
        } else {
            introsort_jadro<CountOps>(pole, hranica + 1, pravy, limit_hlbky, ops);
            pravy = hranica;
        }
    }
}

/**
 * @brief Hlavná vstupná funkcia hybridného algoritmu Introsort pre celý vektor.
 */
template <bool CountOps>
void intro_sort(std::vector<int32_t>& pole, StatistikaOperacii& ops) {
    size_t n = pole.size();
    if (n <= 1) return;

    int max_hlbka = 2 * static_cast<int>(std::log2(static_cast<double>(n)));
    introsort_jadro<CountOps>(pole.data(), 0, static_cast<ptrdiff_t>(n) - 1, max_hlbka, ops);

    // Finálny lineárny prechod InsertionSortom usporiada neusporiadané úseky dĺžky <= 16
    insertion_sort_rozsah<CountOps>(pole.data(), 0, static_cast<ptrdiff_t>(n) - 1, ops);
}

} // namespace triedenie_alg
