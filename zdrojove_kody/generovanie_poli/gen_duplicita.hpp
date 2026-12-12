/**
 * @file gen_duplicita.hpp
 * @brief Modul na generovanie vstupných polí s exaktnou úrovňou duplicity D (Séria B).
 *
 * Matematický model:
 *   Nech U označuje počet unikátnych kľúčov v poli dĺžky n (n >= 2).
 *   Normalizovaná miera duplicity je definovaná vzťahom:
 *       D = (n - U) / (n - 1)   =>   U = round(n - D * (n - 1)).
 *
 * Príklady hraničných a vnútorných stavov:
 *   - D = 0,00 -> U = n (všetky prvky sú navzájom rôzne)
 *   - D = 0,50 -> U ~ n / 2 (každý kľúč sa v priemere opakuje dvakrát)
 *   - D = 1,00 -> U = 1 (všetky prvky v poli majú rovnakú hodnotu; každá z K = 10
 *                 inštancií v testovacej sade dostane náhodne zvolenú konštantu z <0; n - 1>)
 *
 * Ortogonálna izolácia:
 *   Po cyklickom rovnomernom naplnení kľúčmi {0, 1, ..., U - 1} sa pole premieša
 *   nestranným Fisher-Yatesovým algoritmom (`std::shuffle`), čím sa dosiahne
 *   kontrolná miera usporiadanosti M_inv ~ 0,50 (priemerný náhodný prípad).
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

namespace gen_dup {

/**
 * @brief Overovacia funkcia na výpočet presného počtu unikátnych hodnôt U v čase O(n).
 *        Zároveň kontroluje, že všetky prvky ležia v očakávanom rozsahu <0; n - 1>.
 */
inline size_t spocitaj_unikatne(const std::vector<int32_t>& pole) {
    const size_t n = pole.size();
    if (n == 0) return 0;

    std::vector<uint8_t> vyskyt(n, 0);
    size_t unikatne = 0;

    for (int32_t x : pole) {
        if (x < 0 || static_cast<size_t>(x) >= n) {
            return 0; // Neplatný rozsah kľúča
        }
        if (vyskyt[static_cast<size_t>(x)] == 0) {
            vyskyt[static_cast<size_t>(x)] = 1;
            ++unikatne;
        }
    }
    return unikatne;
}

/**
 * @brief Vygeneruje jedno pole dĺžky `n` s exaktnou úrovňou duplicity `duplicita` in <0; 1>.
 *        Výsledné prvky ležia v rozsahu <0; n - 1>.
 */
inline std::vector<int32_t> generuj_pole(size_t n, double duplicita, std::mt19937_64& rng) {
    std::vector<int32_t> pole(n);
    if (n == 0) return pole;
    if (n == 1) {
        pole[0] = 0;
        return pole;
    }

    // Okraj D = 1.00: všetky prvky rovnaké (U = 1), každá inštancia v sade má vlastnú konštantu
    if (duplicita >= 1.0 - 1e-9) {
        std::uniform_int_distribution<int32_t> dist(0, static_cast<int32_t>(n - 1));
        int32_t hodnota = dist(rng);
        std::fill(pole.begin(), pole.end(), hodnota);
        return pole;
    }

    // Výpočet presného počtu unikátnych kľúčov U z metriky D
    int64_t u_vypocet = std::llround(
        static_cast<double>(n) - duplicita * static_cast<double>(n - 1)
    );
    size_t unikatne_U = static_cast<size_t>(
        std::clamp<int64_t>(u_vypocet, 1, static_cast<int64_t>(n))
    );

    // Rovnomerné cyklické naplnenie poľa U unikátnymi hodnotami {0, 1, ..., U - 1}
    for (size_t i = 0; i < n; ++i) {
        pole[i] = static_cast<int32_t>(i % unikatne_U);
    }

    // Fisher-Yatesovo premiešanie odstráni cyklický vzor a nastaví M_inv ~ 0.50
    std::shuffle(pole.begin(), pole.end(), rng);
    return pole;
}

} // namespace gen_dup