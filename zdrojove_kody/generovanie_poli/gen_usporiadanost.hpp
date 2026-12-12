/**
 * @file gen_usporiadanost.hpp
 * @brief Modul na generovanie vstupných polí s exaktnou mierou usporiadanosti M_inv (Séria A).
 *
 * Matematický model:
 *   Nech I označuje počet inverzií v poli dĺžky n, t. j. počet dvojíc indexov (i, j),
 *   pre ktoré platí i < j a zároveň pole[i] > pole[j].
 *   Maximálny počet inverzií je I_max = n * (n - 1) / 2 (pri zostupne zoradenom poli).
 *   Normalizovaná miera usporiadanosti je definovaná vzťahom:
 *       M_inv = 1 - I / I_max   =>   I = round((1 - M_inv) * I_max).
 *
 * Algoritmus generovania (O(n log n)):
 *   1. Cieľový počet inverzií I sa náhodne rozloží do Lehmerovho inverzného vektora
 *      L[0 .. n-1], kde L[i] in <0; n - 1 - i> určuje, koľko menších prvkov sa
 *      bude nachádzať napravo od pozície i.
 *   2. Pomocou Fenwickovho stromu (Binary Indexed Tree) sa v čase O(n log n)
 *      rekonštruuje výsledná permutácia množiny {0, 1, ..., n - 1}.
 *   3. Každé vygenerované pole v testovacej sade (K = 10) má na jednotku presný
 *      počet inverzií I a nulovú duplicitu (D = 0,00), no odlišnú vnútornú štruktúru.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <random>
#include <vector>

namespace gen_usp {

/**
 * @brief Fenwickov strom (Binary Indexed Tree) pre operácie nad množinou dostupných kľúčov
 *        v čase O(log n) — výber k-teho voľného prvku a výpočet počtu inverzií.
 */
class FenwickovStrom {
private:
    int n_;
    std::vector<int> strom_;

public:
    /// Inicializuje strom v čase O(n), kde každý z n prvkov je na začiatku dostupný (hodnota 1).
    explicit FenwickovStrom(int n) : n_(n), strom_(n + 1, 0) {
        for (int i = 1; i <= n_; ++i) {
            strom_[i] += 1;
            int rodic = i + (i & -i);
            if (rodic <= n_) {
                strom_[rodic] += strom_[i];
            }
        }
    }

    /// Odstráni prvok na 0-indexovanej pozícii `idx_0` z množiny voľných prvkov v čase O(log n).
    void odstran_prvok(int idx_0) {
        for (int idx = idx_0 + 1; idx <= n_; idx += (idx & -idx)) {
            strom_[idx] -= 1;
        }
    }

    /// Nájde 0-indexovaný k-ty dostupný prvok (binárne vyhľadávanie nad prefixovými súčtami).
    int najdi_kty_volny(int k) const {
        int idx = 0;
        int ciel = k + 1;
        int krok = 1;
        while ((krok << 1) <= n_) {
            krok <<= 1;
        }

        for (; krok > 0; krok >>= 1) {
            int dalsi = idx + krok;
            if (dalsi <= n_ && strom_[dalsi] < ciel) {
                ciel -= strom_[dalsi];
                idx = dalsi;
            }
        }
        return idx;
    }
};

/**
 * @brief Overovacia funkcia na výpočet presného počtu inverzií v poli v čase O(n log n).
 *        Predpokladá kľúče v rozsahu <0; n - 1>.
 */
inline uint64_t spocitaj_inverzie(const std::vector<int32_t>& pole) {
    const int n = static_cast<int>(pole.size());
    if (n <= 1) return 0;

    std::vector<uint32_t> bit(n + 1, 0);
    uint64_t inverzie = 0;

    for (int i = n - 1; i >= 0; --i) {
        int hodnota = static_cast<int>(pole[i]);
        for (int idx = hodnota; idx > 0; idx -= (idx & -idx)) {
            inverzie += static_cast<uint64_t>(bit[idx]);
        }
        for (int idx = hodnota + 1; idx <= n; idx += (idx & -idx)) {
            bit[idx] += 1;
        }
    }
    return inverzie;
}

/**
 * @brief Vygeneruje jedno pole dĺžky `n` s exaktnou mierou usporiadanosti `m_inv` in <0; 1>.
 *        Výsledné prvky sú permutáciou čísel {0, 1, ..., n - 1}.
 */
inline std::vector<int32_t> generuj_pole(size_t n, double m_inv, std::mt19937_64& rng) {
    std::vector<int32_t> pole(n);
    if (n == 0) return pole;
    if (n == 1) {
        pole[0] = 0;
        return pole;
    }

    // Deterministické okraje: M_inv = 1.00 (vzostupné) a M_inv = 0.00 (zostupné)
    if (m_inv >= 1.0 - 1e-9) {
        std::iota(pole.begin(), pole.end(), 0);
        return pole;
    }
    if (m_inv <= 1e-9) {
        for (size_t i = 0; i < n; ++i) {
            pole[i] = static_cast<int32_t>(n - 1 - i);
        }
        return pole;
    }

    const uint64_t max_inverzii = (static_cast<uint64_t>(n) * (n - 1)) / 2;
    uint64_t cielove_inverzie = static_cast<uint64_t>(
        std::llround((1.0 - m_inv) * static_cast<double>(max_inverzii))
    );
    if (cielove_inverzie > max_inverzii) {
        cielove_inverzie = max_inverzii;
    }

    // Krok 1: Zostavenie náhodného Lehmerovho kódu L[0 .. n-1] so súčtom rovným `cielove_inverzie`
    std::vector<int> lehmer(n, 0);
    uint64_t zostava_inverzii = cielove_inverzie;

    for (size_t i = 0; i < n; ++i) {
        uint64_t zvysne_prvky = n - 1 - i;
        uint64_t max_inverzii_zvysku = (zvysne_prvky * (zvysne_prvky - 1)) / 2;

        // Spodná hranica zaručí, že zvyšné pozície dokážu doplniť potrebný počet inverzií
        uint64_t min_L = (zostava_inverzii > max_inverzii_zvysku)
                             ? (zostava_inverzii - max_inverzii_zvysku)
                             : 0;
        uint64_t max_L = std::min(zvysne_prvky, zostava_inverzii);

        std::uniform_int_distribution<uint64_t> dist(min_L, max_L);
        uint64_t zvolene_L = dist(rng);

        lehmer[i] = static_cast<int>(zvolene_L);
        zostava_inverzii -= zvolene_L;
    }

    // Krok 2: Rekonštrukcia permutácie z Lehmerovho kódu v čase O(n log n)
    FenwickovStrom fw(static_cast<int>(n));
    for (size_t i = 0; i < n; ++i) {
        int hodnota = fw.najdi_kty_volny(lehmer[i]);
        pole[i] = static_cast<int32_t>(hodnota);
        fw.odstran_prvok(hodnota);
    }

    return pole;
}

} // namespace gen_usp