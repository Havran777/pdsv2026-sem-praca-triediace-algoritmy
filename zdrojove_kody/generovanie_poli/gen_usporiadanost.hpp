#pragma once
#include <vector>
#include <random>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <numeric>

namespace gen_usp {

// Fenwickov strom (Binary Indexed Tree) inicializovany na 1 pre O(log n) vyber k-teho volneho prvku
class FenwickTree {
    int n;
    std::vector<int> bit;
public:
    explicit FenwickTree(int n) : n(n), bit(n + 1, 0) {
        for (int i = 1; i <= n; ++i) {
            bit[i] += 1;
            int j = i + (i & -i);
            if (j <= n) bit[j] += bit[i];
        }
    }

    void add(int idx, int delta) {
        for (++idx; idx <= n; idx += idx & -idx) {
            bit[idx] += delta;
        }
    }

    // Najde 0-based index k-teho dostupneho prvku (k je 0-based)
    int find_kth(int k) const {
        int idx = 0;
        int target = k + 1;
        int step = 1;
        while ((step << 1) <= n) step <<= 1;

        for (; step > 0; step >>= 1) {
            if (idx + step <= n && bit[idx + step] < target) {
                target -= bit[idx + step];
                idx += step;
            }
        }
        return idx;
    }
};

// Pomocna funkcia na verifikaciu exaktneho poctu inverzii v case O(n log n)
inline uint64_t spocitaj_inverzie(const std::vector<int32_t>& pole) {
    int n = static_cast<int>(pole.size());
    std::vector<int> bit(n + 1, 0);
    uint64_t inv = 0;

    for (int i = n - 1; i >= 0; --i) {
        // Spocita prvky mensie nez pole[i], ktore uz boli spracovane napravo
        for (int idx = pole[i] - 1; idx > 0; idx -= idx & -idx) {
            inv += static_cast<uint64_t>(bit[idx]);
        }
        // Zaznamena vyskyt prvku pole[i] (hodnoty su v rozsahu 1..n)
        for (int idx = pole[i]; idx <= n; idx += idx & -idx) {
            bit[idx] += 1;
        }
    }
    return inv;
}

// Vygeneruje 1 pole velkosti n s EXAKTNYM poctom inverzii podla M_inv a D = 0
inline std::vector<int32_t> generuj_jedno_pole(int n, double m_inv, std::mt19937& rng) {
    std::vector<int32_t> pole(n);

    // Deterministicke okraje: existuje prave 1 permutacia mnoziny {1, ..., n}
    if (m_inv >= 1.0 - 1e-9) {
        std::iota(pole.begin(), pole.end(), 1);
        return pole;
    }
    if (m_inv <= 1e-9) {
        for (int i = 0; i < n; ++i) pole[i] = n - i;
        return pole;
    }

    uint64_t max_inv = static_cast<uint64_t>(n) * static_cast<uint64_t>(n - 1) / 2;
    uint64_t target_inv = static_cast<uint64_t>(std::llround((1.0 - m_inv) * static_cast<double>(max_inv)));

    // Lehmerov inverzny vektor: inv_vec[i] v rozsahu <0, n - 1 - i>
    std::vector<int> inv_vec(n, 0);
    std::vector<int> poradie(n - 1);
    std::iota(poradie.begin(), poradie.end(), 0);
    std::shuffle(poradie.begin(), poradie.end(), rng);

    // 1. Nahodna distribucia rozpoctu inverzii medzi nahodne pozicie
    for (int idx : poradie) {
        if (target_inv == 0) break;
        uint64_t max_kapacita = static_cast<uint64_t>(n - 1 - idx);
        uint64_t horna_hranica = std::min(target_inv, max_kapacita);

        std::uniform_int_distribution<uint64_t> dist(0, horna_hranica);
        uint64_t pridaj = dist(rng);
        inv_vec[idx] = static_cast<int>(pridaj);
        target_inv -= pridaj;
    }

    // 2. Doplnenie zvysneho rozpoctu tak, aby bol vysledny sucet EXAKTNY
    if (target_inv > 0) {
        std::shuffle(poradie.begin(), poradie.end(), rng);
        for (int idx : poradie) {
            if (target_inv == 0) break;
            uint64_t volne = static_cast<uint64_t>(n - 1 - idx - inv_vec[idx]);
            uint64_t pridaj = std::min(target_inv, volne);
            inv_vec[idx] += static_cast<int>(pridaj);
            target_inv -= pridaj;
        }
    }

    // 3. Rekonstrukcia permutacie z Lehmerovho kodu v case O(n log n)
    FenwickTree ft(n);
    for (int i = 0; i < n; ++i) {
        int pos = ft.find_kth(inv_vec[i]);
        pole[i] = pos + 1;
        ft.add(pos, -1);
    }

    return pole;
}

// Vygeneruje davku K poli pre dane n a M_inv
inline std::vector<std::vector<int32_t>> generuj_davku(int pocet_poli, int n, double m_inv, std::mt19937& rng) {
    std::vector<std::vector<int32_t>> davka;
    davka.reserve(pocet_poli);
    for (int k = 0; k < pocet_poli; ++k) {
        davka.push_back(generuj_jedno_pole(n, m_inv, rng));
    }
    return davka;
}

} // namespace gen_usp