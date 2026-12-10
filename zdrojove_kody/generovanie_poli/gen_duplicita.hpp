#pragma once
#include <vector>
#include <random>
#include <cstdint>
#include <cmath>
#include <algorithm>

namespace gen_dup {

// Pomocna funkcia na verifikaciu exaktneho poctu unikatnych prvkov U v case O(n log n)
inline int spocitaj_unikatne(std::vector<int32_t> kopia) {
    if (kopia.empty()) return 0;
    std::sort(kopia.begin(), kopia.end());
    auto it = std::unique(kopia.begin(), kopia.end());
    return static_cast<int>(std::distance(kopia.begin(), it));
}

// Vygeneruje 1 pole velkosti n s EXAKTNOU rovnomernou duplicitou D a M_inv ~ 0.50
inline std::vector<int32_t> generuj_jedno_pole(int n, double d, std::mt19937& rng) {
    std::vector<int32_t> pole(n);

    // Okraj D = 1.0: U = 1 unikatny prvok, no kazda instancia v davke dostane inu nahodnu hodnotu
    if (d >= 1.0 - 1e-9) {
        std::uniform_int_distribution<int32_t> dist(1, n);
        int32_t hodnota = dist(rng);
        std::fill(pole.begin(), pole.end(), hodnota);
        return pole;
    }

    int unikatne = std::max(1, static_cast<int>(std::floor(n * (1.0 - d))));
    for (int i = 0; i < n; ++i) {
        pole[i] = (i % unikatne) + 1;
    }

    // Nestranny Fisher-Yates shuffle zabezpeci ocakavanu mieru usporiadanosti M_inv ~ 0.50
    std::shuffle(pole.begin(), pole.end(), rng);
    return pole;
}

// Vygeneruje davku K poli pre dane n a D
inline std::vector<std::vector<int32_t>> generuj_davku(int pocet_poli, int n, double d, std::mt19937& rng) {
    std::vector<std::vector<int32_t>> davka;
    davka.reserve(pocet_poli);
    for (int k = 0; k < pocet_poli; ++k) {
        davka.push_back(generuj_jedno_pole(n, d, rng));
    }
    return davka;
}

} // namespace gen_dup