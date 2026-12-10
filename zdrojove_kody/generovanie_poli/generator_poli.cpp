#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <sstream>
#include <iomanip>
#include <filesystem>
#include <algorithm>
#include <random>
#include <cstdint>
#include <cassert>

#include "gen_usporiadanost.hpp"
#include "gen_duplicita.hpp"

namespace fs = std::filesystem;

std::string formatuj_param(double val) {
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(2) << val;
    std::string s = oss.str();
    std::replace(s.begin(), s.end(), '.', '_');
    return s;
}

void uloz_davku(
    const std::string& priecinok_kategorie, // "usporiadanost" alebo "duplicita"
    const std::string& prefix_suboru,       // "usp" alebo "dup"
    double param,
    int n,
    const std::vector<std::vector<int32_t>>& davka
) {
    std::string nazov = prefix_suboru + "_p" + formatuj_param(param) + "_n" + std::to_string(n);
    std::string zaklad_cesty = "vystupy/polia/" + priecinok_kategorie;

    // 1. BINARNY EXPORT (.bin)
    {
        std::string cesta_bin = zaklad_cesty + "/bin/" + nazov + ".bin";
        std::ofstream out(cesta_bin, std::ios::binary);
        int32_t pocet_poli = static_cast<int32_t>(davka.size());
        int32_t velkost_n = static_cast<int32_t>(n);

        out.write(reinterpret_cast<const char*>(&pocet_poli), sizeof(pocet_poli));
        out.write(reinterpret_cast<const char*>(&velkost_n), sizeof(velkost_n));

        const std::streamsize bajty_pola =
            static_cast<std::streamsize>(n) * static_cast<std::streamsize>(sizeof(int32_t));
        for (const auto& pole : davka) {
            out.write(reinterpret_cast<const char*>(pole.data()), bajty_pola);
        }
    }

    // 2. TEXTOVY EXPORT (.txt)
    {
        std::string cesta_txt = zaklad_cesty + "/text/" + nazov + ".txt";
        std::ofstream out(cesta_txt);
        out << davka.size() << " " << n << "\n";
        for (const auto& pole : davka) {
            for (int i = 0; i < n; ++i) {
                out << pole[i] << (i + 1 < n ? ' ' : '\n');
            }
        }
    }
}

int main() {
    fs::create_directories("vystupy/polia/usporiadanost/bin");
    fs::create_directories("vystupy/polia/usporiadanost/text");
    fs::create_directories("vystupy/polia/duplicita/bin");
    fs::create_directories("vystupy/polia/duplicita/text");
    fs::create_directories("vystupy/vypisy_z_konzoly");

    // Hardverovy seed z OS + vypis do konzoly pre reprodukovatelnost
    std::random_device rd;
    uint32_t seed = rd();
    std::mt19937 rng(seed);
    std::cout << "Inicializovany std::mt19937 so seedom: " << seed << "\n\n";

    const int POCET_POLI_V_DAVKE = 10;
    const std::vector<int> velkosti = {100, 500, 1000, 5000, 10000, 50000, 100000, 500000};
    const std::vector<double> urovne_usp = {0.00, 0.10, 0.25, 0.50, 0.75, 0.90, 1.00};
    const std::vector<double> urovne_dup = {0.00, 0.10, 0.25, 0.50, 0.75, 1.00};

    std::cout << "=== SERIA A: Miera usporiadanosti M_inv (garantovane D = 0.00) ===\n";
    for (double m_inv : urovne_usp) {
        for (int n : velkosti) {
            auto davka = gen_usp::generuj_davku(POCET_POLI_V_DAVKE, n, m_inv, rng);

            uint64_t max_inv = static_cast<uint64_t>(n) * static_cast<uint64_t>(n - 1) / 2;
            uint64_t ocakavane_inv = (m_inv >= 1.0 - 1e-9) ? 0 :
                                     (m_inv <= 1e-9) ? max_inv :
                                     static_cast<uint64_t>(std::llround((1.0 - m_inv) * static_cast<double>(max_inv)));

            for (const auto& pole : davka) {
                assert(gen_usp::spocitaj_inverzie(pole) == ocakavane_inv);
                assert(gen_dup::spocitaj_unikatne(pole) == n);
            }

            uloz_davku("usporiadanost", "usp", m_inv, n, davka);
        }
        std::cout << "  [OK] M_inv = " << std::fixed << std::setprecision(2) << m_inv << "\n";
    }

    std::cout << "\n=== SERIA B: Miera duplicity D (kontrolne M_inv ~ 0.50) ===\n";
    for (double d : urovne_dup) {
        for (int n : velkosti) {
            auto davka = gen_dup::generuj_davku(POCET_POLI_V_DAVKE, n, d, rng);

            int ocakavane_u = (d >= 1.0 - 1e-9) ? 1 : std::max(1, static_cast<int>(std::floor(n * (1.0 - d))));
            for (const auto& pole : davka) {
                assert(gen_dup::spocitaj_unikatne(pole) == ocakavane_u);
            }

            uloz_davku("duplicita", "dup", d, n, davka);
        }
        std::cout << "  [OK] D = " << std::fixed << std::setprecision(2) << d << "\n";
    }

    std::cout << "\nHotovo: vygenerovanych a overenych 104 davok (1040 poli).\n";
    return 0;
}