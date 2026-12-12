/**
 * @file generator_poli.cpp
 * @brief Hlavný generátor testovacích sád vstupných polí pre empirickú analýzu triediacich algoritmov.
 *
 * Účel programu:
 *   Vytvára kompletnú experimentálnu maticu 182 testovacích sád (1 820 polí),
 *   rozdelenú symetricky do dvoch ortogonálnych sérií:
 *     - Séria A (`usporiadanost`): 7 úrovní M_inv in {0.00, 0.10, 0.25, 0.50, 0.75, 0.90, 1.00}
 *       pri nulovej duplicite (D = 0.00).
 *     - Séria B (`duplicita`):     7 úrovní D     in {0.00, 0.10, 0.25, 0.50, 0.75, 0.90, 1.00}
 *       pri náhodnej usporiadanosti (M_inv ~ 0.50).
 *   Každá úroveň je vygenerovaná pre 13 veľkostí vstupu n in {10 .. 10 000 000}
 *   v počte K = 10 nezávislých inštancií na jednu testovaciu sadu.
 *
 * Export výsledkov:
 *   - Binárne testovacie sady (.bin) s 32-bajtovou hlavičkou "TSAD" pre všetky n <= 10^7
 *     do priečinkov `vystupy/polia/usporiadanost/bin/` a `vystupy/polia/duplicita/bin/`.
 *   - Textové súbory (.txt) pre vizuálnu a skriptovú kontrolu pre veľkosti n <= 1 000 000
 *     do priečinkov `vystupy/polia/usporiadanost/text/` a `vystupy/polia/duplicita/text/`.
 *   - Priebežný log generovania do `vystupy/vypisy_z_konzoly/log_generovanie.txt`.
 *
 * Kompilácia (GCC / MinGW-w64):
 *   g++ -std=c++17 -O2 -Wall -Wextra zdrojove_kody/generovanie_poli/generator_poli.cpp -o generator_poli.exe
 */

#include "gen_duplicita.hpp"
#include "gen_usporiadanost.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

static_assert(__cplusplus >= 201703L, "Projekt vyzaduje standard C++17 (-std=c++17).");

namespace fs = std::filesystem;

namespace {

/// Identifikátor binárneho formátu testovacej sady ("TSAD")
constexpr uint32_t MAGICKE_CISLO_SADY = 0x54534144;

/// Fixný 64-bitový seed generátora Mersenne Twister pre reprodukovateľnosť datasetov
constexpr uint64_t SEED_GENERATORA = 20261211ULL;

enum class TypSerie : uint32_t {
    Usporiadanost = 1, ///< Séria A: riadená miera usporiadanosti M_inv
    Duplicita     = 2  ///< Séria B: riadená úroveň duplicity kľúčov D
};

/**
 * @brief Pevná 32-bajtová hlavička binárneho súboru testovacej sady zhodná s `triedenie.cpp`.
 */
#pragma pack(push, 1)
struct HlavickaTestovacejSady {
    uint32_t magicke_cislo;   ///< 0x54534144 ("TSAD")
    uint32_t verzia_formatu;  ///< Verzia štruktúry hlavičky (1)
    uint64_t pocet_prvkov;    ///< Veľkosť jedného poľa n
    uint32_t pocet_poli;      ///< Počet nezávislých polí K v testovacej sade (10)
    uint32_t typ_serie;       ///< 1 = usporiadanost, 2 = duplicita
    double   parameter_serie; ///< Cieľová hodnota parametra M_inv alebo D
};
#pragma pack(pop)

static_assert(sizeof(HlavickaTestovacejSady) == 32, "Hlavička testovacej sady musí mať presne 32 bajtov.");

/**
 * @brief Vyhľadá koreňový priečinok `vystupy` bez ohľadu na pracovný adresár spustenia.
 */
fs::path najdi_priecinok_vystupy() {
    if (fs::exists("vystupy")) return fs::path("vystupy");
    if (fs::exists("../vystupy")) return fs::path("../vystupy");
    if (fs::exists("../../vystupy")) return fs::path("../../vystupy");
    return fs::path("vystupy");
}

/**
 * @brief Vypíše správu súčasne do konzoly aj na disk do logovacieho súboru.
 */
void loguj(std::ofstream& log_subor, const std::string& sprava) {
    std::cout << sprava << std::flush;
    if (log_subor.is_open()) {
        log_subor << sprava;
        log_subor.flush();
    }
}

/**
 * @brief Vygeneruje dávku K = 10 polí, overí ich matematické invarianty a uloží ich na disk.
 */
void vygeneruj_a_uloz_sadu(const fs::path& subor_bin,
                           const fs::path& subor_txt,
                           bool zapisat_text,
                           size_t n,
                           uint32_t pocet_poli_K,
                           TypSerie typ_serie,
                           double parameter,
                           std::mt19937_64& rng) {
    std::vector<std::vector<int32_t>> polia;
    polia.reserve(pocet_poli_K);

    // Predvýpočet očakávaných invariantov na verifikáciu každého vygenerovaného poľa
    const uint64_t max_inv = (static_cast<uint64_t>(n) * (n - 1)) / 2;
    const uint64_t cielove_inv = std::min(
        max_inv,
        static_cast<uint64_t>(std::llround((1.0 - parameter) * static_cast<double>(max_inv)))
    );

    const int64_t u_vypocet = std::llround(
        static_cast<double>(n) - parameter * static_cast<double>(n - 1)
    );
    const size_t cielove_U = (parameter >= 1.0 - 1e-9)
        ? 1
        : static_cast<size_t>(std::clamp<int64_t>(u_vypocet, 1, static_cast<int64_t>(n)));

    for (uint32_t k = 0; k < pocet_poli_K; ++k) {
        if (typ_serie == TypSerie::Usporiadanost) {
            std::vector<int32_t> pole = gen_usp::generuj_pole(n, parameter, rng);

            // Verifikácia exaktného počtu inverzií I aj nulovej duplicity (U = n)
            if (gen_usp::spocitaj_inverzie(pole) != cielove_inv ||
                gen_dup::spocitaj_unikatne(pole) != n) {
                throw std::runtime_error("Zlyhala verifikacia invariantu v Serii A pre n = " + std::to_string(n));
            }
            polia.push_back(std::move(pole));
        } else {
            std::vector<int32_t> pole = gen_dup::generuj_pole(n, parameter, rng);

            // Verifikácia exaktného počtu unikátnych kľúčov U a rozsahu hodnôt <0; n - 1>
            if (gen_dup::spocitaj_unikatne(pole) != cielove_U) {
                throw std::runtime_error("Zlyhala verifikacia invariantu v Serii B pre n = " + std::to_string(n));
            }
            polia.push_back(std::move(pole));
        }
    }

    // 1. Binárny export (.bin) pre všetky veľkosti n (vrátane 5M a 10M)
    {
        std::ofstream out_bin(subor_bin, std::ios::binary | std::ios::trunc);
        if (!out_bin) {
            throw std::runtime_error("Nepodarilo sa vytvorit binarny subor: " + subor_bin.string());
        }

        HlavickaTestovacejSady hlavicka{};
        hlavicka.magicke_cislo   = MAGICKE_CISLO_SADY;
        hlavicka.verzia_formatu  = 1;
        hlavicka.pocet_prvkov    = static_cast<uint64_t>(n);
        hlavicka.pocet_poli      = pocet_poli_K;
        hlavicka.typ_serie       = static_cast<uint32_t>(typ_serie);
        hlavicka.parameter_serie = parameter;

        out_bin.write(reinterpret_cast<const char*>(&hlavicka), sizeof(hlavicka));

        const std::streamsize bajty_pola =
            static_cast<std::streamsize>(n * sizeof(int32_t));
        for (const auto& pole : polia) {
            out_bin.write(reinterpret_cast<const char*>(pole.data()), bajty_pola);
        }

        if (!out_bin) {
            throw std::runtime_error("Chyba pri zapise binarneho suboru: " + subor_bin.string());
        }
    }

    // 2. Textový export (.txt) pre vizuálnu a skriptovú kontrolu (pre n <= 1 000 000)
    if (zapisat_text) {
        std::ofstream out_txt(subor_txt, std::ios::trunc);
        if (!out_txt) {
            throw std::runtime_error("Nepodarilo sa vytvorit textovy subor: " + subor_txt.string());
        }

        out_txt << pocet_poli_K << " " << n << "\n";
        for (const auto& pole : polia) {
            for (size_t i = 0; i < n; ++i) {
                out_txt << pole[i] << (i + 1 < n ? ' ' : '\n');
            }
        }
    }
}

} // namespace

int main() {
    try {
        const fs::path vystupy      = najdi_priecinok_vystupy();
        const fs::path dir_usp_bin  = vystupy / "polia" / "usporiadanost" / "bin";
        const fs::path dir_usp_text = vystupy / "polia" / "usporiadanost" / "text";
        const fs::path dir_dup_bin  = vystupy / "polia" / "duplicita" / "bin";
        const fs::path dir_dup_text = vystupy / "polia" / "duplicita" / "text";
        const fs::path dir_logy     = vystupy / "vypisy_z_konzoly";

        fs::create_directories(dir_usp_bin);
        fs::create_directories(dir_usp_text);
        fs::create_directories(dir_dup_bin);
        fs::create_directories(dir_dup_text);
        fs::create_directories(dir_logy);

        std::ofstream log_subor(dir_logy / "log_generovanie.txt", std::ios::trunc);

        // Jediný globálny 64-bitový generátor Mersenne Twister s pevným seedom
        std::mt19937_64 rng(SEED_GENERATORA);

        const uint32_t K = 10;

        // 13 veľkostí vstupného poľa naprieč pamäťovou hierarchiou (L1d -> L2 -> L3 -> RAM)
        const std::vector<size_t> velkosti_n = {
            10, 50, 100, 500,
            1000, 5000, 10000, 50000,
            100000, 500000, 1000000, 5000000, 10000000
        };

        // Symetrická 7-prvková škála pre usporiadanosť M_inv aj duplicitu D
        const std::vector<double> urovne_usporiadanosti = {
            0.00, 0.10, 0.25, 0.50, 0.75, 0.90, 1.00
        };
        const std::vector<double> urovne_duplicity = {
            0.00, 0.10, 0.25, 0.50, 0.75, 0.90, 1.00
        };

        loguj(log_subor, "=== Spustam generovanie testovacich sad poli ===\n");
        loguj(log_subor, "[INFO] Generator: std::mt19937_64 | Seed: " + std::to_string(SEED_GENERATORA) + "\n");
        loguj(log_subor, "[INFO] Pocet instancii v jednej sade (K): " + std::to_string(K) + "\n");
        loguj(log_subor, "[INFO] Textovy export (.txt) aktivny pre n <= 1 000 000, binarny (.bin) pre vsetky n.\n\n");

        size_t pocet_sad = 0;

        for (size_t n : velkosti_n) {
            const bool zapisat_text = (n <= 1000000);

            // Séria A: riadená počiatočná miera usporiadanosti M_inv (garantované D = 0.00)
            for (double m_inv : urovne_usporiadanosti) {
                std::ostringstream zaklad;
                zaklad << "sada_A_n" << n << "_minv" << std::fixed << std::setprecision(2) << m_inv;

                vygeneruj_a_uloz_sadu(
                    dir_usp_bin / (zaklad.str() + ".bin"),
                    dir_usp_text / (zaklad.str() + ".txt"),
                    zapisat_text,
                    n, K, TypSerie::Usporiadanost, m_inv, rng
                );
                ++pocet_sad;
            }

            // Séria B: riadená úroveň duplicity kľúčov D (kontrolná usporiadanosť M_inv ~ 0.50)
            for (double dup : urovne_duplicity) {
                std::ostringstream zaklad;
                zaklad << "sada_B_n" << n << "_dup" << std::fixed << std::setprecision(2) << dup;

                vygeneruj_a_uloz_sadu(
                    dir_dup_bin / (zaklad.str() + ".bin"),
                    dir_dup_text / (zaklad.str() + ".txt"),
                    zapisat_text,
                    n, K, TypSerie::Duplicita, dup, rng
                );
                ++pocet_sad;
            }

            loguj(log_subor, "[OK] Dokoncene a overene vsetky sady pre n = " + std::to_string(n) + "\n");
        }

        loguj(log_subor, "\nGenerovanie uspesne dokoncene. Celkovy pocet sad: " +
                         std::to_string(pocet_sad) + " (" + std::to_string(pocet_sad * K) + " poli).\n");
        return 0;

    } catch (const std::exception& ex) {
        std::cerr << "[CHYBA] " << ex.what() << "\n";
        return 1;
    }
}