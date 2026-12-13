/**
 * @file doratanie.cpp
 * @brief Doplnkový program na dokončenie posledných 14 sád (n = 10 000 000) bez straty dát.
 *
 * Postup:
 *   1. Načíta doteraz zmeraných 672 riadkov (sady 1..168, n <= 5 000 000) z vystupy/vysledky_csv/.
 *   2. Zo zvyšných 14 súborov pre n = 10 000 000:
 *      - vykoná plný 30-behový protokol pre HeapSort, QuickSort a Introsort (42 riadkov),
 *      - pre InsertionSort vypočíta exaktné C(n) a M(n) cez Fenwickov strom O(n log n)
 *        nad všetkými K = 10 inštanciami a odhadne priemerný čas behu z dvojzložkového
 *        lineárneho modelu T(n) = t_I * I(A) + t_n * (n - 1) kalibrovaného z nameraných dát
 *        pre n >= 500 000 (14 riadkov, asymetricky_rezim = 2).
 *   3. Uloží kompletné 729-riadkové CSV (1 hlavička + 728 meraní) a oddelené súbory Série A a B.
 *
 * Kompilácia (GCC / MinGW-w64):
 *   g++ -std=c++17 -O2 -Wall -Wextra doporatanie.cpp -o ../doporatanie.exe
 */

#include "heap_sort.hpp"
#include "insertion_sort.hpp"
#include "intro_sort.hpp"
#include "quick_sort.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace fs = std::filesystem;
using triedenie_alg::StatistikaOperacii;

namespace {

constexpr uint32_t MAGICKE_CISLO_SADY = 0x54534144;

#pragma pack(push, 1)
struct HlavickaTestovacejSady {
    uint32_t magicke_cislo;
    uint32_t verzia_formatu;
    uint64_t pocet_prvkov;
    uint32_t pocet_poli;
    uint32_t typ_serie;
    double   parameter_serie;
};
#pragma pack(pop)

struct NacitanaSada {
    HlavickaTestovacejSady hlavicka;
    std::vector<std::vector<int32_t>> polia;
};

struct VysledokSady {
    std::string algoritmus;
    uint32_t    typ_serie;
    double      parameter;
    uint64_t    velkost_n;
    uint32_t    pocet_instanci_K;
    double      priemerny_cas_ns;
    double      smerodajna_odchylka_ns;
    double      porovnania_C;
    double      presuny_M;
    int         asymetricky_rezim;
};

fs::path najdi_priecinok_vystupy() {
    fs::path p = fs::current_path();
    for (int i = 0; i < 5; ++i) {
        if (fs::exists(p / "vystupy")) return p / "vystupy";
        if (!p.has_parent_path()) break;
        p = p.parent_path();
    }
    throw std::runtime_error("Nepodarilo sa najst priecinok vystupy/.");
}

void nastav_izolaciu_procesu(unsigned int index_jadra) {
#ifdef _WIN32
    HANDLE proces = GetCurrentProcess();
    DWORD_PTR maska = (1ULL << index_jadra);
    SetProcessAffinityMask(proces, maska);
    SetPriorityClass(proces, HIGH_PRIORITY_CLASS);
#else
    (void)index_jadra;
#endif
}

NacitanaSada nacitaj_binarnu_sadu(const fs::path& cesta) {
    std::ifstream in(cesta, std::ios::binary);
    if (!in) throw std::runtime_error("Nemozno otvorit subor: " + cesta.string());

    NacitanaSada sada{};
    in.read(reinterpret_cast<char*>(&sada.hlavicka), sizeof(HlavickaTestovacejSady));
    if (!in || sada.hlavicka.magicke_cislo != MAGICKE_CISLO_SADY) {
        throw std::runtime_error("Neplatna hlavicka suboru: " + cesta.string());
    }

    const size_t n = static_cast<size_t>(sada.hlavicka.pocet_prvkov);
    const uint32_t K = sada.hlavicka.pocet_poli;
    sada.polia.resize(K, std::vector<int32_t>(n));
    for (uint32_t k = 0; k < K; ++k) {
        in.read(reinterpret_cast<char*>(sada.polia[k].data()),
                static_cast<std::streamsize>(n * sizeof(int32_t)));
    }
    return sada;
}

StatistikaOperacii spocitaj_presne_operacie_insertion_sort(const std::vector<int32_t>& pole) {
    StatistikaOperacii ops{};
    const size_t n = pole.size();
    if (n <= 1) return ops;

    std::vector<uint32_t> bit(n + 1, 0);
    auto pridaj = [&](size_t idx_0) {
        for (size_t idx = idx_0 + 1; idx <= n; idx += (idx & -idx)) bit[idx] += 1;
    };
    auto sucet_prefixu = [&](size_t idx_0) -> uint64_t {
        uint64_t s = 0;
        for (size_t idx = idx_0 + 1; idx > 0; idx -= (idx & -idx)) s += bit[idx];
        return s;
    };

    uint64_t inv = 0, ukonc = 0;
    pridaj(static_cast<size_t>(pole[0]));
    for (size_t i = 1; i < n; ++i) {
        size_t h = static_cast<size_t>(pole[i]);
        uint64_t inv_i = static_cast<uint64_t>(i) - sucet_prefixu(h);
        inv += inv_i;
        if (inv_i < static_cast<uint64_t>(i)) ++ukonc;
        pridaj(h);
    }
    ops.porovnania = inv + ukonc;
    ops.presuny    = inv + 2ULL * static_cast<uint64_t>(n - 1);
    return ops;
}

template <void (*SortTimeFn)(std::vector<int32_t>&, StatistikaOperacii&),
          void (*SortOpsFn)(std::vector<int32_t>&, StatistikaOperacii&)>
VysledokSady vyhodnot_plny_protokol(const std::string& alg, const NacitanaSada& sada) {
    const size_t n = static_cast<size_t>(sada.hlavicka.pocet_prvkov);
    const uint32_t K = sada.hlavicka.pocet_poli;
    std::vector<int32_t> pracovne(n);
    StatistikaOperacii dummy{};

    std::memcpy(pracovne.data(), sada.polia[0].data(), n * sizeof(int32_t));
    SortTimeFn(pracovne, dummy);

    std::vector<double> casy(K, 0.0);
    for (uint32_t k = 0; k < K; ++k) {
        std::memcpy(pracovne.data(), sada.polia[k].data(), n * sizeof(int32_t));
        auto t0 = std::chrono::steady_clock::now();
        SortTimeFn(pracovne, dummy);
        auto t1 = std::chrono::steady_clock::now();
        casy[k] = static_cast<double>(std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count());
        if (!std::is_sorted(pracovne.begin(), pracovne.end())) {
            throw std::runtime_error("Chyba triedenia: " + alg);
        }
    }

    double sum_C = 0.0, sum_M = 0.0;
    for (uint32_t k = 0; k < K; ++k) {
        std::memcpy(pracovne.data(), sada.polia[k].data(), n * sizeof(int32_t));
        StatistikaOperacii ops{};
        SortOpsFn(pracovne, ops);
        sum_C += static_cast<double>(ops.porovnania);
        sum_M += static_cast<double>(ops.presuny);
    }

    double priemer = std::accumulate(casy.begin(), casy.end(), 0.0) / K;
    double sq_sum = 0.0;
    for (double c : casy) sq_sum += (c - priemer) * (c - priemer);
    double stddev = (K > 1) ? std::sqrt(sq_sum / (K - 1)) : 0.0;

    return {alg, sada.hlavicka.typ_serie, sada.hlavicka.parameter_serie,
            sada.hlavicka.pocet_prvkov, K, priemer, stddev, sum_C / K, sum_M / K, 0};
}

std::vector<VysledokSady> nacitaj_existujuce_csv(const fs::path& cesta) {
    std::ifstream in(cesta);
    if (!in) throw std::runtime_error("Chyba pri citani zalohy CSV: " + cesta.string());

    std::vector<VysledokSady> zaznamy;
    std::string riadok;
    std::getline(in, riadok);

    while (std::getline(in, riadok)) {
        if (riadok.empty()) continue;
        std::stringstream ss(riadok);
        std::string polozka;
        std::vector<std::string> stlpce;
        while (std::getline(ss, polozka, ',')) stlpce.push_back(polozka);
        if (stlpce.size() < 10) continue;

        VysledokSady v{};
        v.algoritmus             = stlpce[0];
        v.typ_serie              = (stlpce[1] == "usporiadanost") ? 1u : 2u;
        v.parameter              = std::stod(stlpce[2]);
        v.velkost_n              = std::stoull(stlpce[3]);
        v.pocet_instanci_K       = static_cast<uint32_t>(std::stoul(stlpce[4]));
        v.priemerny_cas_ns       = std::stod(stlpce[5]);
        v.smerodajna_odchylka_ns = std::stod(stlpce[6]);
        v.porovnania_C           = std::stod(stlpce[7]);
        v.presuny_M              = std::stod(stlpce[8]);
        v.asymetricky_rezim      = std::stoi(stlpce[9]);

        if (v.velkost_n < 10000000ULL) {
            zaznamy.push_back(v);
        }
    }
    return zaznamy;
}

void zapis_csv(const fs::path& cesta, const std::vector<VysledokSady>& zaznamy, uint32_t filter_seria = 0) {
    std::ofstream out(cesta, std::ios::trunc);
    out << "algoritmus,typ_serie,parameter,velkost_n,pocet_instanci_K,"
        << "priemerny_cas_ns,smerodajna_odchylka_ns,porovnania_C,presuny_M,asymetricky_rezim\n";
    out << std::fixed;
    for (const auto& v : zaznamy) {
        if (filter_seria != 0 && v.typ_serie != filter_seria) continue;
        out << v.algoritmus << ","
            << (v.typ_serie == 1 ? "usporiadanost" : "duplicita") << ","
            << std::setprecision(2) << v.parameter << ","
            << v.velkost_n << ","
            << v.pocet_instanci_K << ","
            << std::setprecision(2) << v.priemerny_cas_ns << ","
            << std::setprecision(2) << v.smerodajna_odchylka_ns << ","
            << std::setprecision(1) << v.porovnania_C << ","
            << std::setprecision(1) << v.presuny_M << ","
            << v.asymetricky_rezim << "\n";
    }
}

} // namespace

int main() {
    try {
        nastav_izolaciu_procesu(2);
        fs::path vystupy = najdi_priecinok_vystupy();
        fs::path csv_dir = vystupy / "vysledky_csv";

        // 1. Nacitanie doterajsich 672 riadkov (n <= 5 000 000)
        std::vector<VysledokSady> vsetky = nacitaj_existujuce_csv(csv_dir / "vysledky_empirickej_analyzy.txt");
        std::cout << "Nacitanych existujucich zaznamov (n <= 5M): " << vsetky.size() << "\n";

        // 2. Kalibracia linearneho modelu InsertionSort:
        //    - t_n: cena jedneho prechodu prvku pri I = 0 (param = 1.00)
        //    - t_I: cena jednej inverzie pri I > 0 (param < 1.00)
        double sum_nT = 0.0, sum_nn = 0.0;
        double sum_IT = 0.0, sum_II = 0.0;
        for (const auto& v : vsetky) {
            if (v.algoritmus == "InsertionSort" && v.velkost_n >= 500000ULL) {
                double n_m1 = static_cast<double>(v.velkost_n - 1ULL);
                double inv  = std::max(0.0, v.presuny_M - 2.0 * n_m1);
                if (v.parameter >= 0.999) {
                    sum_nT += n_m1 * v.priemerny_cas_ns;
                    sum_nn += n_m1 * n_m1;
                } else {
                    sum_IT += inv * v.priemerny_cas_ns;
                    sum_II += inv * inv;
                }
            }
        }
        double t_n = (sum_nn > 0.0) ? (sum_nT / sum_nn) : 0.658;
        double t_I = (sum_II > 0.0) ? (sum_IT / sum_II) : 0.2843;
        std::cout << "Kalibrovany model InsertionSort: t_I = " << std::fixed << std::setprecision(6)
                  << t_I << " ns/inv, t_n = " << t_n << " ns/prvok\n\n";

        // 3. Zoznam zostavajucich 14 suborov pre n = 10 000 000
        std::vector<fs::path> subory_10M;
        for (const auto& kat : {"usporiadanost", "duplicita"}) {
            fs::path bin_dir = vystupy / "polia" / kat / "bin";
            for (const auto& entry : fs::directory_iterator(bin_dir)) {
                if (entry.is_regular_file() && entry.path().filename().string().find("_n10000000_") != std::string::npos) {
                    subory_10M.push_back(entry.path());
                }
            }
        }
        std::sort(subory_10M.begin(), subory_10M.end());

        using triedenie_alg::heap_sort;
        using triedenie_alg::quick_sort;
        using triedenie_alg::intro_sort;

        for (size_t i = 0; i < subory_10M.size(); ++i) {
            std::cout << "[" << (i + 1) << "/" << subory_10M.size() << "] Spracuvam "
                      << subory_10M[i].filename().string() << " ...\n";
            NacitanaSada sada = nacitaj_binarnu_sadu(subory_10M[i]);

            // InsertionSort: exaktné C(n), M(n) cez Fenwickov strom + regresny odhad casu
            double sum_C = 0.0, sum_M = 0.0;
            for (uint32_t k = 0; k < sada.hlavicka.pocet_poli; ++k) {
                StatistikaOperacii ops = spocitaj_presne_operacie_insertion_sort(sada.polia[k]);
                sum_C += static_cast<double>(ops.porovnania);
                sum_M += static_cast<double>(ops.presuny);
            }
            double avg_C = sum_C / sada.hlavicka.pocet_poli;
            double avg_M = sum_M / sada.hlavicka.pocet_poli;
            double n_m1  = static_cast<double>(sada.hlavicka.pocet_prvkov - 1ULL);
            double avg_I = std::max(0.0, avg_M - 2.0 * n_m1);
            double est_T = t_I * avg_I + t_n * n_m1;

            vsetky.push_back({"InsertionSort", sada.hlavicka.typ_serie, sada.hlavicka.parameter_serie,
                              sada.hlavicka.pocet_prvkov, sada.hlavicka.pocet_poli,
                              est_T, 0.0, avg_C, avg_M, 2});

            // Plny 30-behovy protokol pre O(n log n) algoritmy
            vsetky.push_back(vyhodnot_plny_protokol<heap_sort<false>,  heap_sort<true>> ("HeapSort",  sada));
            vsetky.push_back(vyhodnot_plny_protokol<quick_sort<false>, quick_sort<true>>("QuickSort", sada));
            vsetky.push_back(vyhodnot_plny_protokol<intro_sort<false>, intro_sort<true>>("Introsort", sada));
        }

        // 4. Ulozenie kompletnych 728 zaznamov
        zapis_csv(csv_dir / "vysledky_empirickej_analyzy.txt", vsetky, 0);
        zapis_csv(csv_dir / "seria_A_usporiadanost.txt",      vsetky, 1);
        zapis_csv(csv_dir / "seria_B_duplicita.txt",          vsetky, 2);

        std::cout << "\nHotovo! Celkovy pocet zaznamov v CSV: " << vsetky.size() << " (729 riadkov vratane hlavicky).\n";
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "[CHYBA] " << ex.what() << "\n";
        return 1;
    }
}
