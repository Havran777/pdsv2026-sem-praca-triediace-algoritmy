/**
 * @file triedenie.cpp
 * @brief Hlavný merací program pre empirickú analýzu triediacich algoritmov.
 *
 * Účel programu:
 *   Načítava vopred vygenerované binárne testovacie sady polí z priečinka `vystupy/polia/`
 *   (zoradené vzostupne podľa veľkosti poľa n) a nad identickými vstupnými dátami
 *   vyhodnocuje 4 algoritmy:
 *     1. InsertionSort (`insertion_sort.hpp`)
 *     2. HeapSort      (`heap_sort.hpp`)
 *     3. QuickSort     (`quick_sort.hpp`)
 *     4. Introsort     (`intro_sort.hpp`)
 *
 * Metodika presného merania:
 *   - Systémová izolácia procesu: pripnutie na jediné fyzické jadro CPU #2
 *     (`SetProcessAffinityMask`) a zvýšenie priority (`HIGH_PRIORITY_CLASS`).
 *   - Trojfázový merací protokol pre každú testovaciu sadu:
 *       1. Zahrievací prechod (warm-up) mimo časovaného úseku.
 *       2. Čisté meranie času behu pomocou `std::chrono::steady_clock` pri preklade
 *          s `CountOps = false` (nulová meracia réžia, zachovaná SIMD vektorizácia)
 *          a overenie korektnosti (`std::is_sorted`).
 *       3. Oddelený deterministický prechod s `CountOps = true` na vyčíslenie
 *          počtu porovnaní C(n) a počtu presunov M(n).
 *   - Asymetrický režim pre kvadratický InsertionSort pri n > 10^6 (n = 5M, 10M):
 *       Pre náročné vstupy (M_inv < 1.00 alebo D < 1.00) sa čas meria na 1 reprezentatívnej
 *       inštancii s `CountOps = false` (bez warm-up), pričom exaktný počet porovnaní C(n)
 *       a presunov M(n) sa vyčísli v čase O(n log n) pomocou Fenwickovho stromu.
 *       Výsledná matica 676 riadkov tak neobsahuje žiadne chýbajúce hodnoty (NA).
 *
 * Export výsledkov:
 *   - vystupy/vysledky_csv/vysledky_empirickej_analyzy.txt (kompletný CSV export v .txt)
 *   - vystupy/vysledky_csv/seria_A_usporiadanost.txt      (CSV export Série A v .txt)
 *   - vystupy/vysledky_csv/seria_B_duplicita.txt          (CSV export Série B v .txt)
 *   - vystupy/vypisy_z_konzoly/log_triedenie.txt          (priebežný záznam merania)
 *
 * Kompilácia (GCC / MinGW-w64):
 *   g++ -std=c++17 -O2 -Wall -Wextra triedenie.cpp -o ../triedenie.exe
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

/// Identifikátor binárneho formátu testovacej sady ("TSAD")
constexpr uint32_t MAGICKE_CISLO_SADY = 0x54534144;

enum class TypSerie : uint32_t {
    Usporiadanost = 1, ///< Séria A: riadená miera usporiadanosti M_inv
    Duplicita     = 2  ///< Séria B: riadená úroveň duplicity kľúčov D
};

/**
 * @brief 32-bajtová hlavička testovacej sady zhodná s generátorom polí.
 */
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

/**
 * @brief Položka zoznamu binárnych súborov pre zoradenie vzostupne podľa veľkosti n.
 */
struct PolozkaSady {
    uint64_t velkost_n;
    fs::path cesta;
};

/**
 * @brief Reprezentácia testovacej sady načítanej z disku do operačnej pamäte.
 */
struct NacitanaSada {
    HlavickaTestovacejSady hlavicka;
    std::vector<std::vector<int32_t>> polia;
};

/**
 * @brief Agregované štatistické výsledky algoritmu nad jednou testovacou sadou.
 */
struct VysledokSady {
    std::string nazov_algoritmu;
    uint32_t    typ_serie;
    double      parameter_serie;
    size_t      velkost_n;
    uint32_t    pocet_instanci_K;
    double      priemerny_cas_ns;       ///< Aritmetický priemer času behu v nanosekundách
    double      smerodajna_odchylka_ns; ///< Výberová smerodajná odchýlka s v nanosekundách
    double      priemerne_porovnania;   ///< Priemerný počet porovnaní C(n)
    double      priemerne_presuny;      ///< Priemerný počet presunov M(n)
    bool        asymetricky_rezim;      ///< true pri vyhodnotení 1 inštancie (n > 10^6)
};

/**
 * @brief Vyhľadá koreňový priečinok `vystupy` bez ohľadu na pracovný priečinok spustenia.
 */
fs::path najdi_priecinok_vystupy() {
    if (fs::exists("vystupy")) return fs::path("vystupy");
    if (fs::exists("../vystupy")) return fs::path("../vystupy");
    if (fs::exists("../../vystupy")) return fs::path("../../vystupy");
    return fs::path("vystupy");
}

/**
 * @brief Vypíše správu súčasne do konzoly aj na disk do logovacieho súboru (s okamžitým flush).
 */
void loguj(std::ofstream& log_subor, const std::string& sprava) {
    std::cout << sprava << std::flush;
    if (log_subor.is_open()) {
        log_subor << sprava;
        log_subor.flush();
    }
}

/**
 * @brief Uzamkne merací proces na jediné fyzické jadro CPU a zvýši jeho prioritu.
 *        Zabraňuje migrácii vlákna medzi jadrami a strate dát v L1/L2 cache.
 */
void nastav_izolaciu_procesu(std::ofstream& log_subor, unsigned int index_cpu = 2) {
#ifdef _WIN32
    HANDLE proces = GetCurrentProcess();
    SetPriorityClass(proces, HIGH_PRIORITY_CLASS);

    DWORD_PTR maska_jadra = (1ULL << index_cpu);
    if (SetProcessAffinityMask(proces, maska_jadra) == 0) {
        loguj(log_subor, "[UPOZORNENIE] Nepodarilo sa nastavit afinitu na CPU #" + std::to_string(index_cpu) + ".\n");
    } else {
        loguj(log_subor, "[INFO] Proces uzamknuty na logicke CPU #" + std::to_string(index_cpu) +
                         " s prioritou HIGH_PRIORITY_CLASS.\n");
    }
#else
    (void)index_cpu;
    loguj(log_subor, "[INFO] Windows API afinita nie je na tejto platforme aktivna.\n");
#endif
}

/**
 * @brief Prečíta veľkosť poľa n z 32-bajtovej hlavičky bez načítania celého obsahu súboru.
 */
uint64_t zisti_velkost_n_z_hlavicky(const fs::path& subor) {
    std::ifstream in(subor, std::ios::binary);
    HlavickaTestovacejSady h{};
    if (in.read(reinterpret_cast<char*>(&h), sizeof(h)) && h.magicke_cislo == MAGICKE_CISLO_SADY) {
        return h.pocet_prvkov;
    }
    return 0;
}

/**
 * @brief Načíta binárny súbor testovacej sady (.bin) do pamäte mimo časovaného úseku.
 */
NacitanaSada nacitaj_binarnu_sadu(const fs::path& subor) {
    std::ifstream in(subor, std::ios::binary);
    if (!in) {
        throw std::runtime_error("Nepodarilo sa otvorit subor: " + subor.string());
    }

    NacitanaSada sada{};
    in.read(reinterpret_cast<char*>(&sada.hlavicka), sizeof(sada.hlavicka));
    if (!in || sada.hlavicka.magicke_cislo != MAGICKE_CISLO_SADY) {
        throw std::runtime_error("Neplatna hlavicka testovacej sady: " + subor.string());
    }

    size_t n = static_cast<size_t>(sada.hlavicka.pocet_prvkov);
    uint32_t K = sada.hlavicka.pocet_poli;
    sada.polia.resize(K, std::vector<int32_t>(n));

    for (uint32_t k = 0; k < K; ++k) {
        in.read(reinterpret_cast<char*>(sada.polia[k].data()),
                static_cast<std::streamsize>(n * sizeof(int32_t)));
        if (!in) {
            throw std::runtime_error("Predcasny koniec dat v subore: " + subor.string());
        }
    }

    return sada;
}

/**
 * @brief Vypočíta 100 % exaktný počet porovnaní C(n) a presunov M(n) algoritmu
 *        InsertionSort v čase O(n log n) pomocou Fenwickovho stromu.
 *
 * Matematický základ (zhodný s `insertion_sort.hpp` do poslednej operácie):
 *   - V i-tom kroku (1 <= i < n) sa kľúč `pole[i]` posunie o inv_i pozícií doľava,
 *     kde inv_i je počet prvkov v `pole[0 .. i-1]` ostro väčších ako `pole[i]`.
 *   - Celkový počet presunov: M(n) = I + 2 * (n - 1), kde I = suma(inv_i).
 *   - Celkový počet porovnaní: C(n) = I + pocet_indexov_i(inv_i < i), keďže pri
 *     inv_i == i sa cyklus zastaví na podmienke `j > 0` bez volania `je_mensie`.
 */
StatistikaOperacii spocitaj_presne_operacie_insertion_sort(const std::vector<int32_t>& pole) {
    StatistikaOperacii ops{};
    const size_t n = pole.size();
    if (n <= 1) return ops;

    // Vstupné kľúče ležia v rozsahu <0; n - 1> (garantované oboma generátormi)
    std::vector<uint32_t> bit(n + 1, 0);

    auto pridaj = [&](size_t idx_0) {
        for (size_t idx = idx_0 + 1; idx <= n; idx += (idx & -idx)) {
            bit[idx] += 1;
        }
    };

    auto sucet_prefixu = [&](size_t idx_0) -> uint64_t {
        uint64_t suma = 0;
        for (size_t idx = idx_0 + 1; idx > 0; idx -= (idx & -idx)) {
            suma += bit[idx];
        }
        return suma;
    };

    uint64_t celkove_inverzie = 0;
    uint64_t ukoncujuce_porovnania = 0;

    pridaj(static_cast<size_t>(pole[0]));

    for (size_t i = 1; i < n; ++i) {
        size_t hodnota = static_cast<size_t>(pole[i]);
        uint64_t mensie_alebo_rovne = sucet_prefixu(hodnota);
        uint64_t inv_i = static_cast<uint64_t>(i) - mensie_alebo_rovne;

        celkove_inverzie += inv_i;
        if (inv_i < static_cast<uint64_t>(i)) {
            ++ukoncujuce_porovnania;
        }
        pridaj(hodnota);
    }

    ops.porovnania = celkove_inverzie + ukoncujuce_porovnania;
    ops.presuny    = celkove_inverzie + 2ULL * static_cast<uint64_t>(n - 1);
    return ops;
}

/**
 * @brief Vykoná merací protokol pre zvolený algoritmus nad načítanou sadou.
 */
template <void (*SortTimeFn)(std::vector<int32_t>&, StatistikaOperacii&),
          void (*SortOpsFn)(std::vector<int32_t>&, StatistikaOperacii&)>
VysledokSady vyhodnot_algoritmus(const std::string& nazov_algoritmu,
                                const NacitanaSada& sada,
                                bool je_kvadraticky) {
    const size_t n = static_cast<size_t>(sada.hlavicka.pocet_prvkov);
    const uint32_t K = sada.hlavicka.pocet_poli;

    // Ľahké okrajové vstupy (M_inv = 1.00 alebo D = 1.00), kde InsertionSort beží v O(n)
    bool je_lahky_okraj =
        (sada.hlavicka.typ_serie == static_cast<uint32_t>(TypSerie::Usporiadanost) &&
         sada.hlavicka.parameter_serie >= 0.999) ||
        (sada.hlavicka.typ_serie == static_cast<uint32_t>(TypSerie::Duplicita) &&
         sada.hlavicka.parameter_serie >= 0.999);

    // Asymetrický režim pre kvadratický InsertionSort pri n > 10^6 (n = 5M, 10M):
    // čas sa meria na 1 reprezentatívnej inštancii (bez warm-up), zatiaľ čo C(n) a M(n)
    // sa vyčíslia exaktným O(n log n) algoritmom namiesto viac-hodinového skalárneho prechodu.
    bool asymetricky = je_kvadraticky && (n > 1000000) && !je_lahky_okraj;

    uint32_t pocet_meranych = asymetricky ? 1 : K;
    bool     robit_warmup   = !asymetricky;

    std::vector<int32_t> pracovne_pole(n);
    StatistikaOperacii dummy_ops{};

    // --- FÁZA 1: Zahrievací prechod (warm-up) mimo meraného času ---
    if (robit_warmup) {
        std::memcpy(pracovne_pole.data(), sada.polia[0].data(), n * sizeof(int32_t));
        SortTimeFn(pracovne_pole, dummy_ops);
    }

    // --- FÁZA 2: Čisté meranie času behu bez počítacej réžie (CountOps = false) ---
    std::vector<double> casy_ns(pocet_meranych, 0.0);

    for (uint32_t k = 0; k < pocet_meranych; ++k) {
        std::memcpy(pracovne_pole.data(), sada.polia[k].data(), n * sizeof(int32_t));

        auto start = std::chrono::steady_clock::now();
        SortTimeFn(pracovne_pole, dummy_ops);
        auto koniec = std::chrono::steady_clock::now();

        casy_ns[k] = static_cast<double>(
            std::chrono::duration_cast<std::chrono::nanoseconds>(koniec - start).count()
        );

        // Overenie korektnosti usporiadania po každom behu
        if (!std::is_sorted(pracovne_pole.begin(), pracovne_pole.end())) {
            throw std::runtime_error("Chyba triedenia: " + nazov_algoritmu +
                                     " neusporiadal pole n = " + std::to_string(n));
        }
    }

    // Výpočet aritmetického priemeru a výberovej smerodajnej odchýlky s
    double priemer_ns = std::accumulate(casy_ns.begin(), casy_ns.end(), 0.0) / pocet_meranych;
    double suma_stvorcov = 0.0;
    for (double t : casy_ns) {
        double d = t - priemer_ns;
        suma_stvorcov += d * d;
    }
    double smerodajna_odchylka = (pocet_meranych > 1)
        ? std::sqrt(suma_stvorcov / static_cast<double>(pocet_meranych - 1))
        : 0.0;

    // --- FÁZA 3: Deterministické vyčíslenie operácií C(n) a M(n) ---
    uint64_t celkove_porovnania = 0;
    uint64_t celkove_presuny    = 0;

    if (asymetricky) {
        // Exaktný výpočet C(n) a M(n) v čase O(n log n) nad pôvodným neusporiadaným poľom
        StatistikaOperacii ops = spocitaj_presne_operacie_insertion_sort(sada.polia[0]);
        celkove_porovnania = ops.porovnania;
        celkove_presuny    = ops.presuny;
    } else {
        for (uint32_t k = 0; k < pocet_meranych; ++k) {
            std::memcpy(pracovne_pole.data(), sada.polia[k].data(), n * sizeof(int32_t));
            StatistikaOperacii ops{};
            SortOpsFn(pracovne_pole, ops);

            celkove_porovnania += ops.porovnania;
            celkove_presuny    += ops.presuny;
        }
    }

    VysledokSady vysledok{};
    vysledok.nazov_algoritmu       = nazov_algoritmu;
    vysledok.typ_serie             = sada.hlavicka.typ_serie;
    vysledok.parameter_serie       = sada.hlavicka.parameter_serie;
    vysledok.velkost_n             = n;
    vysledok.pocet_instanci_K      = pocet_meranych;
    vysledok.priemerny_cas_ns      = priemer_ns;
    vysledok.smerodajna_odchylka_ns = smerodajna_odchylka;
    vysledok.priemerne_porovnania  = static_cast<double>(celkove_porovnania) / pocet_meranych;
    vysledok.priemerne_presuny     = static_cast<double>(celkove_presuny) / pocet_meranych;
    vysledok.asymetricky_rezim     = asymetricky;

    return vysledok;
}

/**
 * @brief Zapíše hlavičku CSV tabuľky do výstupného .txt súboru a okamžite ju uloží na disk.
 */
void zapis_hlavicku_csv_txt(std::ofstream& out) {
    out << "algoritmus,typ_serie,parameter,velkost_n,pocet_instanci_K,"
        << "priemerny_cas_ns,smerodajna_odchylka_ns,porovnania_C,presuny_M,asymetricky_rezim\n";
    out.flush();
}

/**
 * @brief Zapíše jeden riadok nameraných výsledkov vo formáte CSV do výstupného .txt súboru.
 */
void zapis_riadok_csv_txt(std::ofstream& out, const VysledokSady& v) {
    out << v.nazov_algoritmu << ","
        << (v.typ_serie == static_cast<uint32_t>(TypSerie::Usporiadanost) ? "usporiadanost" : "duplicita") << ","
        << std::fixed << std::setprecision(2) << v.parameter_serie << ","
        << v.velkost_n << ","
        << v.pocet_instanci_K << ","
        << std::fixed << std::setprecision(2) << v.priemerny_cas_ns << ","
        << std::fixed << std::setprecision(2) << v.smerodajna_odchylka_ns << ","
        << std::fixed << std::setprecision(1) << v.priemerne_porovnania << ","
        << std::fixed << std::setprecision(1) << v.priemerne_presuny << ","
        << (v.asymetricky_rezim ? 1 : 0) << "\n";
}

} // namespace

int main() {
    try {
        const fs::path vystupy     = najdi_priecinok_vystupy();
        const fs::path dir_usp_bin = vystupy / "polia" / "usporiadanost" / "bin";
        const fs::path dir_dup_bin = vystupy / "polia" / "duplicita" / "bin";
        const fs::path dir_csv_txt = vystupy / "vysledky_csv";
        const fs::path dir_logy    = vystupy / "vypisy_z_konzoly";

        fs::create_directories(dir_csv_txt);
        fs::create_directories(dir_logy);

        std::ofstream log_subor(dir_logy / "log_triedenie.txt", std::ios::trunc);

        // 1. Uzamknutie procesu na jediné jadro CPU #2
        nastav_izolaciu_procesu(log_subor, 2);

        // 2. Zozbieranie všetkých binárnych testovacích sád zo Série A aj Série B
        std::vector<PolozkaSady> zoznam_sad;
        for (const auto& priecinok : {dir_usp_bin, dir_dup_bin}) {
            if (fs::exists(priecinok)) {
                for (const auto& zaznam : fs::directory_iterator(priecinok)) {
                    if (zaznam.is_regular_file() && zaznam.path().extension() == ".bin") {
                        zoznam_sad.push_back({
                            zisti_velkost_n_z_hlavicky(zaznam.path()),
                            zaznam.path()
                        });
                    }
                }
            }
        }

        if (zoznam_sad.empty()) {
            throw std::runtime_error("Neboli najdene ziadne .bin sady. Najprv spustite generator_poli.exe.");
        }

        // Zoradenie vzostupne podľa veľkosti n (všetky n <= 1 000 000 prebehnú v prvých ~3 minútach)
        std::sort(zoznam_sad.begin(), zoznam_sad.end(), [](const PolozkaSady& a, const PolozkaSady& b) {
            if (a.velkost_n != b.velkost_n) return a.velkost_n < b.velkost_n;
            return a.cesta.filename().string() < b.cesta.filename().string();
        });

        // 3. Otvorenie výstupných súborov CSV uložených s príponou .txt v `vystupy/vysledky_csv/`
        std::ofstream csv_vsetky(dir_csv_txt / "vysledky_empirickej_analyzy.txt", std::ios::trunc);
        std::ofstream csv_seria_A(dir_csv_txt / "seria_A_usporiadanost.txt", std::ios::trunc);
        std::ofstream csv_seria_B(dir_csv_txt / "seria_B_duplicita.txt", std::ios::trunc);

        if (!csv_vsetky || !csv_seria_A || !csv_seria_B) {
            throw std::runtime_error("Nepodarilo sa vytvorit vystupne CSV (.txt) subory.");
        }

        zapis_hlavicku_csv_txt(csv_vsetky);
        zapis_hlavicku_csv_txt(csv_seria_A);
        zapis_hlavicku_csv_txt(csv_seria_B);

        loguj(log_subor, "=== Spustam empiricku analyzu (" + std::to_string(zoznam_sad.size()) + " sad) ===\n");

        bool oznamene_ram_pasmo = false;

        // 4. Vyhodnotenie všetkých 4 triediacich algoritmov nad každou testovacou sadou
        for (size_t idx = 0; idx < zoznam_sad.size(); ++idx) {
            if (!oznamene_ram_pasmo && zoznam_sad[idx].velkost_n > 1000000) {
                oznamene_ram_pasmo = true;
                loguj(log_subor, "\n[INFO] Vsetky cache-senzitivne merania (n <= 1 000 000) su dokoncene. "
                                 "Zacina RAM pasmo (n = 5M, 10M) - odteraz mozete PC bezne pouzivat.\n\n");
            }

            if (zoznam_sad[idx].velkost_n >= 5000000) {
                loguj(log_subor, "[BEZI] (" + std::to_string(idx + 1) + "/" + std::to_string(zoznam_sad.size()) + ") " +
                                 zoznam_sad[idx].cesta.filename().string() + " ...\n");
            }

            NacitanaSada sada = nacitaj_binarnu_sadu(zoznam_sad[idx].cesta);

            using triedenie_alg::insertion_sort;
            using triedenie_alg::heap_sort;
            using triedenie_alg::quick_sort;
            using triedenie_alg::intro_sort;

            std::vector<VysledokSady> vysledky = {
                vyhodnot_algoritmus<insertion_sort<false>, insertion_sort<true>>("InsertionSort", sada, true),
                vyhodnot_algoritmus<heap_sort<false>,      heap_sort<true>>     ("HeapSort",      sada, false),
                vyhodnot_algoritmus<quick_sort<false>,     quick_sort<true>>    ("QuickSort",     sada, false),
                vyhodnot_algoritmus<intro_sort<false>,     intro_sort<true>>    ("Introsort",     sada, false)
            };

            for (const auto& v : vysledky) {
                zapis_riadok_csv_txt(csv_vsetky, v);
                if (v.typ_serie == static_cast<uint32_t>(TypSerie::Usporiadanost)) {
                    zapis_riadok_csv_txt(csv_seria_A, v);
                } else {
                    zapis_riadok_csv_txt(csv_seria_B, v);
                }
            }

            csv_vsetky.flush();
            csv_seria_A.flush();
            csv_seria_B.flush();

            std::ostringstream info;
            info << "[" << (idx + 1) << "/" << zoznam_sad.size() << "] "
                 << zoznam_sad[idx].cesta.filename().string()
                 << " -> Introsort: " << std::fixed << std::setprecision(0)
                 << vysledky[3].priemerny_cas_ns << " ns\n";
            loguj(log_subor, info.str());
        }

        loguj(log_subor, "\nMeranie dokoncene. CSV vysledky boli exportovane do .txt v: " +
              dir_csv_txt.string() + "\n");
        return 0;

    } catch (const std::exception& ex) {
        std::cerr << "[CHYBA] " << ex.what() << "\n";
        return 1;
    }
}