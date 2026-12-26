#include <fstream>
#include <iomanip>
#include <iostream>
#include "pu239.hpp"

int main() {
    pu239::NuclearProperties nuc;
    auto shells = pu239::get_electronic_structure();

    std::cout << "=========================================\n";
    std::cout << "  Plutonium-239 (Pu-239) Structure Sim\n";
    std::cout << "=========================================\n";
    std::cout << "Protons (Z)        : " << nuc.Z << "\n";
    std::cout << "Neutrons (N)       : " << nuc.N << "\n";
    std::cout << "Mass Number (A)    : " << nuc.A << "\n";
    std::cout << "Atomic Mass        : " << std::fixed << std::setprecision(7) << nuc.atomic_mass_u << " u\n";
    std::cout << "Nuclear Radius     : " << std::setprecision(3) << nuc.radius_fm() << " fm\n";
    std::cout << "Binding Energy     : " << std::setprecision(2) << nuc.binding_energy_mev() << " MeV\n";
    std::cout << "BE / Nucleon       : " << std::setprecision(3) << nuc.binding_energy_per_nucleon_mev() << " MeV/A\n";
    std::cout << "Half-life          : " << std::setprecision(0) << nuc.half_life_years << " years (alpha decay)\n";
    std::cout << "Electronic Config  : [Rn] 5f^6 7s^2\n\n";

    std::ofstream out("pu239_all_orbitals.csv");
    out << "x,y,z,density,phase,subshell,n,l,m,electrons,z_eff\n";

    int total_points = 0;
    const int points_per_subshell = 2500;

    std::cout << "Sampling all " << shells.size() << " subshells (" << points_per_subshell << " pts each)...\n";
    std::cout << "-----------------------------------------\n";
    for (size_t i = 0; i < shells.size(); ++i) {
        const auto& s = shells[i];
        int m = 0;
        std::cout << "  " << std::setw(4) << s.subshell
                  << " | e- : " << std::setw(2) << s.electrons
                  << " | n=" << s.n << ", l=" << s.l
                  << " | Z_eff ~ " << std::fixed << std::setprecision(2) << s.z_eff << "\n";

        auto points = pu239::sample_orbital_cdf(s, m, points_per_subshell, 1500, static_cast<unsigned int>(42 + i));
        for (const auto& p : points) {
            out << p.x << "," << p.y << "," << p.z << ","
                << p.density << "," << p.phase << "," << p.subshell << ","
                << s.n << "," << s.l << "," << m << ","
                << s.electrons << "," << s.z_eff << "\n";
        }
        total_points += static_cast<int>(points.size());
    }
    out.close();

    std::cout << "\nExported " << total_points << " total points across all 17 subshells to pu239_all_orbitals.csv\n";
    return 0;
}
