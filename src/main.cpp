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

    std::cout << "Subshell Breakdown (with Z_eff):\n";
    std::cout << "-----------------------------------------\n";
    for (const auto& s : shells) {
        std::cout << "  " << std::setw(4) << s.subshell
                  << " | e- : " << std::setw(2) << s.electrons
                  << " | l = " << s.l
                  << " | Z_eff ~ " << std::fixed << std::setprecision(2) << s.z_eff << "\n";
    }

    // Sample the valence 5f orbital (m = 0) using exact separable CDF sampling
    pu239::ShellInfo valence_5f{5, "5f", 3, 6, 15.2};
    std::cout << "\nSampling 10,000 points for valence 5f (m=0) orbital...\n";
    auto points = pu239::sample_orbital_cdf(valence_5f, 0, 10000);

    std::ofstream out("pu239_5f_orbital.csv");
    out << "x,y,z,density,phase,subshell\n";
    for (const auto& p : points) {
        out << p.x << "," << p.y << "," << p.z << ","
            << p.density << "," << p.phase << "," << p.subshell << "\n";
    }
    out.close();

    std::cout << "Exported 3D point cloud to pu239_5f_orbital.csv\n";
    return 0;
}
