# plutonium-239-cpp

A modern **C++17** simulator for the **Plutonium-239 (²³⁹Pu)** atom, modeling both its **nuclear structure** and **multi-shell quantum electronic orbitals**.

## Nuclear Structure (²³⁹Pu)
- **Protons (Z):** 94
- **Neutrons (N):** 145
- **Mass Number (A):** 239
- **Electronic Configuration:** `[Rn] 5f⁶ 7s²` (shells: 2, 8, 18, 32, 24, 8, 2)
- **Radius Model:** $R = r_0 A^{1/3}$ ($r_0 = 1.2\text{ fm}$)
- **Binding Energy:** Semi-Empirical Mass Formula (Bethe–Weizsäcker)

## Quantum Sampling Engine
- Associated Laguerre polynomials $L_{n-l-1}^{2l+1}(\rho)$ for radial wavefunctions $R_{n,l}(r)$
- Associated Legendre polynomials $P_l^m(\cos\theta)$ for polar distributions
- **Separable CDF inverse sampling** in spherical coordinates $(r, \theta, \phi)$
- Exports `(x, y, z, density, phase, subshell)` to `pu239_5f_orbital.csv`

## Build & Run
```bash
cmake -B build
cmake --build build
./build/pu239_sim
```
