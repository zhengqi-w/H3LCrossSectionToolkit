#ifndef ALICE_INCLUDE_H
#define ALICE_INCLUDE_H

// include.h
// 常用物理常量与基本函数头文件
// GitHub Copilot

#include <cmath>
#include <array>

namespace Physics {

// 光速 cm/ps
constexpr double c_cm_per_ps = 0.0299792458; // exact

namespace He3PID {

constexpr double mass_helion_GeV = 2.80839160743;
constexpr int charge_helion = 2;
constexpr std::array<double, 5> bb_parameters_default = {-321.34, 0.6539, 1.591, 0.8225, 2.363};
constexpr std::array<double, 5> bb_parameters_reference_shifted = {-449.90, 1.1210, 1.9451, 0.7336, 2.0896};
constexpr double tpc_relative_resolution = 0.09;

constexpr std::array<double, 3> its_signal_parameters = {2.3512, 1.8035, 5.1436};
constexpr std::array<double, 3> its_resolution_parameters = {0.0874, -1.8280, 0.5064};

inline double BetheBlochAlephBg(double bg, const double *p) {
    const double absBg = std::abs(bg);
    if (absBg <= 0.0) return 0.0;
    const double beta = absBg / std::sqrt(1.0 + bg * bg);
    const double aa = std::pow(beta, p[3]);
    const double bb = std::log(p[2] + std::pow(1.0 / absBg, p[4]));
    return (p[1] - aa - bb) * p[0] / aa;
}

inline double BetheBlochAlephRigidity(double rigidity, const double *p) {
    return BetheBlochAlephBg(charge_helion * rigidity / mass_helion_GeV, p);
}

inline double ITSSignal(double momentum) {
    const double bg = std::abs(momentum) / mass_helion_GeV;
    if (bg <= 0.0) return 0.0;
    return its_signal_parameters[0] / std::pow(bg, its_signal_parameters[1]) + its_signal_parameters[2];
}

inline double ITSRelativeResolution(double momentum) {
    const double bg = std::abs(momentum) / mass_helion_GeV;
    return its_resolution_parameters[0] *
           std::erf((bg - its_resolution_parameters[1]) / its_resolution_parameters[2]);
}

inline double ITSSigma(double momentum) {
    return ITSSignal(momentum) * ITSRelativeResolution(momentum);
}

inline double ITSNsigma(double avgItsClusterSizeCosLambda, double momentum) {
    const double sigma = ITSSigma(momentum);
    if (sigma <= 0.0) return 999.0;
    return (avgItsClusterSizeCosLambda - ITSSignal(momentum)) / sigma;
}

inline double AvgITSClusterSize(unsigned long long packed) {
    unsigned int nClusters = 0;
    unsigned int sum = 0;
    for (int i = 0; i < 7; ++i) {
        const unsigned int size = static_cast<unsigned int>((packed >> (4 * i)) & 0xFULL);
        if (size > 0) {
            ++nClusters;
            sum += size;
        }
    }
    if (nClusters == 0) return 0.0;
    return static_cast<double>(sum) / static_cast<double>(nClusters);
}

} // namespace He3PID

namespace ITSClusterSelection {

constexpr std::array<double, 7> layer_radii_cm = {2.34, 3.15, 3.93, 19.62, 24.56, 34.39, 39.34};

inline bool HasCluster(unsigned long long packed, int layer)
{
    if (layer < 0 || layer >= static_cast<int>(layer_radii_cm.size())) return false;
    const unsigned int size = static_cast<unsigned int>((packed >> (4 * layer)) & 0xFULL);
    return size > 0;
}

// layerMode:
//   0 = all outer layers required, no inner layers allowed
//   1 = all outer layers required, inner layers ignored
//   2 = at least one outer layer required, no inner layers allowed
//   3 = at least one outer layer required, inner layers ignored
inline bool PassTrack(unsigned long long packed, double decayRadiusCm, double toleranceCm, int layerMode)
{
    const bool requireNoInner = (layerMode == 0 || layerMode == 2);
    const bool requireAllOuter = (layerMode == 0 || layerMode == 1);
    bool hasAnyOuter = false;
    for (int il = 0; il < static_cast<int>(layer_radii_cm.size()); ++il) {
        const double layerR = layer_radii_cm[static_cast<size_t>(il)];
        const bool has = HasCluster(packed, il);
        if (requireNoInner && layerR < decayRadiusCm - toleranceCm && has) {
            return false;
        }
        if (layerR > decayRadiusCm + toleranceCm) {
            if (requireAllOuter && !has) return false;
            if (has) hasAnyOuter = true;
        }
    }
    return requireAllOuter ? true : hasAnyOuter;
}

// daughterMode:
//   0 = both He3 and pion must pass
//   1 = He3 only
//   2 = pion only
//   3 = either He3 or pion
inline bool PassCandidate(unsigned long long hePacked,
                          unsigned long long piPacked,
                          double decayRadiusCm,
                          double toleranceCm,
                          int layerMode,
                          int daughterMode)
{
    const bool hePass = PassTrack(hePacked, decayRadiusCm, toleranceCm, layerMode);
    const bool piPass = PassTrack(piPacked, decayRadiusCm, toleranceCm, layerMode);
    if (daughterMode == 1) return hePass;
    if (daughterMode == 2) return piPass;
    if (daughterMode == 3) return hePass || piPass;
    return hePass && piPass;
}

} // namespace ITSClusterSelection

// 基本常量（SI / 精确值或CODATA近似值）
constexpr double pi        = 3.14159265358979323846;
constexpr double c_light   = 299792458.0;                 // m/s (exact)
constexpr double h_planck  = 6.62607015e-34;              // J s (exact)
constexpr double hbar      = h_planck / (2.0 * pi);       // J s
constexpr double k_B      = 1.380649e-23;                 // J/K (exact)
constexpr double e_charge = 1.602176634e-19;              // C (exact)

// 单位换算
constexpr double eV_to_J   = e_charge;                    // 1 eV = 1.602...e-19 J
constexpr double MeV_to_J  = 1.0e6 * eV_to_J;             // 1 MeV in J
constexpr double J_to_MeV  = 1.0 / MeV_to_J;
constexpr double u_kg      = 1.66053906660e-27;           // atomic mass unit in kg (CODATA)
constexpr double MeV_c2_to_kg = MeV_to_J / (c_light * c_light); // 1 MeV/c^2 in kg (~1.78266e-30 kg)
constexpr double kg_to_MeV_c2 = 1.0 / MeV_c2_to_kg;

// 常用粒子质量（以公斤为单位；原子质量/近似值）
// 注意：某些值为原子质量（包含电子），若需要核质量请根据电子数做修正。
constexpr double mass_electron_kg = 9.1093837015e-31;      // kg
constexpr double mass_proton_kg   = 1.67262192369e-27;    // kg
constexpr double mass_neutron_kg  = 1.67492749804e-27;    // kg

// 常见轻核（原子质量单位近似值）
constexpr double amu_triton        = 3.01604928199;       // 3H 原子质量 (u)
constexpr double amu_helium3       = 3.01602932265;       // 3He 原子质量 (u)
constexpr double amu_deuteron      = 2.013553212745;      // 2H 原子质量 (u), 近似
constexpr double amu_alpha         = 4.00260325413;       // 4He 原子质量 (u)

// 将上面的原子质量转换为 kg（包含电子）
constexpr double mass_triton_kg  = amu_triton  * u_kg;
constexpr double mass_helium3_kg = amu_helium3 * u_kg;
constexpr double mass_deuteron_kg= amu_deuteron * u_kg;
constexpr double mass_alpha_kg   = amu_alpha    * u_kg;

// 以能量单位 (MeV/c^2) 表示
constexpr double mass_electron_MeV = mass_electron_kg * kg_to_MeV_c2;
constexpr double mass_proton_MeV   = mass_proton_kg   * kg_to_MeV_c2;
constexpr double mass_neutron_MeV  = mass_neutron_kg  * kg_to_MeV_c2;
constexpr double mass_triton_MeV   = mass_triton_kg   * kg_to_MeV_c2;
constexpr double mass_helium3_MeV  = mass_helium3_kg  * kg_to_MeV_c2;
constexpr double mass_deuteron_MeV = mass_deuteron_kg * kg_to_MeV_c2;
constexpr double mass_alpha_MeV    = mass_alpha_kg    * kg_to_MeV_c2;

// 简单的四矢量结构（自然单位可选）
struct LorentzVector {
    double t; // energy (or E/c)
    double x;
    double y;
    double z;
    LorentzVector() : t(0), x(0), y(0), z(0) {}
    LorentzVector(double Et, double px, double py, double pz) : t(Et), x(px), y(py), z(pz) {}
};

// 常用函数（内联实现，便于直接包含使用）

// 单位换算简便函数
inline constexpr double MeV_to_Joule(double MeV) { return MeV * MeV_to_J; }
inline constexpr double Joule_to_MeV(double J)   { return J * J_to_MeV; }
inline constexpr double u_to_kg(double u)         { return u * u_kg; }
inline constexpr double kg_to_u(double kg)        { return kg / u_kg; }
inline constexpr double MeV_c2_to_kg_f(double MeV_c2) { return MeV_c2 * MeV_c2_to_kg; }

// 经典与相对论能量/动量转换（有单位时请注意 E 为 J or MeV 的一致）
inline double kinetic_energy_nonrel(double mass_kg, double p_mag) {
    // p_mag in kg*m/s, returns kinetic energy in J (non-relativistic)
    return p_mag * p_mag / (2.0 * mass_kg);
}
inline double momentum_from_ke_nonrel(double mass_kg, double KE_J) {
    return std::sqrt(2.0 * mass_kg * KE_J);
}

// 相对论性能量与动量（质量以 kg, momentum 以 kg*m/s, energy 以 J）
inline double energy_rel_from_p(double mass_kg, double p_mag) {
    return std::sqrt((mass_kg * c_light * c_light) * (mass_kg * c_light * c_light) + p_mag * p_mag * c_light * c_light);
}
inline double momentum_mag_from_E(double mass_kg, double E_J) {
    double m2c4 = (mass_kg * c_light * c_light) * (mass_kg * c_light * c_light);
    double pc = std::sqrt(std::max(0.0, E_J * E_J - m2c4));
    return pc / c_light;
}

// 速度参数 beta, gamma given momentum or energy
inline double beta_from_p(double mass_kg, double p_mag) {
    double E = energy_rel_from_p(mass_kg, p_mag);
    return (p_mag * c_light) / E;
}
inline double gamma_from_beta(double beta) {
    return 1.0 / std::sqrt(1.0 - beta * beta);
}

// 四矢量不变量（使用 E in J, p in kg*m/s）
// 计算不变量质量（返回质量 in kg）
inline double invariant_mass_kg(const LorentzVector& a, const LorentzVector& b) {
    // t = E (J), x,y,z = px,py,pz (kg*m/s)
    double E = a.t + b.t;
    double px = a.x + b.x;
    double py = a.y + b.y;
    double pz = a.z + b.z;
    double p2 = px*px + py*py + pz*pz;
    double m2c4 = E*E - (p2 * c_light * c_light);
    if (m2c4 <= 0.0) return 0.0;
    return std::sqrt(m2c4) / (c_light * c_light);
}

// 快速计算转动质量（transverse mass）给 E, px, py (J, kg*m/s)
inline double transverse_mass_kg(double E, double px, double py) {
    double pt2 = px*px + py*py;
    double m2c4 = E*E - pt2 * c_light * c_light;
    if (m2c4 <= 0.0) return 0.0;
    return std::sqrt(m2c4) / (c_light * c_light);
}

} // namespace Physics

#endif // ALICE_INCLUDE_H
