// gaussian_beam.cpp - FIXED VERSION with central differences
#include "gaussian_beam.h"
#include <iostream>

// [Constructor code unchanged...]
GaussTEM00::GaussTEM00(double wx0, double wy0, double zRx, double zRy, double E0,
    const Eigen::Vector3d& k_unitvector, double k_ampl, double phi_pol, double psi,
    const Eigen::Vector3d& r0)
    : wx0(wx0), wy0(wy0), zRx(zRx), zRy(zRy), E0(E0), k_ampl(k_ampl), psi(psi),
    k_unitvector(k_unitvector.normalized()), r0(r0) {
    if (k_unitvector.isApprox(Eigen::Vector3d(0, 0, 1))) {
        u = Eigen::Vector3d(1, 0, 0);
        v = Eigen::Vector3d(0, 1, 0);
    } else {
        u = this->k_unitvector.cross(Eigen::Vector3d(0, 0, 1)).normalized();
        v = this->k_unitvector.cross(u).normalized();
    }
    polarization = std::cos(phi_pol) * u + std::sin(phi_pol) * v;
}

double GaussTEM00::wX(double zp) const { return wx0 * std::sqrt(1.0 + (zp / zRx) * (zp / zRx)); }
double GaussTEM00::wY(double zp) const { return wy0 * std::sqrt(1.0 + (zp / zRy) * (zp / zRy)); }
double GaussTEM00::gouyX(double zp) const { return std::atan(zp / zRx); }
double GaussTEM00::gouyY(double zp) const { return std::atan(zp / zRy); }

Eigen::Vector3cd GaussTEM00::evalfield(const Eigen::Vector3d& r) const {
    Eigen::Vector3d r_shifted = r - r0;
    double Xp = r_shifted.dot(u), Yp = r_shifted.dot(v), Zp = r_shifted.dot(k_unitvector);
    double Wx = wX(Zp), Wy = wY(Zp);
    double phase_prop = -k_ampl * Zp;
    double phase_x = -0.5 * (k_ampl * Xp * Xp * Zp) / (Zp * Zp + zRx * zRx);
    double phase_y = -0.5 * (k_ampl * Yp * Yp * Zp) / (Zp * Zp + zRy * zRy);
    double phase_gouy = 0.5 * (gouyX(Zp) + gouyY(Zp));
    std::complex<double> phase_factor = std::polar(1.0, phase_prop + phase_x + phase_y + phase_gouy + psi);
    double amp_factor = E0 * std::sqrt((wx0 * wy0) / (Wx * Wy));
    double exp_envelope = std::exp(-(Xp * Xp) / (Wx * Wx) - (Yp * Yp) / (Wy * Wy));
    return amp_factor * exp_envelope * phase_factor * polarization;
}

// FIXED: Central differences + correct Maxwell equation (omega not k)
Eigen::Vector3cd GaussTEM00::evalB(const Eigen::Vector3d& r) const {
    const double eps = 1e-9;
    Eigen::Vector3cd E_xp = evalfield(r + Eigen::Vector3d(eps, 0, 0));
    Eigen::Vector3cd E_xm = evalfield(r - Eigen::Vector3d(eps, 0, 0));
    Eigen::Vector3cd E_yp = evalfield(r + Eigen::Vector3d(0, eps, 0));
    Eigen::Vector3cd E_ym = evalfield(r - Eigen::Vector3d(0, eps, 0));
    Eigen::Vector3cd E_zp = evalfield(r + Eigen::Vector3d(0, 0, eps));
    Eigen::Vector3cd E_zm = evalfield(r - Eigen::Vector3d(0, 0, eps));
    Eigen::Vector3cd dE_dx = (E_xp - E_xm) / (2.0 * eps);
    Eigen::Vector3cd dE_dy = (E_yp - E_ym) / (2.0 * eps);
    Eigen::Vector3cd dE_dz = (E_zp - E_zm) / (2.0 * eps);
    std::complex<double> inv_iomega = 1.0 / (std::complex<double>(0, 1) * omega);
    return inv_iomega * Eigen::Vector3cd(dE_dy.z() - dE_dz.y(), dE_dz.x() - dE_dx.z(), dE_dx.y() - dE_dy.x());
}

Eigen::Vector3d GaussTEM00::evalS(const Eigen::Vector3d& r) const {
    auto E = evalfield(r); auto B = evalB(r);
    return (1.0 / (2.0 * mu_0)) * (E.cross(B.conjugate())).real();
}

// FIXED: Central differences
Eigen::Vector3d GaussTEM00::Fgrad(const Eigen::Vector3d& r) const {
    const double eps = 1e-9;
    double E2_xp = evalfield(r + Eigen::Vector3d(eps, 0, 0)).squaredNorm();
    double E2_xm = evalfield(r - Eigen::Vector3d(eps, 0, 0)).squaredNorm();
    double E2_yp = evalfield(r + Eigen::Vector3d(0, eps, 0)).squaredNorm();
    double E2_ym = evalfield(r - Eigen::Vector3d(0, eps, 0)).squaredNorm();
    double E2_zp = evalfield(r + Eigen::Vector3d(0, 0, eps)).squaredNorm();
    double E2_zm = evalfield(r - Eigen::Vector3d(0, 0, eps)).squaredNorm();
    return 0.25 * alpha_p * Eigen::Vector3d((E2_xp-E2_xm)/(2.0*eps), (E2_yp-E2_ym)/(2.0*eps), (E2_zp-E2_zm)/(2.0*eps));
}

Eigen::Vector3d GaussTEM00::Fscatt(const Eigen::Vector3d& r) const {
    return -mu_0 * k_ampl * alpha_pp * evalS(r);
}

// CombinedBeamField
CombinedBeamField::CombinedBeamField(GaussTEM00& beam1, GaussTEM00& beam2) : beam1(beam1), beam2(beam2) {}
Eigen::Vector3cd CombinedBeamField::evalfield(const Eigen::Vector3d& r) const { return beam1.evalfield(r) + beam2.evalfield(r); }
Eigen::Vector3cd CombinedBeamField::evalB(const Eigen::Vector3d& r) const { return beam1.evalB(r) + beam2.evalB(r); }
Eigen::Vector3d CombinedBeamField::evalS(const Eigen::Vector3d& r) const {
    auto E = evalfield(r); auto B = evalB(r);
    return (1.0 / (2.0 * mu_0)) * (E.cross(B.conjugate())).real();
}

// FIXED: Central differences
Eigen::Vector3d CombinedBeamField::Fgrad(const Eigen::Vector3d& r) const {
    const double eps = 1e-9;
    double E2_xp = evalfield(r + Eigen::Vector3d(eps, 0, 0)).squaredNorm();
    double E2_xm = evalfield(r - Eigen::Vector3d(eps, 0, 0)).squaredNorm();
    double E2_yp = evalfield(r + Eigen::Vector3d(0, eps, 0)).squaredNorm();
    double E2_ym = evalfield(r - Eigen::Vector3d(0, eps, 0)).squaredNorm();
    double E2_zp = evalfield(r + Eigen::Vector3d(0, 0, eps)).squaredNorm();
    double E2_zm = evalfield(r - Eigen::Vector3d(0, 0, eps)).squaredNorm();
    return 0.25 * alpha_p * Eigen::Vector3d((E2_xp-E2_xm)/(2.0*eps), (E2_yp-E2_ym)/(2.0*eps), (E2_zp-E2_zm)/(2.0*eps));
}

Eigen::Vector3d CombinedBeamField::Fscatt(const Eigen::Vector3d& r) const {
    return -mu_0 * 0.5 * (beam1.getKAmpl() + beam2.getKAmpl()) * alpha_pp * evalS(r);
}