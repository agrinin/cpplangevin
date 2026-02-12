// gaussian_beam.h
#ifndef GAUSSIAN_BEAM_H
#define GAUSSIAN_BEAM_H

#include <Eigen/Dense>
#include <complex>
#include "parameters.h"

class GaussTEM00 {
public: // Moved public here, to fix setE0 access and for logical grouping.
    GaussTEM00(double wx0, double wy0, double zRx, double zRy, double E0,
        const Eigen::Vector3d& k_unitvector, double k_ampl,
        double phi_pol, double psi,
        const Eigen::Vector3d& r0);

    void setR0(const Eigen::Vector3d& new_r0) { r0 = new_r0; }
    void setE0(double new_E0) { E0 = new_E0; } // Made public and removed duplicate.


    // Evaluate E field
    Eigen::Vector3cd evalfield(const Eigen::Vector3d& r) const;
    // Evaluate B field (public so CombinedBeamField can call it)
    Eigen::Vector3cd evalB(const Eigen::Vector3d& r) const;

    // Forces
    Eigen::Vector3d Fgrad(const Eigen::Vector3d& r) const;
    Eigen::Vector3d Fscatt(const Eigen::Vector3d& r) const;

    double getKAmpl() const { return k_ampl; }

private:
    // Poynting vector
    Eigen::Vector3d evalS(const Eigen::Vector3d& r) const;

    double wX(double zp) const;
    double wY(double zp) const;
    double gouyX(double zp) const;
    double gouyY(double zp) const;

    double wx0, wy0, zRx, zRy, E0, k_ampl, psi;
    Eigen::Vector3d k_unitvector, u, v, r0, polarization;
};

class CombinedBeamField {
public:
    CombinedBeamField(GaussTEM00& beam1, GaussTEM00& beam2);

    // Combined E field
    Eigen::Vector3cd evalfield(const Eigen::Vector3d& r) const;

    // Combined gradient & scattering
    Eigen::Vector3d Fgrad(const Eigen::Vector3d& r) const;
    Eigen::Vector3d Fscatt(const Eigen::Vector3d& r) const;


private:
    // We sum B from each beam
    Eigen::Vector3cd evalB(const Eigen::Vector3d& r) const;
    Eigen::Vector3d  evalS(const Eigen::Vector3d& r) const;

    GaussTEM00& beam1;
    GaussTEM00& beam2;
};

#endif // GAUSSIAN_BEAM_H