// parameters.h
#ifndef PARAMETERS_H
#define PARAMETERS_H

#include <cmath>
#include <complex>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// Fundamental Constants
const double c = 299792458;
const double eps0 = 8.85e-12;
const double hbar = 1.05e-34;
const double kB = 1.380649e-23;
const double mu_0 = 4 * M_PI * 1e-7;

// Laser Parameters
const double lambda_laser = 1560e-9;
const double k = (2.0 * M_PI) / lambda_laser;
const double omega = 2.0 * M_PI * c / lambda_laser;
const double wx0 = 1.36537e-6;
const double wy0 = 1.46372e-6;
const double zRx = 3.6829e-6;
const double zRy = 3.6829e-6;

// Beam Intensity
const double P0 = 0.4;
const double I0 = 2.0 * P0 / (M_PI * wx0 * wy0);
const double E0 = std::sqrt(2.0 * I0 / (c * eps0));

// Particle Parameters
const double n = 1.4439;      // refractive index
const double R = 170e-9 / 2;  // radius
const double V = (4.0 / 3.0) * M_PI * std::pow(R, 3);
const double rho = 2200;        // density (kg/m^3)
const double M = rho * V;      // mass

// Polarizability
const std::complex<double> alpha =
    3.0 * V * eps0
    * ((n * n - 1.0) / (n * n + 2.0));

const std::complex<double> alpha_comp =
    alpha / (1.0 - std::complex<double>(0, 1)
        * alpha * std::pow(k, 3.0)
        / (6.0 * M_PI * eps0));

const double alpha_p = real(alpha_comp);
const double alpha_pp = imag(alpha_comp);

const double sigma = (std::pow(k, 4) * std::pow(alpha_p, 2)) /
    (6.0 * M_PI * std::pow(eps0, 2));
const double Pdip = sigma * I0;

// Gas Parameters
const double Tgas = 300.0;
const double Pgas = 266.44;
const double Mgas = 28.0 * 1.66054e-27;
const double vrms = std::sqrt(3.0 * kB * Tgas / Mgas);
const double d = 372e-12;
const double l = kB * Tgas /
    (std::sqrt(2.0) * M_PI * d * d * Pgas);
const double eta = Pgas * l *
    std::sqrt(2.0 * Mgas / (kB * Tgas * M_PI));

// Knudsen Number
const double Kn = l / R;
const double cK = 0.31 * Kn / (0.785 + 1.152 * Kn + Kn * Kn);

// Damping
const double Gamma_gas = (6.0 * M_PI * eta * R / M)
    * 0.619 / (0.619 + Kn)
    * (1.0 + cK);

const double Gamma_rad = (2.0 / 5.0) * Pdip /
    (2.0 * M_PI * M * c * c);

const double Gamma_tot = Gamma_rad + Gamma_gas;

// Noise amplitude
const double A = std::sqrt(2.0 * kB * Tgas * Gamma_tot / M);

// Modulation parameter - Added beta here
const double beta = 2.0; // Example value, adjust as needed.

#endif // PARAMETERS_H