// particle.h
#ifndef PARTICLE_H
#define PARTICLE_H

#include <Eigen/Dense>
#include <random>
#include <variant>
#include <functional>

#include "gaussian_beam.h"

/**
 * @brief Particle class for Langevin dynamics in optical trap
 * 
 * Implements both Euler-Maruyama and Runge-Kutta 1.5 integrators
 * for stochastic differential equations.
 */
class Particle {
public:
    // Constructors
    Particle(const Eigen::Vector3d& initial_position,
        const Eigen::Vector3d& initial_velocity,
        GaussTEM00& beam);

    Particle(const Eigen::Vector3d& initial_position,
        const Eigen::Vector3d& initial_velocity,
        CombinedBeamField& combinedBeam);

    // Getters
    Eigen::Vector3d getPosition() const { return position; }
    Eigen::Vector3d getVelocity() const { return velocity; }

    // Integration methods
    void updateEulerMaruyama(double dt);  // O(dt^0.5) for SDEs
    void updateRK15(double dt);           // O(dt^1.5) for SDEs

private:
    Eigen::Vector3d computeAcceleration() const;
    Eigen::Matrix3d computeDiffusion() const;

    Eigen::Vector3d position;
    Eigen::Vector3d velocity;
    std::variant<std::reference_wrapper<GaussTEM00>, 
                 std::reference_wrapper<CombinedBeamField>> beam_variant;
    std::default_random_engine generator;
    std::normal_distribution<double> normal_dist;
};

#endif // PARTICLE_H