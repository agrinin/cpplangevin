// particle.cpp
#include "particle.h"
#include "parameters.h"
#include <iostream>

// Constructor for single GaussTEM00
Particle::Particle(const Eigen::Vector3d& initial_position,
    const Eigen::Vector3d& initial_velocity,
    GaussTEM00& beam)
    : position(initial_position),
    velocity(initial_velocity),
    beam_variant(std::ref(beam)),
    generator(std::random_device{}()),
    normal_dist(0.0, 1.0)
{
}

// Constructor for combined beams
Particle::Particle(const Eigen::Vector3d& initial_position,
    const Eigen::Vector3d& initial_velocity,
    CombinedBeamField& combinedBeam)
    : position(initial_position),
    velocity(initial_velocity),
    beam_variant(std::ref(combinedBeam)),
    generator(std::random_device{}()),
    normal_dist(0.0, 1.0)
{
}

Eigen::Vector3d Particle::computeAcceleration() const {
    Eigen::Vector3d F_grad, F_scatt;
    if (std::holds_alternative<std::reference_wrapper<GaussTEM00>>(beam_variant)) {
        auto& b = std::get<std::reference_wrapper<GaussTEM00>>(beam_variant).get();
        F_grad = b.Fgrad(position);
        F_scatt = b.Fscatt(position);
    } else {
        auto& cb = std::get<std::reference_wrapper<CombinedBeamField>>(beam_variant).get();
        F_grad = cb.Fgrad(position);
        F_scatt = cb.Fscatt(position);
    }
    Eigen::Vector3d netF = F_grad + F_scatt;
    return (netF / M) - (Gamma_tot * velocity);
}

Eigen::Matrix3d Particle::computeDiffusion() const {
    Eigen::Matrix3d D = Eigen::Matrix3d::Zero();
    D.diagonal() << A, A, A;
    return D;
}

// Euler-Maruyama integrator - O(dt^0.5) convergence for SDEs
void Particle::updateEulerMaruyama(double dt) {
    Eigen::Vector3d dW;
    for (int i = 0; i < 3; ++i) {
        dW[i] = std::sqrt(dt) * normal_dist(generator);
    }

    position += velocity * dt;
    velocity += computeAcceleration() * dt + computeDiffusion() * dW;
}

// Runge-Kutta 1.5 integrator - O(dt^1.5) convergence for SDEs
// More accurate but ~3x slower than Euler-Maruyama
void Particle::updateRK15(double dt) {
    Eigen::Vector3d dW, dW_half;
    for (int i = 0; i < 3; ++i) {
        dW[i] = std::sqrt(dt) * normal_dist(generator);
        dW_half[i] = dW[i] / std::sqrt(2.0);
    }

    // Save current state
    Eigen::Vector3d pos_0 = position;
    Eigen::Vector3d vel_0 = velocity;
    Eigen::Matrix3d diffusion = computeDiffusion();

    // Stage 1: Evaluate at current point
    Eigen::Vector3d a1 = computeAcceleration();
    Eigen::Vector3d k1 = a1 * dt + diffusion * dW;

    // Stage 2: Evaluate at midpoint
    velocity = vel_0 + a1 * (dt / 2.0) + diffusion * dW_half;
    Eigen::Vector3d a2 = computeAcceleration();
    Eigen::Vector3d k2 = a2 * dt + diffusion * dW_half;

    // Stage 3: Evaluate with full step but corrected noise
    velocity = vel_0 + a2 * dt + diffusion * (std::sqrt(2.0) * dW_half);
    Eigen::Vector3d a3 = computeAcceleration();
    Eigen::Vector3d k3 = a3 * dt + diffusion * (dW - std::sqrt(2.0) * dW_half);

    // Final update with weighted average
    position = pos_0 + vel_0 * dt;
    velocity = vel_0 + (k1 / 6.0) + (2.0 * k2 / 3.0) + (k3 / 6.0);
}