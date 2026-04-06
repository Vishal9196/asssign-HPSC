#pragma once
#include "vec3.hpp"
#include <cstdint>
#include <string>
#include <vector>

struct Particle {
    Vec3 x{};
    Vec3 v{};
    double m{1.0};
    double R{0.05};
};

struct SimParams {
    double Lx{1.0};
    double Ly{1.0};
    double Lz{1.0};
    double kn{5.0e4};
    double gamma_n{2.0};
    Vec3 g{0.0, 0.0, -9.81};
    double dt{1e-5};
};

struct ProfileStats {
    double t_zero{};
    double t_gravity{};
    double t_pairs{};
    double t_walls{};
    double t_integrate{};
    double t_total{};
    std::uint64_t pair_checks{0};
    std::uint64_t pair_contacts{0};
};

struct SimState {
    std::vector<Particle> particles;
    std::vector<Vec3> force;
    SimParams param;
};

/// Normal contact force from precomputed separation \p rij and distance \p dij (avoids duplicate work).
void pair_force_between(const Particle& pi, const Particle& pj, const Vec3& rij, double dij, Vec3& fi, Vec3& fj,
                        double kn, double gamma_n);

void zero_forces(SimState& s);
void add_gravity(SimState& s);
void pair_contacts_bruteforce(SimState& s, ProfileStats* prof = nullptr);
void wall_contacts(SimState& s);
void integrate_semi_implicit_euler(SimState& s);

void timestep_serial(SimState& s, ProfileStats* prof = nullptr);
void timestep_serial_grid(SimState& s, ProfileStats* prof = nullptr);

#ifdef _OPENMP
void timestep_parallel(SimState& s, ProfileStats* prof = nullptr);
#endif

// Neighbour grid (cell-linked list); link dem_grid.cpp for bonus comparison.
void pair_contacts_grid(SimState& s, ProfileStats* prof = nullptr);

// Utilities
double kinetic_energy(const SimState& s);
double max_speed(const SimState& s);
int count_overlapping_pairs(const SimState& s);

void initialize_free_fall(SimState& s, double z0);
void initialize_constant_velocity(SimState& s, Vec3 v0);
void initialize_bounce(SimState& s, double z0);
void initialize_random_cloud(SimState& s, int N, std::uint64_t seed);

bool write_csv_two_cols(const std::string& path, const std::vector<double>& a, const std::vector<double>& b,
                        const char* h1, const char* h2);
