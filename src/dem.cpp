#include "dem.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <random>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

using ProfClock = std::chrono::high_resolution_clock;

/// Wall-clock seconds between two time points (all profile intervals use this helper; \c std::chrono only).
inline double elapsed_sec(ProfClock::time_point t0, ProfClock::time_point t1) {
    return std::chrono::duration<double>(t1 - t0).count();
}

} // namespace

static inline double clamp_nonneg(double v) { return v > 0.0 ? v : 0.0; }

void zero_forces(SimState& s) {
    for (size_t i = 0; i < s.particles.size(); ++i) {
        s.force[i] = {0, 0, 0};
    }
}

void add_gravity(SimState& s) {
    const Vec3 g = s.param.g;
    for (size_t i = 0; i < s.particles.size(); ++i) {
        s.force[i] += g * s.particles[i].m;
    }
}

void pair_force_between(const Particle& pi, const Particle& pj, const Vec3& rij, double dij, Vec3& fi, Vec3& fj,
                        double kn, double gamma_n) {
    if (dij <= 1e-15) {
        return;
    }
    const double delta = pi.R + pj.R - dij;
    if (delta <= 0.0) {
        return;
    }
    const Vec3 nij = rij * (1.0 / dij);
    const Vec3 vij = pj.v - pi.v;
    const double vn = dot(vij, nij);
    const double fn = clamp_nonneg(kn * delta - gamma_n * vn);
    const Vec3 fc = nij * fn;
    fi += fc;
    fj -= fc;
}

void pair_contacts_bruteforce(SimState& s, ProfileStats* prof) {
    const int N = static_cast<int>(s.particles.size());
    const double kn = s.param.kn;
    const double gamma_n = s.param.gamma_n;
    std::uint64_t checks = 0;
    std::uint64_t contacts = 0;

    for (int i = 0; i < N; ++i) {
        const Particle& pi = s.particles[static_cast<size_t>(i)];
        for (int j = i + 1; j < N; ++j) {
            ++checks;
            const Particle& pj = s.particles[static_cast<size_t>(j)];
            const Vec3 rij = pj.x - pi.x;
            const double dij = norm(rij);
            if (dij <= 1e-15) {
                continue;
            }
            const double delta = pi.R + pj.R - dij;
            if (delta > 0.0) {
                ++contacts;
            }
            Vec3 fi{};
            Vec3 fj{};
            pair_force_between(pi, pj, rij, dij, fi, fj, kn, gamma_n);
            s.force[static_cast<size_t>(i)] += fi;
            s.force[static_cast<size_t>(j)] += fj;
        }
    }
    if (prof) {
        prof->pair_checks += checks;
        prof->pair_contacts += contacts;
    }
}

void wall_contacts(SimState& s) {
    const double kn = s.param.kn;
    const double gamma_n = s.param.gamma_n;
    const double Lx = s.param.Lx;
    const double Ly = s.param.Ly;
    const double Lz = s.param.Lz;

    for (size_t i = 0; i < s.particles.size(); ++i) {
        Particle& p = s.particles[i];
        // For each wall, use outward normal n and vn = v·n.
        // Left x wall at x=0, n=(+1,0,0)
        if (p.x.x < p.R) {
            const double delta = p.R - p.x.x;
            const Vec3 n{+1, 0, 0};
            const double vn = dot(p.v, n);
            const double fn = clamp_nonneg(kn * delta - gamma_n * vn);
            s.force[i] += n * fn;
        }
        // Right x wall at x=Lx, n=(-1,0,0)
        if (p.x.x > Lx - p.R) {
            const double delta = p.R - (Lx - p.x.x);
            const Vec3 n{-1, 0, 0};
            const double vn = dot(p.v, n);
            const double fn = clamp_nonneg(kn * delta - gamma_n * vn);
            s.force[i] += n * fn;
        }
        // Bottom y wall at y=0, n=(0,+1,0)
        if (p.x.y < p.R) {
            const double delta = p.R - p.x.y;
            const Vec3 n{0, +1, 0};
            const double vn = dot(p.v, n);
            const double fn = clamp_nonneg(kn * delta - gamma_n * vn);
            s.force[i] += n * fn;
        }
        // Top y wall at y=Ly, n=(0,-1,0)
        if (p.x.y > Ly - p.R) {
            const double delta = p.R - (Ly - p.x.y);
            const Vec3 n{0, -1, 0};
            const double vn = dot(p.v, n);
            const double fn = clamp_nonneg(kn * delta - gamma_n * vn);
            s.force[i] += n * fn;
        }
        // Floor z wall at z=0, n=(0,0,+1)
        if (p.x.z < p.R) {
            const double delta = p.R - p.x.z;
            const Vec3 n{0, 0, +1};
            const double vn = dot(p.v, n);
            const double fn = clamp_nonneg(kn * delta - gamma_n * vn);
            s.force[i] += n * fn;
        }
        // Ceiling z wall at z=Lz, n=(0,0,-1)
        if (p.x.z > Lz - p.R) {
            const double delta = p.R - (Lz - p.x.z);
            const Vec3 n{0, 0, -1};
            const double vn = dot(p.v, n);
            const double fn = clamp_nonneg(kn * delta - gamma_n * vn);
            s.force[i] += n * fn;
        }
    }
}

void integrate_semi_implicit_euler(SimState& s) {
    const double dt = s.param.dt;
    for (size_t i = 0; i < s.particles.size(); ++i) {
        Particle& p = s.particles[i];
        const double invm = 1.0 / p.m;
        p.v.x += s.force[i].x * invm * dt;
        p.v.y += s.force[i].y * invm * dt;
        p.v.z += s.force[i].z * invm * dt;
        p.x.x += p.v.x * dt;
        p.x.y += p.v.y * dt;
        p.x.z += p.v.z * dt;
    }
}

void timestep_serial(SimState& s, ProfileStats* prof) {
    const auto t0 = ProfClock::now();
    zero_forces(s);
    const auto t1 = ProfClock::now();
    add_gravity(s);
    const auto t2 = ProfClock::now();
    pair_contacts_bruteforce(s, prof);
    const auto t3 = ProfClock::now();
    wall_contacts(s);
    const auto t4 = ProfClock::now();
    integrate_semi_implicit_euler(s);
    const auto t5 = ProfClock::now();

    if (prof) {
        prof->t_zero = elapsed_sec(t0, t1);
        prof->t_gravity = elapsed_sec(t1, t2);
        prof->t_pairs = elapsed_sec(t2, t3);
        prof->t_walls = elapsed_sec(t3, t4);
        prof->t_integrate = elapsed_sec(t4, t5);
        prof->t_total = elapsed_sec(t0, t5);
    }
}

void timestep_serial_grid(SimState& s, ProfileStats* prof) {
    const auto t0 = ProfClock::now();
    zero_forces(s);
    const auto t1 = ProfClock::now();
    add_gravity(s);
    const auto t2 = ProfClock::now();
    pair_contacts_grid(s, prof);
    const auto t3 = ProfClock::now();
    wall_contacts(s);
    const auto t4 = ProfClock::now();
    integrate_semi_implicit_euler(s);
    const auto t5 = ProfClock::now();

    if (prof) {
        prof->t_zero = elapsed_sec(t0, t1);
        prof->t_gravity = elapsed_sec(t1, t2);
        prof->t_pairs = elapsed_sec(t2, t3);
        prof->t_walls = elapsed_sec(t3, t4);
        prof->t_integrate = elapsed_sec(t4, t5);
        prof->t_total = elapsed_sec(t0, t5);
    }
}

#ifdef _OPENMP
void timestep_parallel(SimState& s, ProfileStats* prof) {
    const int N = static_cast<int>(s.particles.size());
    const double kn = s.param.kn;
    const double gamma_n = s.param.gamma_n;

    const auto t0 = ProfClock::now();

#pragma omp parallel for schedule(static)
    for (int i = 0; i < N; ++i) {
        s.force[static_cast<size_t>(i)] = {0, 0, 0};
    }
    const auto t1 = ProfClock::now();

#pragma omp parallel for schedule(static)
    for (int i = 0; i < N; ++i) {
        s.force[static_cast<size_t>(i)] += s.param.g * s.particles[static_cast<size_t>(i)].m;
    }
    const auto t2 = ProfClock::now();

    std::uint64_t checks = 0;
    std::uint64_t contacts = 0;
    const int nthreads = omp_get_max_threads();
    // Per-thread private force arrays: avoids per-pair atomics on shared s.force[] (less contention),
    // at the cost of O(N * nthreads) extra storage and a reduction pass.
    std::vector<Vec3> f_local(static_cast<size_t>(nthreads) * static_cast<size_t>(N), Vec3{0, 0, 0});

    // Phase 1: parallel pair loop — compute contacts and accumulate into thread-local buffers fl[].
#pragma omp parallel reduction(+ : checks, contacts)
    {
        const int tid = omp_get_thread_num();
        Vec3* const fl = f_local.data() + static_cast<size_t>(tid) * static_cast<size_t>(N);

#pragma omp for schedule(guided)
        for (int i = 0; i < N; ++i) {
            const Particle& pi = s.particles[static_cast<size_t>(i)];
            for (int j = i + 1; j < N; ++j) {
                ++checks;
                const Particle& pj = s.particles[static_cast<size_t>(j)];
                const Vec3 rij = pj.x - pi.x;
                const double dij = norm(rij);
                if (dij > 1e-15) {
                    const double delta = pi.R + pj.R - dij;
                    if (delta > 0.0) {
                        ++contacts;
                    }
                }

                Vec3 fi{};
                Vec3 fj{};
                pair_force_between(pi, pj, rij, dij, fi, fj, kn, gamma_n);
                fl[i] += fi;
                fl[j] += fj;
            }
        }
    }

    // Phase 2: reduction — fold thread-local contributions into the shared force array.
#pragma omp parallel for schedule(static)
    for (int i = 0; i < N; ++i) {
        Vec3 sum = s.force[static_cast<size_t>(i)];
        for (int t = 0; t < nthreads; ++t) {
            sum += f_local[static_cast<size_t>(t) * static_cast<size_t>(N) + static_cast<size_t>(i)];
        }
        s.force[static_cast<size_t>(i)] = sum;
    }
    const auto t3 = ProfClock::now();

#pragma omp parallel for schedule(static)
    for (int i = 0; i < N; ++i) {
        Particle& p = s.particles[static_cast<size_t>(i)];
        const double Lx = s.param.Lx;
        const double Ly = s.param.Ly;
        const double Lz = s.param.Lz;
        Vec3 add{0, 0, 0};
        if (p.x.x < p.R) {
            const double delta = p.R - p.x.x;
            const Vec3 n{+1, 0, 0};
            const double vn = dot(p.v, n);
            const double fn = clamp_nonneg(kn * delta - gamma_n * vn);
            add += n * fn;
        }
        if (p.x.x > Lx - p.R) {
            const double delta = p.R - (Lx - p.x.x);
            const Vec3 n{-1, 0, 0};
            const double vn = dot(p.v, n);
            const double fn = clamp_nonneg(kn * delta - gamma_n * vn);
            add += n * fn;
        }
        if (p.x.y < p.R) {
            const double delta = p.R - p.x.y;
            const Vec3 n{0, +1, 0};
            const double vn = dot(p.v, n);
            const double fn = clamp_nonneg(kn * delta - gamma_n * vn);
            add += n * fn;
        }
        if (p.x.y > Ly - p.R) {
            const double delta = p.R - (Ly - p.x.y);
            const Vec3 n{0, -1, 0};
            const double vn = dot(p.v, n);
            const double fn = clamp_nonneg(kn * delta - gamma_n * vn);
            add += n * fn;
        }
        if (p.x.z < p.R) {
            const double delta = p.R - p.x.z;
            const Vec3 n{0, 0, +1};
            const double vn = dot(p.v, n);
            const double fn = clamp_nonneg(kn * delta - gamma_n * vn);
            add += n * fn;
        }
        if (p.x.z > Lz - p.R) {
            const double delta = p.R - (Lz - p.x.z);
            const Vec3 n{0, 0, -1};
            const double vn = dot(p.v, n);
            const double fn = clamp_nonneg(kn * delta - gamma_n * vn);
            add += n * fn;
        }
        s.force[static_cast<size_t>(i)].x += add.x;
        s.force[static_cast<size_t>(i)].y += add.y;
        s.force[static_cast<size_t>(i)].z += add.z;
    }
    const auto t4 = ProfClock::now();

#pragma omp parallel for schedule(static)
    for (int i = 0; i < N; ++i) {
        Particle& p = s.particles[static_cast<size_t>(i)];
        const double dt = s.param.dt;
        const double invm = 1.0 / p.m;
        p.v.x += s.force[static_cast<size_t>(i)].x * invm * dt;
        p.v.y += s.force[static_cast<size_t>(i)].y * invm * dt;
        p.v.z += s.force[static_cast<size_t>(i)].z * invm * dt;
        p.x.x += p.v.x * dt;
        p.x.y += p.v.y * dt;
        p.x.z += p.v.z * dt;
    }
    const auto t5 = ProfClock::now();

    if (prof) {
        prof->t_zero = elapsed_sec(t0, t1);
        prof->t_gravity = elapsed_sec(t1, t2);
        prof->t_pairs = elapsed_sec(t2, t3);
        prof->t_walls = elapsed_sec(t3, t4);
        prof->t_integrate = elapsed_sec(t4, t5);
        prof->t_total = elapsed_sec(t0, t5);
        prof->pair_checks += checks;
        prof->pair_contacts += contacts;
    }
}
#endif

double kinetic_energy(const SimState& s) {
    double ke = 0.0;
    for (const auto& p : s.particles) {
        ke += 0.5 * p.m * (p.v.x * p.v.x + p.v.y * p.v.y + p.v.z * p.v.z);
    }
    return ke;
}

double max_speed(const SimState& s) {
    double m = 0.0;
    for (const auto& p : s.particles) {
        const double sp = std::sqrt(p.v.x * p.v.x + p.v.y * p.v.y + p.v.z * p.v.z);
        m = std::max(m, sp);
    }
    return m;
}

int count_overlapping_pairs(const SimState& s) {
    const int N = static_cast<int>(s.particles.size());
    int c = 0;
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            Vec3 rij = s.particles[static_cast<size_t>(j)].x - s.particles[static_cast<size_t>(i)].x;
            const double dij = norm(rij);
            const double delta =
                s.particles[static_cast<size_t>(i)].R + s.particles[static_cast<size_t>(j)].R - dij;
            if (delta > 0.0) {
                ++c;
            }
        }
    }
    return c;
}

void initialize_free_fall(SimState& s, double z0) {
    s.particles.resize(1);
    s.force.resize(1);
    s.particles[0] = {};
    s.particles[0].x = {0.5 * s.param.Lx, 0.5 * s.param.Ly, z0};
    s.particles[0].v = {0, 0, 0};
    s.particles[0].m = 1.0;
    s.particles[0].R = 0.02;
}

void initialize_constant_velocity(SimState& s, Vec3 v0) {
    s.particles.resize(1);
    s.force.resize(1);
    s.particles[0] = {};
    s.particles[0].x = {0.1 * s.param.Lx, 0.1 * s.param.Ly, 0.5 * s.param.Lz};
    s.particles[0].v = v0;
    s.particles[0].m = 1.0;
    s.particles[0].R = 0.02;
}

void initialize_bounce(SimState& s, double z0) {
    initialize_free_fall(s, z0);
}

void initialize_random_cloud(SimState& s, int N, std::uint64_t seed) {
    s.particles.resize(static_cast<size_t>(N));
    s.force.resize(static_cast<size_t>(N));
    const double R = 0.02;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> ux(R, s.param.Lx - R);
    std::uniform_real_distribution<double> uy(R, s.param.Ly - R);
    std::uniform_real_distribution<double> uz(R, s.param.Lz - R);
    const double m = 1.0;
    for (int i = 0; i < N; ++i) {
        s.particles[static_cast<size_t>(i)] = {};
        s.particles[static_cast<size_t>(i)].x = {ux(rng), uy(rng), uz(rng)};
        s.particles[static_cast<size_t>(i)].v = {0, 0, 0};
        s.particles[static_cast<size_t>(i)].m = m;
        s.particles[static_cast<size_t>(i)].R = R;
    }
}

bool write_csv_two_cols(const std::string& path, const std::vector<double>& a, const std::vector<double>& b,
                        const char* h1, const char* h2) {
    std::ofstream out(path);
    if (!out) {
        return false;
    }
    out << h1 << "," << h2 << "\n";
    const size_t n = std::min(a.size(), b.size());
    out << std::scientific << std::setprecision(17);
    for (size_t i = 0; i < n; ++i) {
        out << a[i] << "," << b[i] << "\n";
    }
    return true;
}
