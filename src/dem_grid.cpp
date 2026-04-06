// Neighbour grid (cell-linked list) for O(N) average pair candidacy — bonus extension.
#include "dem.hpp"
#include <cmath>
#include <vector>

static inline int index3(int ix, int iy, int iz, int nx, int ny) { return ix + nx * (iy + ny * iz); }

void pair_contacts_grid(SimState& s, ProfileStats* prof) {
    const int N = static_cast<int>(s.particles.size());
    if (N <= 1) {
        return;
    }

    double Rmax = 0.0;
    for (const auto& p : s.particles) {
        Rmax = std::max(Rmax, p.R);
    }
    const double cell_size = 2.0 * Rmax * 1.01;
    const int nx = std::max(1, static_cast<int>(std::ceil(s.param.Lx / cell_size)));
    const int ny = std::max(1, static_cast<int>(std::ceil(s.param.Ly / cell_size)));
    const int nz = std::max(1, static_cast<int>(std::ceil(s.param.Lz / cell_size)));
    const int ncells = nx * ny * nz;

    std::vector<int> head(static_cast<size_t>(ncells), -1);
    std::vector<int> next(static_cast<size_t>(N));

    for (int i = 0; i < N; ++i) {
        const auto& p = s.particles[static_cast<size_t>(i)];
        int ix = static_cast<int>(p.x.x / cell_size);
        int iy = static_cast<int>(p.x.y / cell_size);
        int iz = static_cast<int>(p.x.z / cell_size);
        ix = std::max(0, std::min(nx - 1, ix));
        iy = std::max(0, std::min(ny - 1, iy));
        iz = std::max(0, std::min(nz - 1, iz));
        const int cid = index3(ix, iy, iz, nx, ny);
        next[static_cast<size_t>(i)] = head[static_cast<size_t>(cid)];
        head[static_cast<size_t>(cid)] = i;
    }

    const double kn = s.param.kn;
    const double gamma_n = s.param.gamma_n;
    std::uint64_t checks = 0;
    std::uint64_t contacts = 0;

    for (int i = 0; i < N; ++i) {
        const auto& pi = s.particles[static_cast<size_t>(i)];
        int ix = static_cast<int>(pi.x.x / cell_size);
        int iy = static_cast<int>(pi.x.y / cell_size);
        int iz = static_cast<int>(pi.x.z / cell_size);
        ix = std::max(0, std::min(nx - 1, ix));
        iy = std::max(0, std::min(ny - 1, iy));
        iz = std::max(0, std::min(nz - 1, iz));

        for (int ddx = -1; ddx <= 1; ++ddx) {
            for (int ddy = -1; ddy <= 1; ++ddy) {
                for (int ddz = -1; ddz <= 1; ++ddz) {
                    const int nix = ix + ddx;
                    const int niy = iy + ddy;
                    const int niz = iz + ddz;
                    if (nix < 0 || niy < 0 || niz < 0 || nix >= nx || niy >= ny || niz >= nz) {
                        continue;
                    }
                    const int cid = index3(nix, niy, niz, nx, ny);
                    int j = head[static_cast<size_t>(cid)];
                    while (j != -1) {
                        if (j > i) {
                            ++checks;
                            const Particle& pi = s.particles[static_cast<size_t>(i)];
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
                            s.force[static_cast<size_t>(i)] += fi;
                            s.force[static_cast<size_t>(j)] += fj;
                        }
                        j = next[static_cast<size_t>(j)];
                    }
                }
            }
        }
    }

    if (prof) {
        prof->pair_checks += checks;
        prof->pair_contacts += contacts;
    }
}
