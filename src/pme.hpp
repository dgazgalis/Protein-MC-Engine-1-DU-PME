// pme.hpp: smooth particle-mesh Ewald in OpenMM's exact conventions (from TE1):
// cardinal B-spline weights and moduli (with OpenMM's < 1e-7 repair), influence function I,
// mesh kernel G, stencils, spreading, reciprocal energy, potential phi, charge_unit and pair_unit.
#pragma once

#include <array>
#include <complex>
#include <vector>

#include "common.hpp"

namespace dupme {

void bspline_weights(double fraction, int order, double* w);
std::vector<double> bspline_moduli(int points, int order);

struct Stencil {
    int base[3];
    double w[3][kMaxOrder];
};

struct MeshCharge {
    Stencil s;
    double q;
};

class Mesh {
public:
    Mesh(Vec3 box, std::array<int, 3> points, double alpha, int order);

    int order() const { return order_; }
    const std::array<int, 3>& points() const { return K_; }
    size_t size() const { return size_; }
    Vec3 box() const { return box_; }
    double alpha() const { return alpha_; }
    const std::vector<double>& kernel() const { return kernel_; }

    Stencil stencil(Vec3 x) const;
    void deposit(const Stencil& s, double q, std::vector<double>& Q) const;
    std::vector<double> spread(const std::vector<Vec3>& pos, const std::vector<double>& q) const;

    double energy(const std::vector<double>& Q) const;
    void potential(const std::vector<double>& Q, std::vector<double>& phi) const;

    double charge_unit(const Stencil& s, const std::vector<double>& phi) const;
    double pair_unit(const Stencil& a, const Stencil& b) const;
    double pair_unit_direct(const Stencil& a, const Stencil& b) const;

    void forward(const std::vector<double>& Q) const;
    double spectral_sum() const;

private:
    Vec3 box_;
    std::array<int, 3> K_;
    double alpha_;
    int order_;
    size_t size_, half_size_;
    int kzh_;
    std::vector<double> influence_half_;
    std::vector<double> kernel_;
    mutable std::vector<std::complex<double>> spec_;
};

}  // namespace dupme
