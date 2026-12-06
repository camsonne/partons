/*
 * Check program for the Ioffe-time distribution modules (built with
 * -DPARTONS_BUILD_CHECKS=ON), in particular for the one-loop matching of the
 * reduced pseudo-ITD at non-zero skewness in IoffeTimeDistributionPseudoNLO.
 *
 * Most checks use a toy GPD defined below (registered as "GPDIoffeTimeToy"),
 *
 *   H^u(x, xi) = 20 x (1-x)^3 theta(x) + theta(|x| < xi) D(x/xi),
 *   D(z) = (1 - z^2) [ d1 C_1^{3/2}(z) + d3 C_3^{3/2}(z) ],
 *
 * which is analytic, independent of the scale and has a D-term with the first
 * two Gegenbauer coefficients. The checks are:
 *
 *   1. nu = 0: the matched kernel is 1, pseudo-ITD = light-cone ITD.
 *   2. alpha_s = 0: pseudo-ITD = light-cone ITD at xi != 0.
 *   3. xi -> 0: the skewed kernel goes to the forward one.
 *   4. xi != 0: the module (kernel reduced to one integral, adaptive NumA
 *      integration) against a brute-force evaluation of the defining formula as
 *      written in (u, v) space, with fixed Gauss-Legendre rules.
 *   5. Evolution of the D-term: the dependence of the pseudo-ITD on the matching
 *      scale is -(alpha_s C_F / 2 pi) ln(mu1^2/mu2^2) gamma_n times the light-cone
 *      ITD for a D-term with a single Gegenbauer coefficient d_n, with the
 *      leading-order non-singlet anomalous dimensions gamma_1 = -4/3 and
 *      gamma_3 = -157/60. This is what allows d1 and d3 to be separated in
 *      skewed lattice data.
 *   6. GPDGK16 at xi != 0, t != 0: the module against the convolution in u of
 *      the light-cone ITD computed by IoffeTimeDistributionLightCone.
 *   7. computeManyKinematic (threads) against computeSingleKinematic.
 *   8. Forward limit with GPDGK16, which cannot be evaluated at xi = 0 exactly:
 *      stability of the result for xi -> 0.
 *
 * Exit status: the number of failed checks.
 */

#include <ElementaryUtils/logger/CustomException.h>
#include <partons/BaseObjectRegistry.h>
#include <partons/Partons.h>
#include <partons/ModuleObjectFactory.h>
#include <partons/ServiceObjectRegistry.h>
#include <partons/beans/gpd/GPDType.h>
#include <partons/beans/List.h>
#include <partons/beans/QuarkFlavor.h>
#include <partons/beans/ioffe_time/IoffeTimeDistributionResult.h>
#include <partons/beans/ioffe_time/IoffeTimeKinematic.h>
#include <partons/beans/parton_distribution/GluonDistribution.h>
#include <partons/beans/parton_distribution/PartonDistribution.h>
#include <partons/beans/parton_distribution/QuarkDistribution.h>
#include <partons/modules/gpd/GPDGK16.h>
#include <partons/modules/gpd/GPDModule.h>
#include <partons/modules/ioffe_time/IoffeTimeDistributionLightCone.h>
#include <partons/modules/ioffe_time/IoffeTimeDistributionPseudoNLO.h>
#include <partons/services/IoffeTimeDistributionService.h>

#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

namespace PARTONS {

/// Toy GPD for the checks: valence-like u quark plus a D-term with d1 and d3.
class GPDIoffeTimeToy: public GPDModule {

public:

    static const unsigned int classId;

    GPDIoffeTimeToy(const std::string &className) :
            GPDModule(className), m_forward(1.), m_d1(0.), m_d3(0.) {
        m_MuF2_ref = 4.;
        m_listGPDComputeTypeAvailable.insert(
                std::make_pair(GPDType::H, &GPDModule::computeH));
    }

    virtual ~GPDIoffeTimeToy() {
    }

    virtual GPDIoffeTimeToy* clone() const {
        return new GPDIoffeTimeToy(*this);
    }

    void set(double forward, double d1, double d3) {
        m_forward = forward;
        m_d1 = d1;
        m_d3 = d3;
    }

    double value(double x, double xi) const {

        double result = 0.;

        if (x > 0.) {
            result += m_forward * 20. * x * pow(1. - x, 3);
        }

        if (xi > 0. && fabs(x) < xi) {
            double z = x / xi;
            result += (1. - z * z)
                    * (m_d1 * 3. * z + m_d3 * (35. * z * z * z - 15. * z) / 2.);
        }

        return result;
    }

protected:

    GPDIoffeTimeToy(const GPDIoffeTimeToy &other) :
            GPDModule(other), m_forward(other.m_forward), m_d1(other.m_d1), m_d3(
                    other.m_d3) {
    }

    virtual PartonDistribution computeH() {

        double f = value(m_x, m_xi);
        double fMx = value(-m_x, m_xi);

        QuarkDistribution u(QuarkFlavor::UP, f, f - fMx, f + fMx);
        QuarkDistribution d(QuarkFlavor::DOWN, 0., 0., 0.);

        PartonDistribution result;
        result.setGluonDistribution(GluonDistribution(0.));
        result.addQuarkDistribution(u);
        result.addQuarkDistribution(d);

        return result;
    }

private:

    double m_forward;
    double m_d1;
    double m_d3;
};

const unsigned int GPDIoffeTimeToy::classId =
        BaseObjectRegistry::getInstance()->registerBaseObject(
                new GPDIoffeTimeToy("GPDIoffeTimeToy"));

} /* namespace PARTONS */

namespace {

typedef std::complex<double> cplx;

const double kPi = 3.14159265358979323846;
const double kEulerGamma = 0.57721566490153286;
const double kCF = 4. / 3.;

int g_failures = 0;

void check(const char* label, double err, double tol) {
    std::printf("  %-72s err=%.2e (tol %.0e)  %s\n", label, err, tol,
            err <= tol ? "OK" : "FAIL");
    if (!(err <= tol)) ++g_failures;
}

/// Gauss-Legendre nodes and weights on [a, b] (Newton iteration on P_n).
void gaussLegendre(int n, double a, double b, std::vector<double>& x,
        std::vector<double>& w) {
    x.assign(n, 0.);
    w.assign(n, 0.);
    for (int i = 0; i < n; ++i) {
        double z = cos(kPi * (i + 0.75) / (n + 0.5));
        double pp = 0.;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1., p2 = 0.;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2. * j - 1.) * z * p2 - (j - 1.) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.);
            double dz = p1 / pp;
            z -= dz;
            if (fabs(dz) < 1e-15) break;
        }
        x[i] = 0.5 * (b + a) - 0.5 * (b - a) * z;
        w[i] = (b - a) / ((1. - z * z) * pp * pp);
    }
}

double matchingLog(double z2, double mu2) {
    return log(z2 * mu2) + 2. * kEulerGamma + 1. - log(4.);
}

/// One-loop correction to the kernel of the x-integral, as written in (u, v) space
/// (to be multiplied by -alpha_s C_F / 2 pi): vertex terms delta(u) and delta(v), and box term.
cplx bruteForceCorrection(double x, double nu, double xi, double L) {

    static std::vector<double> s, ws, g, wg;
    if (s.empty()) {
        gaussLegendre(64, 0., 1., s, ws);
        gaussLegendre(40, 0., 1., g, wg);
    }

    const cplx I(0., 1.);
    double w = x * nu;
    double eta = xi * nu;
    cplx full = std::exp(I * w);

    //vertex terms: 2 int_0^1 dv [L (1-v)/v + 2 ln(v)/v] [e^{i(1-v)w} cos(v eta) - e^{iw}], v = s^2
    cplx vertex = 0.;
    for (size_t i = 0; i < s.size(); ++i) {
        double v = s[i] * s[i];
        cplx bracket = std::exp(I * ((1. - v) * w)) * cos(v * eta) - full;
        vertex += ws[i] * 2. * s[i] * 2. * (L * (1. - v) / v + 2. * log(v) / v)
                * bracket;
    }

    //box term: int_0^1 du int_0^{1-u} dv (L - 2) [e^{i(1-u-v)w} cos((u-v) eta) - e^{iw}]
    cplx box = 0.;
    for (size_t i = 0; i < g.size(); ++i) {
        double u = g[i];
        for (size_t j = 0; j < g.size(); ++j) {
            double v = (1. - u) * g[j];
            box += wg[i] * wg[j] * (1. - u) * (L - 2.)
                    * (std::exp(I * ((1. - u - v) * w)) * cos((u - v) * eta)
                            - full);
        }
    }

    return vertex + box;
}

/// Pseudo-ITD of the toy GPD (u quark) by brute force.
cplx bruteForceToy(const PARTONS::GPDIoffeTimeToy* toy, double nu, double z2,
        double xi, double mu2, double alphaS) {

    const cplx I(0., 1.);
    double a = alphaS * kCF / (2. * kPi);
    double L = matchingLog(z2, mu2);

    double edges[4] = { -xi, 0., xi, 1. };
    cplx result = 0.;

    for (int k = 0; k < 3; ++k) {
        std::vector<double> x, wx;
        gaussLegendre(48, edges[k], edges[k + 1], x, wx);
        for (size_t i = 0; i < x.size(); ++i) {
            cplx kernel = std::exp(I * (x[i] * nu))
                    - a * bruteForceCorrection(x[i], nu, xi, L);
            result += wx[i] * toy->value(x[i], xi) * kernel;
        }
    }

    return result;
}

cplx upQuark(const PARTONS::IoffeTimeDistributionResult& r) {
    return r.getQuarkDistribution(PARTONS::GPDType::H, PARTONS::QuarkFlavor::UP);
}

} // namespace

int main(int argc, char** argv) {

    PARTONS::Partons* partons = PARTONS::Partons::getInstance();

    try {

        partons->init(argc, argv);

        PARTONS::ModuleObjectFactory* factory =
                partons->getModuleObjectFactory();
        PARTONS::IoffeTimeDistributionService* service =
                partons->getServiceObjectRegistry()->getIoffeTimeDistributionService();

        PARTONS::List<PARTONS::GPDType> typeH;
        typeH.add(PARTONS::GPDType(PARTONS::GPDType::H));

        const double alphaS = 0.3;
        const double a = alphaS * kCF / (2. * kPi);
        const double z2 = 6.; //GeV^-2, z ~ 0.48 fm
        const double mu2 = 4.;

        //toy model, light-cone and matched modules
        PARTONS::GPDIoffeTimeToy* toy =
                static_cast<PARTONS::GPDIoffeTimeToy*>(factory->newGPDModule(
                        PARTONS::GPDIoffeTimeToy::classId));

        PARTONS::IoffeTimeDistributionModule* lightCone =
                factory->newIoffeTimeDistributionModule(
                        PARTONS::IoffeTimeDistributionLightCone::classId);
        lightCone->setGPDModule(toy);

        PARTONS::IoffeTimeDistributionPseudoNLO* pseudo =
                static_cast<PARTONS::IoffeTimeDistributionPseudoNLO*>(factory->newIoffeTimeDistributionModule(
                        PARTONS::IoffeTimeDistributionPseudoNLO::classId));
        pseudo->setGPDModule(toy);
        pseudo->setAlphaS(alphaS);

        std::printf("Ioffe-time distribution check\n");

        // ---------------------------------------------------------------------
        std::printf("-- 1. nu = 0: pseudo-ITD = light-cone ITD (toy, xi = 0.3) --\n");
        {
            toy->set(1., 0.7, -0.4);
            PARTONS::IoffeTimeKinematic kin(0., z2, 0.3, 0., mu2, mu2);
            cplx p = upQuark(service->computeSingleKinematic(kin, pseudo, typeH));
            cplx l = upQuark(service->computeSingleKinematic(kin, lightCone, typeH));
            std::printf("  pseudo = (%.12f, %.12f), light cone = (%.12f, %.12f)\n",
                    p.real(), p.imag(), l.real(), l.imag());
            check("|pseudo - light cone| at nu = 0", std::abs(p - l), 1e-12);
            check("|Re - 1| (quark number of the toy)", fabs(l.real() - 1.), 1e-8);
        }

        // ---------------------------------------------------------------------
        std::printf("-- 2. alpha_s = 0: pseudo-ITD = light-cone ITD (toy, xi = 0.3, nu = 4) --\n");
        {
            pseudo->setAlphaS(0.);
            PARTONS::IoffeTimeKinematic kin(4., z2, 0.3, 0., mu2, mu2);
            cplx p = upQuark(service->computeSingleKinematic(kin, pseudo, typeH));
            cplx l = upQuark(service->computeSingleKinematic(kin, lightCone, typeH));
            check("|pseudo - light cone| at alpha_s = 0", std::abs(p - l), 1e-12);
            pseudo->setAlphaS(alphaS);
        }

        // ---------------------------------------------------------------------
        std::printf("-- 3. xi -> 0: skewed kernel -> forward kernel (toy without D-term) --\n");
        {
            toy->set(1., 0., 0.);
            double worst = 0.;
            const double nus[] = { 1., 3., 6., 10. };
            for (double nu : nus) {
                cplx p0 = upQuark(
                        service->computeSingleKinematic(
                                PARTONS::IoffeTimeKinematic(nu, z2, 0., 0., mu2, mu2),
                                pseudo, typeH));
                cplx p1 = upQuark(
                        service->computeSingleKinematic(
                                PARTONS::IoffeTimeKinematic(nu, z2, 1e-4, 0., mu2, mu2),
                                pseudo, typeH));
                worst = std::max(worst, std::abs(p1 - p0));
            }
            check("max |pseudo(xi = 1e-4) - pseudo(xi = 0)|", worst, 1e-5);
        }

        // ---------------------------------------------------------------------
        std::printf("-- 4. xi != 0: module vs brute-force (u, v) formula (toy with D-term) --\n");
        {
            toy->set(1., 0.7, -0.4);
            std::printf("  %-4s %-5s  %-25s %-25s %-25s %s\n", "nu", "xi",
                    "light cone (Re, Im)", "pseudo, module (Re, Im)",
                    "pseudo, brute force", "diff");
            double worst = 0.;
            const double nus[] = { 1., 3., 6., 10., 20. };
            const double xis[] = { 0.1, 0.3, 0.6 };
            for (double xi : xis) {
                for (double nu : nus) {
                    PARTONS::IoffeTimeKinematic kin(nu, z2, xi, 0., mu2, mu2);
                    cplx l = upQuark(
                            service->computeSingleKinematic(kin, lightCone, typeH));
                    cplx p = upQuark(
                            service->computeSingleKinematic(kin, pseudo, typeH));
                    cplx b = bruteForceToy(toy, nu, z2, xi, mu2, alphaS);
                    worst = std::max(worst, std::abs(p - b));
                    std::printf("  %-4.3g %-5.3g  %+11.8f %+11.8f   %+11.8f %+11.8f   %+11.8f %+11.8f   %.1e\n",
                            nu, xi, l.real(), l.imag(), p.real(), p.imag(),
                            b.real(), b.imag(), std::abs(p - b));
                }
            }
            check("max |module - brute force|", worst, 1e-5);
        }

        // ---------------------------------------------------------------------
        std::printf("-- 5. evolution of the D-term: d_n runs with gamma_n (toy, D-term only) --\n");
        {
            const double gammas[2] = { -4. / 3., -157. / 60. };
            const char* labels[2] = {
                    "d1 only: max |d pseudo/d ln mu2 / (-a) - gamma_1 ITD|",
                    "d3 only: max |d pseudo/d ln mu2 / (-a) - gamma_3 ITD|" };
            const double mu2a = 2., mu2b = 8.;
            const double nus[] = { 2., 5., 9. };
            const double xis[] = { 0.2, 0.5 };

            for (int n = 0; n < 2; ++n) {
                toy->set(0., n == 0 ? 1. : 0., n == 1 ? 1. : 0.);
                double worst = 0.;
                for (double xi : xis) {
                    for (double nu : nus) {
                        cplx pa = upQuark(
                                service->computeSingleKinematic(
                                        PARTONS::IoffeTimeKinematic(nu, z2, xi, 0., mu2a, mu2a),
                                        pseudo, typeH));
                        cplx pb = upQuark(
                                service->computeSingleKinematic(
                                        PARTONS::IoffeTimeKinematic(nu, z2, xi, 0., mu2b, mu2b),
                                        pseudo, typeH));
                        cplx l = upQuark(
                                service->computeSingleKinematic(
                                        PARTONS::IoffeTimeKinematic(nu, z2, xi, 0., mu2a, mu2a),
                                        lightCone, typeH));
                        cplx slope = (pa - pb) / (-a * log(mu2a / mu2b));
                        worst = std::max(worst, std::abs(slope - gammas[n] * l));
                        std::printf("  d%d  nu=%-3.2g xi=%-4.2g  ITD Im = %+.8f  slope/ITD = %+.6f  (gamma = %+.6f)\n",
                                2 * n + 1, nu, xi, l.imag(),
                                slope.imag() / l.imag(), gammas[n]);
                    }
                }
                check(labels[n], worst, 1e-5);
            }
        }

        // ---------------------------------------------------------------------
        std::printf("-- 6. GPDGK16, xi = 0.2, t = -0.3 GeV2: module vs u-convolution of the light-cone ITD --\n");
        {
            PARTONS::GPDModule* gk = factory->newGPDModule(
                    PARTONS::GPDGK16::classId);

            //separate modules: the toy model is released by the factory once no module refers to it
            lightCone = factory->newIoffeTimeDistributionModule(
                    PARTONS::IoffeTimeDistributionLightCone::classId);
            lightCone->setGPDModule(gk);

            pseudo =
                    static_cast<PARTONS::IoffeTimeDistributionPseudoNLO*>(factory->newIoffeTimeDistributionModule(
                            PARTONS::IoffeTimeDistributionPseudoNLO::classId));
            pseudo->setGPDModule(gk);
            pseudo->setAlphaS(alphaS);

            const double xi = 0.2, t = -0.3;
            const double L = matchingLog(z2, mu2);

            //u = 1 - s^2 handles the logarithm at u -> 1
            std::vector<double> s, ws;
            gaussLegendre(24, 0., 1., s, ws);

            std::printf("  %-4s  %-27s %-27s %-27s %s\n", "nu",
                    "light cone u-d (Re, Im)", "pseudo u-d, module",
                    "pseudo u-d, convolution", "diff");

            double worst = 0.;
            double tModule = 0.;
            const double nus[] = { 2., 5. };

            for (double nu : nus) {

                double eta = xi * nu;

                auto t0 = std::chrono::steady_clock::now();
                PARTONS::IoffeTimeDistributionResult rp =
                        service->computeSingleKinematic(
                                PARTONS::IoffeTimeKinematic(nu, z2, xi, t, mu2, mu2),
                                pseudo, typeH);
                tModule += std::chrono::duration<double>(
                        std::chrono::steady_clock::now() - t0).count();

                PARTONS::IoffeTimeDistributionResult rl =
                        service->computeSingleKinematic(
                                PARTONS::IoffeTimeKinematic(nu, z2, xi, t, mu2, mu2),
                                lightCone, typeH);

                cplx p = rp.getIsovector(PARTONS::GPDType::H);
                cplx l = rl.getIsovector(PARTONS::GPDType::H);

                cplx corr = 0.;
                for (size_t i = 0; i < s.size(); ++i) {
                    double u = 1. - s[i] * s[i];
                    double jac = 2. * s[i];
                    cplx lu = service->computeSingleKinematic(
                            PARTONS::IoffeTimeKinematic(u * nu, z2, xi, t, mu2, mu2),
                            lightCone, typeH).getIsovector(PARTONS::GPDType::H);
                    double arg = (1. - u) * eta;
                    cplx vertex = lu * cos(arg) - l;
                    cplx box = lu * sin(arg) / eta - (1. - u) * l;
                    corr += ws[i] * jac
                            * ((L * 2. * u / (1. - u) + 4. * log(1. - u) / (1. - u))
                                    * vertex + (L - 2.) * box);
                }
                cplx c = l - a * corr;

                worst = std::max(worst, std::abs(p - c));
                std::printf("  %-4.3g  %+12.8f %+12.8f   %+12.8f %+12.8f   %+12.8f %+12.8f   %.1e\n",
                        nu, l.real(), l.imag(), p.real(), p.imag(), c.real(),
                        c.imag(), std::abs(p - c));
            }
            check("max |module - convolution| (u - d)", worst, 1e-4);
            std::printf("  module wall time per point (all flavours, Re and Im): %.2f s\n",
                    tModule / 2.);

            // -----------------------------------------------------------------
            std::printf("-- 7. computeManyKinematic vs computeSingleKinematic (GPDGK16) --\n");
            PARTONS::List<PARTONS::IoffeTimeKinematic> kins;
            kins.add(PARTONS::IoffeTimeKinematic(1., z2, 0.1, -0.2, mu2, mu2));
            kins.add(PARTONS::IoffeTimeKinematic(3., z2, 0.2, -0.3, mu2, mu2));
            kins.add(PARTONS::IoffeTimeKinematic(4., z2, 1e-3, -0.3, mu2, mu2));

            //as for the other services, results are ordered by the index of the kinematics
            for (size_t i = 0; i < kins.size(); ++i) {
                kins[i].setIndexId(i);
            }

            PARTONS::List<PARTONS::IoffeTimeDistributionResult> many =
                    service->computeManyKinematic(kins, pseudo, typeH);

            double worstMany = 0.;
            for (size_t i = 0; i < kins.size(); ++i) {
                cplx single = service->computeSingleKinematic(kins[i], pseudo,
                        typeH).getIsovector(PARTONS::GPDType::H);
                cplx batch = many[i].getIsovector(PARTONS::GPDType::H);
                std::printf("  nu=%-3.2g xi=%-4.2g  u-d = (%+.8f, %+.8f)\n",
                        kins[i].getNu().getValue(), kins[i].getXi().getValue(),
                        batch.real(), batch.imag());
                worstMany = std::max(worstMany, std::abs(single - batch));
            }
            check("number of results", fabs(double(many.size()) - 3.), 0.);
            check("max |many - single|", worstMany, 1e-12);

            // -----------------------------------------------------------------
            // GK-type models cannot be evaluated at xi = 0 exactly; the forward limit is taken numerically.
            std::printf("-- 8. forward limit with GPDGK16 (t = 0): xi = 1e-3 vs xi = 1e-4 --\n");
            double worstForward = 0.;
            const double nusForward[] = { 0., 2., 5., 10. };
            for (double nu : nusForward) {
                PARTONS::IoffeTimeDistributionResult ra =
                        service->computeSingleKinematic(
                                PARTONS::IoffeTimeKinematic(nu, z2, 1e-3, 0., mu2, mu2),
                                pseudo, typeH);
                PARTONS::IoffeTimeDistributionResult rb =
                        service->computeSingleKinematic(
                                PARTONS::IoffeTimeKinematic(nu, z2, 1e-4, 0., mu2, mu2),
                                pseudo, typeH);
                cplx pa = ra.getIsovector(PARTONS::GPDType::H);
                cplx pb = rb.getIsovector(PARTONS::GPDType::H);
                cplx ua = ra.getQuarkDistribution(PARTONS::GPDType::H, PARTONS::QuarkFlavor::UP);
                cplx ub = rb.getQuarkDistribution(PARTONS::GPDType::H, PARTONS::QuarkFlavor::UP);
                worstForward = std::max(worstForward,
                        std::max(std::abs(pa - pb), std::abs(ua - ub)));
                std::printf("  nu=%-3.2g  u-d: (%+.6f, %+.6f) vs (%+.6f, %+.6f)   u: (%+.6f, %+.6f) vs (%+.6f, %+.6f)\n",
                        nu, pa.real(), pa.imag(), pb.real(), pb.imag(),
                        ua.real(), ua.imag(), ub.real(), ub.imag());
            }
            check("max |pseudo(xi = 1e-3) - pseudo(xi = 1e-4)| (u - d and u)", worstForward, 2e-3);

            //the same through the gpdXiMin parameter, with xi = 0 in the kinematics
            pseudo->setGPDXiMin(1e-4);
            cplx viaParameter = service->computeSingleKinematic(
                    PARTONS::IoffeTimeKinematic(5., z2, 0., 0., mu2, mu2), pseudo,
                    typeH).getIsovector(PARTONS::GPDType::H);
            pseudo->setGPDXiMin(0.);
            cplx viaKinematics = service->computeSingleKinematic(
                    PARTONS::IoffeTimeKinematic(5., z2, 1e-4, 0., mu2, mu2), pseudo,
                    typeH).getIsovector(PARTONS::GPDType::H);
            check("|pseudo(xi = 0, gpdXiMin = 1e-4) - pseudo(xi = 1e-4)|",
                    std::abs(viaParameter - viaKinematics), 1e-6);
        }

        std::printf("%s (%d failed)\n", g_failures == 0 ? "ALL CHECKS PASSED" : "CHECKS FAILED",
                g_failures);

    } catch (const ElemUtils::CustomException &e) {
        std::printf("PARTONS exception: %s\n", e.what());
        ++g_failures;
    } catch (const std::exception &e) {
        std::printf("exception: %s\n", e.what());
        ++g_failures;
    }

    partons->close();

    return g_failures;
}
