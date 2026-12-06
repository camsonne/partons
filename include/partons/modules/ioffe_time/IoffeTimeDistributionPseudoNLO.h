#ifndef IOFFE_TIME_DISTRIBUTION_PSEUDO_NLO_H
#define IOFFE_TIME_DISTRIBUTION_PSEUDO_NLO_H

/**
 * @file IoffeTimeDistributionPseudoNLO.h
 * @author PARTONS team
 * @date 2026
 * @version 1.0
 */

#include <ElementaryUtils/parameters/Parameters.h>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "../../beans/automation/BaseObjectData.h"
#include "IoffeTimeDistributionModule.h"

namespace NumA {
class FunctionType1D;
class Integrator1D;
} /* namespace NumA */

namespace PARTONS {

class RunningAlphaStrongModule;

/**
 * @class IoffeTimeDistributionPseudoNLO
 *
 * @brief Reduced pseudo-Ioffe-time distribution at finite separation \f$z^{2}\f$, with one-loop matching.
 *
 * Lattice QCD gives access to equal-time matrix elements of quark bilinears separated by a space-like
 * distance \f$z\f$, \f$\mathcal{M}(\nu, z^{2})\f$ with \f$\nu = p \cdot z\f$. In the pseudo-distribution approach
 * @cite Radyushkin:2017cyf, the ratio
 * \f[
 * \mathfrak{M}(\nu, z^{2}) = \frac{\mathcal{M}(\nu, z^{2}) / \mathcal{M}(\nu, 0)}{\mathcal{M}(0, z^{2}) / \mathcal{M}(0, 0)}
 * \f]
 * (the reduced pseudo-ITD) is renormalization-group invariant and is related to the light-cone ITD
 * \f$\mathcal{I}(\nu, \mu^{2})\f$ of the \f$\overline{\mathrm{MS}}\f$ PDF through the one-loop matching relation
 * @cite Radyushkin:2018cvn @cite Izubuchi:2018srq @cite Joo:2019jct
 * \f[
 * \mathfrak{M}(\nu, z^{2}) = \int_{0}^{1} \mathrm{d}u \, \mathcal{I}(u \nu, \mu^{2})
 * \left\{ \delta(1-u) - \frac{\alpha_{s} C_{F}}{2\pi}
 * \left[ B(u) \ln\left( z^{2} \mu^{2} \frac{e^{2\gamma_{E}+1}}{4} \right) + D(u) \right]_{+} \right\}
 * + O(z^{2} \Lambda_{\mathrm{QCD}}^{2}) \,,
 * \f]
 * where for unpolarized quarks \f$B(u) = (1+u^{2})/(1-u)\f$ is the Altarelli-Parisi kernel and
 * \f$D(u) = 4 \ln(1-u)/(1-u) - 2(1-u)\f$. The same one-loop kernel applies to the helicity case
 * @cite Edwards:2022hxv, while for transversity @cite HadStruc:2021qdf \f$B_{T}(u) = 2u/(1-u)\f$ and
 * \f$D_{T}(u) = 4 \ln(1-u)/(1-u)\f$.
 *
 * Since the relation is linear in the light-cone distribution, the \f$u\f$-convolution is moved into the kernel of
 * the \f$x\f$-integral,
 * \f[
 * \mathfrak{M}(\nu, z^{2}) = \int_{-1}^{1} \mathrm{d}x \, F(x, \mu^{2}) \, K(x \nu, z^{2} \mu^{2}) \,, \quad
 * K(w, z^{2}\mu^{2}) = e^{i w} - \frac{\alpha_{s} C_{F}}{2\pi} \int_{0}^{1} \mathrm{d}u \,
 * \left[ B(u) \ln\left( z^{2} \mu^{2} \frac{e^{2\gamma_{E}+1}}{4} \right) + D(u) \right] \left( e^{i u w} - e^{i w} \right) \,,
 * \f]
 * so that the GPD model is evaluated only once per \f$x\f$ node, and the matching is exact in the sense of the
 * plus prescription.
 *
 * **Non-zero skewness.** For \f$\xi \neq 0\f$ (pseudo-GPDs @cite Radyushkin:2019owq) the one-loop correction
 * moves the two ends of the operator separately, \f$\bar{\psi}(0) \ldots \psi(z) \to \bar{\psi}(u z) \ldots \psi((1-v) z)\f$.
 * With the generalized ITD defined for the symmetric operator,
 * \f$\mathcal{I}(\nu, \xi) = \int \mathrm{d}x \, e^{i x \nu} F(x, \xi)\f$ with \f$\nu = P \cdot z\f$,
 * \f$P = (p + p')/2\f$, a shift of the centre of the operator by \f$(u-v) z / 2\f$ gives the phase
 * \f$e^{\mp i (u-v) \xi \nu}\f$, and
 * \f[
 * \mathfrak{M}(\nu, \xi, z^{2}) = \mathcal{I}(\nu, \xi) - \frac{\alpha_{s} C_{F}}{2\pi}
 * \int_{0}^{1} \mathrm{d}u \int_{0}^{1-u} \mathrm{d}v \, \left[ L \, b(u, v) + d(u, v) \right]
 * \left[ \cos((u-v) \xi \nu) \, \mathcal{I}((1-u-v) \nu, \xi) - \mathcal{I}(\nu, \xi) \right] \,,
 * \f]
 * with \f$L = \ln(z^{2} \mu^{2} e^{2\gamma_{E}+1}/4)\f$,
 * \f$b(u, v) = \delta(u) \bar{v}/v + \delta(v) \bar{u}/u + 1\f$ (the Balitsky-Braun/ERBL kernel; no 1 for transversity) and
 * \f$d(u, v) = 2 \delta(u) \ln v / v + 2 \delta(v) \ln u / u - 2\f$ (no -2 for transversity). The subtraction of
 * \f$\mathcal{I}(\nu, \xi)\f$ is the plus prescription left by the ratio with the rest-frame forward matrix element.
 * The kernel is symmetric in \f$u \leftrightarrow v\f$, so the result does not depend on the sign convention of the phase,
 * and it is even in \f$\xi\f$. The delta-function ("vertex") terms and the integral over the position of the centre
 * in the "box" term reduce everything to a single integral over the remaining length fraction, and the kernel of the
 * \f$x\f$-integral becomes
 * \f[
 * K = e^{i w} - \frac{\alpha_{s} C_{F}}{2\pi} \int_{0}^{1} \mathrm{d}u \left\{
 * \left[ L \frac{2u}{1-u} + \frac{4 \ln(1-u)}{1-u} \right] \left( e^{i u w} \cos(\bar{u} \eta) - e^{i w} \right)
 * + \left[ L - 2 \right] \left( e^{i u w} \frac{\sin(\bar{u} \eta)}{\eta} - \bar{u} e^{i w} \right) \right\} \,,
 * \quad w = x \nu \,, \ \eta = \xi \nu \,,
 * \f]
 * which reduces to the forward kernel above for \f$\eta \to 0\f$. The logarithmic part reproduces the leading-order
 * evolution of GPDs: order by order in \f$\nu\f$ the conformal moments \f$\xi^{n} C_{n}^{3/2}(x/\xi)\f$ are its
 * eigenfunctions with the non-singlet anomalous dimensions (checked exactly up to n = 7, and numerically by
 * test/ioffe_time). The finite part is fixed by the forward limit for the vertex terms (functions of one variable);
 * for the box term the forward limit fixes only its integral at fixed u + v, and the constant -2 is taken from
 * @cite Radyushkin:2019owq.
 *
 * Remarks:
 * - the factorization scale \f$\mu_{F}^{2}\f$ of the kinematics is used as \f$\mu^{2}\f$, and \f$\alpha_{s}\f$ is
 *   evaluated at \f$\mu_{R}^{2}\f$ (or given as a fixed number),
 * - the result is not normalized: for a flavor combination whose lowest moment is not unity (e.g. a single
 *   flavor), divide by the same combination at \f$\nu = 0\f$ to obtain the reduced distribution normalized to
 *   \f$\mathfrak{M}(0, z^{2}) = 1\f$. For the isovector combination \f$u - d\f$ of unpolarized quarks the
 *   normalization is automatic when the model satisfies the quark number sum rule,
 * - the \f$t\f$-dependence enters through the GPD model only,
 * - gluons are transformed with the leading-order kernel only (the gluon one-loop matching is not implemented),
 * - for \f$z^{2} = 0\f$ the matching logarithm is ill defined; use IoffeTimeDistributionLightCone instead.
 *
 * Available parameters:
 * - `alphaS`: fixed value of \f$\alpha_{s}\f$ used in the matching. Alternatively, provide a
 *   RunningAlphaStrongModule as sub-module (evaluated at \f$\mu_{R}^{2}\f$),
 * - `matchingKernel`: `auto` (default, selected from the GPD type: unpolarized for \f$H, E\f$, helicity for
 *   \f$\tilde{H}, \tilde{E}\f$ and transversity for the chiral-odd GPDs), `unpolarized`, `helicity` or
 *   `transversity`,
 * - `integrator_type`: integration routine used for the \f$x\f$-integral (see MathIntegratorModule).
 *
 * Example of XML configuration:
 *
 * \code{.xml}
 * <module type="IoffeTimeDistributionModule" name="IoffeTimeDistributionPseudoNLO">
 *    <param name="alphaS" value="0.303" />
 *    <module type="GPDModule" name="GPDGK16">
 *    </module>
 * </module>
 * \endcode
 */
class IoffeTimeDistributionPseudoNLO: public IoffeTimeDistributionModule {

public:

    static const unsigned int classId; ///< Unique ID to automatically register the class in the registry.

    static const std::string PARAM_NAME_ALPHA_S; ///< Name of parameter to set the fixed value of alpha_s via configure().
    static const std::string PARAM_NAME_MATCHING_KERNEL; ///< Name of parameter to select the matching kernel via configure().

    /**
     * Type of the one-loop matching kernel.
     */
    enum MatchingKernelType {
        AUTO = 0, ///< Selected from the GPD type.
        UNPOLARIZED = 1, ///< Unpolarized quarks (GPDs H and E).
        HELICITY = 2, ///< Quark helicity (GPDs Ht and Et).
        TRANSVERSITY = 3 ///< Quark transversity (chiral-odd GPDs).
    };

    /**
     * Constructor.
     * @param className Name of the class.
     */
    IoffeTimeDistributionPseudoNLO(const std::string &className);

    /**
     * Destructor.
     */
    virtual ~IoffeTimeDistributionPseudoNLO();

    virtual IoffeTimeDistributionPseudoNLO* clone() const;
    virtual std::string toString() const;
    virtual void configure(const ElemUtils::Parameters &parameters);
    virtual void prepareSubModules(
            const std::map<std::string, BaseObjectData>& subModulesData);

    /**
     * Convert a matching kernel type from string.
     */
    static MatchingKernelType matchingKernelTypeFromString(
            const std::string &name);

    /**
     * Convert a matching kernel type to string.
     */
    static std::string matchingKernelTypeToString(MatchingKernelType type);

    //********************************************************
    //*** SETTERS AND GETTERS ********************************
    //********************************************************

    /**
     * Get fixed value of alpha_s (only meaningful if isAlphaSFixed()).
     */
    double getAlphaS() const;

    /**
     * Set fixed value of alpha_s. This disables the RunningAlphaStrongModule if any.
     */
    void setAlphaS(double alphaS);

    /**
     * Check if a fixed value of alpha_s is used.
     */
    bool isAlphaSFixed() const;

    /**
     * Get running alpha_s module.
     */
    RunningAlphaStrongModule* getRunningAlphaStrongModule() const;

    /**
     * Set running alpha_s module (evaluated at MuR2). This disables the fixed value of alpha_s.
     */
    void setRunningAlphaStrongModule(
            RunningAlphaStrongModule* pRunningAlphaStrongModule);

    /**
     * Get type of the matching kernel.
     */
    MatchingKernelType getMatchingKernelType() const;

    /**
     * Set type of the matching kernel.
     */
    void setMatchingKernelType(MatchingKernelType matchingKernelType);

    /**
     * Get the value of alpha_s used in the last computation.
     */
    double getAlphaSUsed() const;

protected:

    /**
     * Copy constructor.
     */
    IoffeTimeDistributionPseudoNLO(const IoffeTimeDistributionPseudoNLO &other);

    virtual void initModule();
    virtual void isModuleWellConfigured();

    virtual void computeDistribution(GPDType::Type gpdType,
            PartonDistribution& realPart, PartonDistribution& imaginaryPart);

    virtual double kernelRealPart(double x, bool isQuark);
    virtual double kernelImaginaryPart(double x, bool isQuark);

private:

    /**
     * Matching kernel for a given GPD type in AUTO mode.
     */
    MatchingKernelType resolveMatchingKernelType(GPDType::Type gpdType) const;

    /**
     * Logarithmic part of the box term of the one-loop kernel in (u, v) space: 1, or 0 for transversity.
     */
    double kernelBoxB() const;

    /**
     * Finite part of the box term of the one-loop kernel in (u, v) space: -2, or 0 for transversity.
     */
    double kernelBoxD() const;

    /**
     * Integrand of the u-convolution, see the class description (real or imaginary part), after the change of
     * variable \f$1 - u = s^{4}\f$ that makes it smooth at \f$u \to 1\f$.
     * @param s Integration variable, in [0, 1].
     * @param params Parameters: [0] w = x nu, [1] component (0 for real part, 1 for imaginary part).
     */
    double matchingIntegrand(double s, std::vector<double>& params);

    /**
     * Create the integration routine of the u-convolution (Gauss-Legendre with a fixed number of nodes).
     */
    static NumA::Integrator1D* newMatchingIntegrator();

    /**
     * Evaluate (and cache) real and imaginary parts of the matched kernel at given x.
     */
    const std::pair<double, double>& matchedKernel(double x);

    /**
     * Create integration functors.
     */
    void initFunctorsForIntegrations();

    double m_alphaS; ///< Fixed value of alpha_s.
    bool m_isAlphaSFixed; ///< True if the fixed value of alpha_s is used.
    RunningAlphaStrongModule* m_pRunningAlphaStrongModule; ///< Pointer to the running alpha_s module (optional).
    MatchingKernelType m_matchingKernelType; ///< Configured type of the matching kernel.

    MatchingKernelType m_activeKernelType; ///< Type of the matching kernel for the current GPD type.
    double m_alphaSUsed; ///< Value of alpha_s used in the current computation.
    double m_prefactor; ///< \f$\alpha_{s} C_{F} / (2\pi)\f$.
    double m_logZ2Mu2; ///< \f$\ln(z^{2} \mu^{2} e^{2\gamma_{E}+1}/4)\f$.

    NumA::Integrator1D* m_pMatchingIntegrator; ///< Integration routine for the u-convolution.
    NumA::FunctionType1D* m_pMatchingIntegrand; ///< Functor for the u-convolution integrand.

    std::map<double, std::pair<double, double> > m_kernelCache; ///< Cache of matched kernel values for the current kinematics.
};

} /* namespace PARTONS */

#endif /* IOFFE_TIME_DISTRIBUTION_PSEUDO_NLO_H */
