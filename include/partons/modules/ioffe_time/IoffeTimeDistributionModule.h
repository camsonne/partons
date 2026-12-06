#ifndef IOFFE_TIME_DISTRIBUTION_MODULE_H
#define IOFFE_TIME_DISTRIBUTION_MODULE_H

/**
 * @file IoffeTimeDistributionModule.h
 * @author PARTONS team
 * @date 2026
 * @version 1.0
 */

#include <ElementaryUtils/parameters/Parameters.h>
#include <map>
#include <string>
#include <vector>

#include "../../beans/automation/BaseObjectData.h"
#include "../../beans/gpd/GPDType.h"
#include "../../beans/ioffe_time/IoffeTimeDistributionResult.h"
#include "../../beans/ioffe_time/IoffeTimeKinematic.h"
#include "../../beans/List.h"
#include "../../beans/parton_distribution/PartonDistribution.h"
#include "../../ModuleObject.h"
#include "../MathIntegratorModule.h"

namespace NumA {
class FunctionType1D;
} /* namespace NumA */

namespace PARTONS {

class GPDModule;

/**
 * @class IoffeTimeDistributionModule
 *
 * @brief Abstract class for the evaluation of Ioffe-time distributions from GPD (or PDF) models.
 *
 * The Ioffe-time distribution (ITD) is the Fourier conjugate of a parton distribution with respect to the
 * momentum fraction \f$x\f$. For a GPD \f$F(x, \xi, t, \mu_{F}^{2})\f$ (in the forward limit a PDF) it reads
 * \f[
 * \mathcal{M}(\nu, \xi, t; \mu_{F}^{2}) = \int_{-1}^{1} \mathrm{d}x \, e^{i x \nu} F(x, \xi, t, \mu_{F}^{2}) \,,
 * \f]
 * where \f$\nu = p \cdot z\f$ is the Ioffe time. This is the quantity that lattice QCD calculations of equal-time
 * matrix elements at space-like separation \f$z\f$ (quasi- and pseudo-distributions) give access to, after
 * renormalization and perturbative matching. Providing it in PARTONS allows any GPD model to be confronted directly
 * with lattice QCD data, e.g. in a global fit combining exclusive processes and lattice matrix elements.
 *
 * This abstract class provides the machinery shared by all implementations:
 * - the underlying GPDModule (mandatory sub-module, set via setGPDModule() or via XML automation),
 * - the numerical integration over \f$x\f$ (MathIntegratorModule), with a cache of GPD evaluations so that
 *   the GPD model is evaluated once per \f$x\f$ node for all partons, both components and all combinations,
 * - the generic transform \f$\int \mathrm{d}x\, K(x) F(x)\f$ for a kernel \f$K\f$ defined by the daughter classes
 *   through kernelRealPart() and kernelImaginaryPart(). The light-cone ITD corresponds to
 *   \f$K(x) = e^{i x \nu}\f$, while pseudo-distributions include the perturbative matching in the kernel.
 *
 * For the result conventions see IoffeTimeDistributionResult.
 *
 * Forward limit: several GPD models (e.g. the GK family) cannot be evaluated at \f$\xi = 0\f$ exactly. The
 * parameter `gpdXiMin` (setGPDXiMin(), default 0, i.e. not used) sets the smallest skewness passed to the GPD
 * model: for kinematics with \f$|\xi|\f$ below this value the GPD model is evaluated at `gpdXiMin`, while
 * everything else (e.g. the matching kernel) uses the skewness of the kinematics. With GPDGK16 the result is
 * stable at the level of \f$10^{-5}\f$ for values between \f$10^{-4}\f$ and \f$10^{-3}\f$.
 *
 * Available implementations:
 * - IoffeTimeDistributionLightCone: leading-order light-cone ITD, i.e. the pure Fourier transform,
 * - IoffeTimeDistributionPseudoNLO: reduced pseudo-ITD at finite \f$z^{2}\f$, including the one-loop matching
 *   kernel, for the direct comparison with lattice QCD data.
 */
class IoffeTimeDistributionModule: public ModuleObject,
        public MathIntegratorModule {

public:

    static const std::string IOFFE_TIME_DISTRIBUTION_MODULE_CLASS_NAME; ///< Type of the module in XML automation.
    static const std::string PARAM_NAME_GPD_XI_MIN; ///< Name of parameter to set the smallest skewness passed to the GPD model via configure().

    /**
     * Destructor.
     */
    virtual ~IoffeTimeDistributionModule();

    virtual IoffeTimeDistributionModule* clone() const = 0;
    virtual std::string toString() const;
    virtual void resolveObjectDependencies();
    virtual void run();
    virtual void configure(const ElemUtils::Parameters &parameters);
    virtual void prepareSubModules(
            const std::map<std::string, BaseObjectData>& subModulesData);

    /**
     * Compute Ioffe-time distributions at given kinematics for the requested GPD types.
     * @param kinematic Kinematics.
     * @param gpdType List of GPD types to be computed. If empty, all available types are computed.
     * @return Result.
     */
    virtual IoffeTimeDistributionResult compute(
            const IoffeTimeKinematic &kinematic, const List<GPDType>& gpdType =
                    List<GPDType>());

    /**
     * Get list of GPD types that can be computed by this module with the underlying GPD module.
     */
    virtual List<GPDType> getListOfAvailableGPDTypeForComputation() const;

    //********************************************************
    //*** SETTERS AND GETTERS ********************************
    //********************************************************

    /**
     * Get underlying GPD module.
     */
    GPDModule* getGPDModule() const;

    /**
     * Set underlying GPD module.
     */
    void setGPDModule(GPDModule* pGPDModule);

    /**
     * Get the smallest skewness passed to the GPD model (0: not used).
     */
    double getGPDXiMin() const;

    /**
     * Set the smallest skewness passed to the GPD model, for models that cannot be evaluated at \f$\xi = 0\f$.
     */
    void setGPDXiMin(double gpdXiMin);

protected:

    /**
     * Default constructor.
     * @param className Name of the class.
     */
    IoffeTimeDistributionModule(const std::string &className);

    /**
     * Copy constructor.
     */
    IoffeTimeDistributionModule(const IoffeTimeDistributionModule &other);

    /**
     * Set internal kinematics.
     */
    virtual void setKinematics(const IoffeTimeKinematic& kinematic);

    virtual void initModule();
    virtual void isModuleWellConfigured();

    /**
     * Compute real and imaginary parts of the distribution for a given GPD type.
     * The default implementation performs the generic transform with the kernels given by
     * kernelRealPart() and kernelImaginaryPart().
     * @param gpdType GPD type.
     * @param realPart Real part to be filled.
     * @param imaginaryPart Imaginary part to be filled.
     */
    virtual void computeDistribution(GPDType::Type gpdType,
            PartonDistribution& realPart, PartonDistribution& imaginaryPart);

    /**
     * Real part of the kernel multiplying the GPD in the \f$x\f$-integral.
     * The default is \f$\cos(x \nu)\f$.
     * @param x Momentum fraction.
     * @param isQuark True for quark, false for gluon.
     */
    virtual double kernelRealPart(double x, bool isQuark);

    /**
     * Imaginary part of the kernel multiplying the GPD in the \f$x\f$-integral.
     * The default is \f$\sin(x \nu)\f$.
     * @param x Momentum fraction.
     * @param isQuark True for quark, false for gluon.
     */
    virtual double kernelImaginaryPart(double x, bool isQuark);

    /**
     * Skewness at which the GPD model is evaluated for the current kinematics, see setGPDXiMin().
     */
    double getXiOfGPD() const;

    /**
     * Evaluate the GPD of the current type at given \f$x\f$ (cached within a call of compute()).
     */
    const PartonDistribution& evaluateGPD(double x);

    /**
     * Perform the transform \f$\int_{-1}^{1} \mathrm{d}x\, K(x) F(x)\f$ for all partons and fill the result.
     *
     * The kernel must satisfy \f$K(-x) = K(x)^{*}\f$ (true for \f$e^{i x \nu}\f$ and for the matched kernels), so that
     * \f[
     * \int_{-1}^{1} \mathrm{d}x\, K(x) F(x) = \int_{0}^{1} \mathrm{d}x \left\{ \mathrm{Re} K(x) \left[ F(x) + F(-x) \right]
     * + i \, \mathrm{Im} K(x) \left[ F(x) - F(-x) \right] \right\} \,.
     * \f]
     * The integration is done in this form, over \f$x \in [0, 1]\f$ only: the quark and antiquark contributions are
     * combined before integration, which is necessary when they are separately large at small \f$x\f$ (sea quarks
     * at small skewness). For vector-like GPDs the even part is the non-singlet (minus) combination and the odd part
     * the singlet (plus) one; for axial-like GPDs (\f$\tilde{H}\f$, \f$\tilde{E}\f$) it is the opposite. The plus and
     * minus fields of the result are filled accordingly, such that full = plus + minus.
     * For gluons the model is evaluated at \f$x > 0\f$ only and the other half of the range is taken from the
     * parity of the gluon GPD (even for vector-like GPDs, odd for axial-like ones).
     */
    void transform(GPDType::Type gpdType, PartonDistribution& realPart,
            PartonDistribution& imaginaryPart);

    /**
     * Integrate the integrand over \f$x \in [0, 1]\f$, split at \f$x = \xi\f$ where GPDs are not smooth.
     */
    double integrateWithBreakPoints(std::vector<double>& params);

    /**
     * True if the singlet (plus) combination of the given GPD type is even in \f$x\f$ (axial-like GPDs).
     */
    static bool isSingletEvenInX(GPDType::Type gpdType);

    double m_nu; ///< Ioffe time.
    double m_z2; ///< Square of the space-like separation (in \f$\mathrm{GeV}^{-2}\f$).
    double m_xi; ///< Skewness.
    double m_t; ///< Momentum transfer squared (in \f$\mathrm{GeV}^{2}\f$).
    double m_MuF2; ///< Factorization scale squared (in \f$\mathrm{GeV}^{2}\f$).
    double m_MuR2; ///< Renormalization scale squared (in \f$\mathrm{GeV}^{2}\f$).

    GPDType::Type m_currentGPDComputeType; ///< GPD type of the current computation.
    List<GPDType> m_listGPDTypeAvailable; ///< GPD types this module is able to transform.
    GPDModule* m_pGPDModule; ///< Pointer to the underlying GPD module.
    double m_gpdXiMin; ///< Smallest skewness passed to the GPD model (0: not used).

private:

    /**
     * Parton codes used in the integrand parameters.
     */
    enum PartonCode {
        GLUON = -1
    };

    /**
     * Component codes used in the integrand parameters.
     */
    enum ComponentCode {
        REAL_PART = 0, IMAGINARY_PART = 1
    };

    /**
     * Integrand of the transform.
     * @param x Momentum fraction.
     * @param params Parameters: [0] parton code (QuarkFlavor::Type or GLUON), [1] component code.
     */
    double integrand(double x, std::vector<double>& params);

    /**
     * Create integration functors.
     */
    void initFunctorsForIntegrations();

    NumA::FunctionType1D* m_pIntegrand; ///< Functor for the integrand of the transform.

    std::map<double, PartonDistribution> m_GPDCache; ///< Cache of GPD evaluations for the current kinematics and GPD type.
};

} /* namespace PARTONS */

#endif /* IOFFE_TIME_DISTRIBUTION_MODULE_H */
