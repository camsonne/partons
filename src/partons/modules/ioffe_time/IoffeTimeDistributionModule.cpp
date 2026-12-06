#include "../../../../include/partons/modules/ioffe_time/IoffeTimeDistributionModule.h"

#include <ElementaryUtils/logger/CustomException.h>
#include <ElementaryUtils/string_utils/Formatter.h>
#include <ElementaryUtils/thread/Packet.h>
#include <NumA/functor/one_dimension/Functor1D.h>
#include <NumA/integration/one_dimension/Integrator1D.h>
#include <NumA/integration/one_dimension/IntegratorType1D.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <utility>

#include "../../../../include/partons/beans/channel/ChannelType.h"
#include "../../../../include/partons/beans/gpd/GPDKinematic.h"
#include "../../../../include/partons/beans/parton_distribution/GluonDistribution.h"
#include "../../../../include/partons/beans/parton_distribution/QuarkDistribution.h"
#include "../../../../include/partons/beans/QuarkFlavor.h"
#include "../../../../include/partons/modules/gpd/GPDModule.h"
#include "../../../../include/partons/ModuleObjectFactory.h"
#include "../../../../include/partons/Partons.h"
#include "../../../../include/partons/services/IoffeTimeDistributionService.h"
#include "../../../../include/partons/ServiceObjectRegistry.h"
#include "../../../../include/partons/utils/type/PhysicalType.h"
#include "../../../../include/partons/utils/type/PhysicalUnit.h"
#include "../../../../include/partons/utils/VectorUtils.h"

namespace PARTONS {

const std::string IoffeTimeDistributionModule::IOFFE_TIME_DISTRIBUTION_MODULE_CLASS_NAME =
        "IoffeTimeDistributionModule";
const std::string IoffeTimeDistributionModule::PARAM_NAME_GPD_XI_MIN =
        "gpdXiMin";

IoffeTimeDistributionModule::IoffeTimeDistributionModule(
        const std::string &className) :
        ModuleObject(className, ChannelType::UNDEFINED), MathIntegratorModule(), m_nu(
                0.), m_z2(0.), m_xi(0.), m_t(0.), m_MuF2(0.), m_MuR2(0.), m_currentGPDComputeType(
                GPDType::UNDEFINED), m_pGPDModule(0), m_gpdXiMin(0.), m_pIntegrand(
                0) {

    //default integration routine: adaptive Gauss-Kronrod, well suited for oscillatory integrands
    setIntegrator(NumA::IntegratorType1D::GK21_ADAPTIVE);

    //by default all twist-2 GPDs can be transformed
    m_listGPDTypeAvailable.add(GPDType::H);
    m_listGPDTypeAvailable.add(GPDType::E);
    m_listGPDTypeAvailable.add(GPDType::Ht);
    m_listGPDTypeAvailable.add(GPDType::Et);
    m_listGPDTypeAvailable.add(GPDType::HTrans);
    m_listGPDTypeAvailable.add(GPDType::ETrans);
    m_listGPDTypeAvailable.add(GPDType::HtTrans);
    m_listGPDTypeAvailable.add(GPDType::EtTrans);

    initFunctorsForIntegrations();
}

IoffeTimeDistributionModule::IoffeTimeDistributionModule(
        const IoffeTimeDistributionModule &other) :
        ModuleObject(other), MathIntegratorModule(other), m_nu(other.m_nu), m_z2(
                other.m_z2), m_xi(other.m_xi), m_t(other.m_t), m_MuF2(
                other.m_MuF2), m_MuR2(other.m_MuR2), m_currentGPDComputeType(
                other.m_currentGPDComputeType), m_listGPDTypeAvailable(
                other.m_listGPDTypeAvailable), m_pGPDModule(0), m_gpdXiMin(
                other.m_gpdXiMin), m_pIntegrand(0) {

    if (other.m_pGPDModule != 0) {
        m_pGPDModule = m_pModuleObjectFactory->cloneModuleObject(
                other.m_pGPDModule);
    }

    initFunctorsForIntegrations();
}

IoffeTimeDistributionModule::~IoffeTimeDistributionModule() {

    if (m_pGPDModule != 0) {
        setGPDModule(0);
        m_pGPDModule = 0;
    }

    if (m_pIntegrand) {
        delete m_pIntegrand;
        m_pIntegrand = 0;
    }
}

void IoffeTimeDistributionModule::initFunctorsForIntegrations() {
    m_pIntegrand = NumA::Integrator1D::newIntegrationFunctor(this,
            &IoffeTimeDistributionModule::integrand);
}

std::string IoffeTimeDistributionModule::toString() const {
    return ModuleObject::toString();
}

void IoffeTimeDistributionModule::resolveObjectDependencies() {
    ModuleObject::resolveObjectDependencies();
}

void IoffeTimeDistributionModule::run() {

    try {

        //get service
        IoffeTimeDistributionService* pService =
                Partons::getInstance()->getServiceObjectRegistry()->getIoffeTimeDistributionService();

        //run until empty
        while (!(pService->isEmptyTaskQueue())) {

            //kinematics
            IoffeTimeKinematic kinematic;

            //list of GPD types
            List<GPDType> gpdTypeList;

            //set
            ElemUtils::Packet packet = pService->popTaskFormQueue();
            packet >> kinematic;
            packet >> gpdTypeList;

            //debug information
            debug(__func__,
                    ElemUtils::Formatter() << "objectId = " << getObjectId()
                            << " " << kinematic.toString());

            //object to be returned
            IoffeTimeDistributionResult result = compute(kinematic,
                    gpdTypeList);

            //helpful to sort later
            result.setIndexId(kinematic.getIndexId());

            //add
            pService->add(result);
        }
    } catch (std::exception &e) {
        std::cerr << e.what() << std::endl;
    }
}

void IoffeTimeDistributionModule::configure(
        const ElemUtils::Parameters &parameters) {
    ModuleObject::configure(parameters);
    configureIntegrator(parameters);

    if (parameters.isAvailable(
            IoffeTimeDistributionModule::PARAM_NAME_GPD_XI_MIN)) {

        setGPDXiMin(parameters.getLastAvailable().toDouble());

        info(__func__,
                ElemUtils::Formatter()
                        << IoffeTimeDistributionModule::PARAM_NAME_GPD_XI_MIN
                        << " configured with value = " << m_gpdXiMin);
    }
}

void IoffeTimeDistributionModule::prepareSubModules(
        const std::map<std::string, BaseObjectData>& subModulesData) {

    //run for mother
    ModuleObject::prepareSubModules(subModulesData);

    //search for GPD module
    std::map<std::string, BaseObjectData>::const_iterator it =
            subModulesData.find(GPDModule::GPD_MODULE_CLASS_NAME);

    if (it != subModulesData.end()) {

        if (m_pGPDModule != 0) {
            setGPDModule(0);
            m_pGPDModule = 0;
        }

        m_pGPDModule =
                Partons::getInstance()->getModuleObjectFactory()->newGPDModule(
                        (it->second).getModuleClassName());

        info(__func__,
                ElemUtils::Formatter() << "Configured with GPDModule = "
                        << m_pGPDModule->getClassName());

        m_pGPDModule->configure((it->second).getParameters());
        m_pGPDModule->prepareSubModules((it->second).getSubModules());
    } else {
        throw ElemUtils::CustomException(getClassName(), __func__,
                ElemUtils::Formatter() << getClassName()
                        << " is GPDModule dependent and you have not provided one");
    }
}

IoffeTimeDistributionResult IoffeTimeDistributionModule::compute(
        const IoffeTimeKinematic &kinematic, const List<GPDType>& gpdType) {

    //reset kinematics (virtuality)
    setKinematics(kinematic);

    //execute last child function (virtuality)
    initModule();

    //execute last child function (virtuality)
    isModuleWellConfigured();

    //GPD types to be computed
    List<GPDType> availableTypes = getListOfAvailableGPDTypeForComputation();
    List<GPDType> typesToCompute = gpdType;

    if (typesToCompute.isEmpty()) {
        typesToCompute = availableTypes;
    }

    //object to be returned
    IoffeTimeDistributionResult result(kinematic);

    //loop over GPD types
    for (size_t i = 0; i < typesToCompute.size(); i++) {

        //check if available
        bool isAvailable = false;

        for (size_t j = 0; j < availableTypes.size(); j++) {
            if (availableTypes[j].getType() == typesToCompute[i].getType()) {
                isAvailable = true;
                break;
            }
        }

        if (!isAvailable) {
            throw ElemUtils::CustomException(getClassName(), __func__,
                    ElemUtils::Formatter() << "GPD("
                            << GPDType(typesToCompute[i]).toString()
                            << ") is not available for this model");
        }

        //set current type and reset cache
        m_currentGPDComputeType = typesToCompute[i].getType();
        m_GPDCache.clear();

        //evaluate
        PartonDistribution realPart;
        PartonDistribution imaginaryPart;

        computeDistribution(m_currentGPDComputeType, realPart, imaginaryPart);

        //add
        result.addDistribution(m_currentGPDComputeType, realPart,
                imaginaryPart);
    }

    //free memory
    m_GPDCache.clear();

    //set module name
    result.setComputationModuleName(getClassName());

    //return
    return result;
}

List<GPDType> IoffeTimeDistributionModule::getListOfAvailableGPDTypeForComputation() const {

    if (m_pGPDModule == 0) {
        throw ElemUtils::CustomException(getClassName(), __func__,
                "GPD module not set");
    }

    return VectorUtils::intersection(m_listGPDTypeAvailable,
            m_pGPDModule->getListOfAvailableGPDTypeForComputation());
}

GPDModule* IoffeTimeDistributionModule::getGPDModule() const {
    return m_pGPDModule;
}

void IoffeTimeDistributionModule::setGPDModule(GPDModule* pGPDModule) {
    m_pModuleObjectFactory->updateModulePointerReference(m_pGPDModule,
            pGPDModule);
    m_pGPDModule = pGPDModule;
}

double IoffeTimeDistributionModule::getGPDXiMin() const {
    return m_gpdXiMin;
}

void IoffeTimeDistributionModule::setGPDXiMin(double gpdXiMin) {

    if (gpdXiMin < 0.) {
        throw ElemUtils::CustomException(getClassName(), __func__,
                ElemUtils::Formatter() << "Value must be >= 0, got "
                        << gpdXiMin);
    }

    m_gpdXiMin = gpdXiMin;
}

double IoffeTimeDistributionModule::getXiOfGPD() const {
    return (fabs(m_xi) < m_gpdXiMin) ? m_gpdXiMin : m_xi;
}

void IoffeTimeDistributionModule::setKinematics(
        const IoffeTimeKinematic& kinematic) {
    m_nu = kinematic.getNu().makeSameUnitAs(PhysicalUnit::NONE).getValue();
    m_z2 = kinematic.getZ2().makeSameUnitAs(PhysicalUnit::GEVm2).getValue();
    m_xi = kinematic.getXi().makeSameUnitAs(PhysicalUnit::NONE).getValue();
    m_t = kinematic.getT().makeSameUnitAs(PhysicalUnit::GEV2).getValue();
    m_MuF2 = kinematic.getMuF2().makeSameUnitAs(PhysicalUnit::GEV2).getValue();
    m_MuR2 = kinematic.getMuR2().makeSameUnitAs(PhysicalUnit::GEV2).getValue();
}

void IoffeTimeDistributionModule::initModule() {
}

void IoffeTimeDistributionModule::isModuleWellConfigured() {

    if (m_pGPDModule == 0) {
        throw ElemUtils::CustomException(getClassName(), __func__,
                "m_pGPDModule is NULL");
    }

    if (getMathIntegrator() == 0) {
        throw ElemUtils::CustomException(getClassName(), __func__,
                "Integration routine not set");
    }

    if (m_xi < 0. || m_xi > 1.) {
        warn(__func__,
                ElemUtils::Formatter() << "Input value of xi = " << m_xi
                        << " does not lay between 0 and 1.");
    }

    if (m_t > 0.) {
        warn(__func__,
                ElemUtils::Formatter() << "Input value of t = " << m_t
                        << " is not <= 0.");
    }

    if (m_z2 < 0.) {
        warn(__func__,
                ElemUtils::Formatter() << "Input value of z2 = " << m_z2
                        << " is not >= 0.");
    }

    if (m_MuF2 <= 0.) {
        warn(__func__,
                ElemUtils::Formatter() << "Input value of muF2 = " << m_MuF2
                        << " is not > 0.");
    }

    if (m_MuR2 <= 0.) {
        warn(__func__,
                ElemUtils::Formatter() << "Input value of muR2 = " << m_MuR2
                        << " is not > 0.");
    }
}

void IoffeTimeDistributionModule::computeDistribution(GPDType::Type gpdType,
        PartonDistribution& realPart, PartonDistribution& imaginaryPart) {
    transform(gpdType, realPart, imaginaryPart);
}

double IoffeTimeDistributionModule::kernelRealPart(double x, bool isQuark) {
    return cos(x * m_nu);
}

double IoffeTimeDistributionModule::kernelImaginaryPart(double x,
        bool isQuark) {
    return sin(x * m_nu);
}

const PartonDistribution& IoffeTimeDistributionModule::evaluateGPD(double x) {

    std::map<double, PartonDistribution>::const_iterator it = m_GPDCache.find(
            x);

    if (it == m_GPDCache.end()) {
        it = m_GPDCache.insert(
                std::pair<double, PartonDistribution>(x,
                        m_pGPDModule->compute(
                                GPDKinematic(x, getXiOfGPD(), m_t, m_MuF2,
                                        m_MuR2),
                                m_currentGPDComputeType))).first;
    }

    return it->second;
}

double IoffeTimeDistributionModule::integrand(double x,
        std::vector<double>& params) {

    int partonCode = static_cast<int>(params.at(0));
    int componentCode = static_cast<int>(params.at(1));

    bool isQuark = (partonCode != GLUON);

    //gluons: the model is used for x > 0 only, the other half follows from the parity of the gluon GPD
    //(selected in transform()), which gives the factor 2
    if (!isQuark) {

        double value =
                evaluateGPD(x).getGluonDistribution().getGluonDistribution();

        return 2. * value
                * ((componentCode == REAL_PART) ?
                        kernelRealPart(x, isQuark) :
                        kernelImaginaryPart(x, isQuark));
    }

    //GPD at x and -x (two separate cache entries, references stay valid in a std::map)
    const PartonDistribution& atPlusX = evaluateGPD(x);
    const PartonDistribution& atMinusX = evaluateGPD(-x);

    double valuePlusX = atPlusX.getQuarkDistribution(
            static_cast<QuarkFlavor::Type>(partonCode)).getQuarkDistribution();
    double valueMinusX = atMinusX.getQuarkDistribution(
            static_cast<QuarkFlavor::Type>(partonCode)).getQuarkDistribution();

    //K(-x) = K(x)^*: the real part of the kernel sees the even part of the GPD, the imaginary part the odd one
    if (componentCode == REAL_PART) {
        return kernelRealPart(x, isQuark) * (valuePlusX + valueMinusX);
    }

    return kernelImaginaryPart(x, isQuark) * (valuePlusX - valueMinusX);
}

double IoffeTimeDistributionModule::integrateWithBreakPoints(
        std::vector<double>& params) {

    //GPDs are not smooth at x = xi
    double xi = fabs(getXiOfGPD());

    if (xi > 0. && xi < 1.) {
        return integrate(m_pIntegrand, 0., xi, params)
                + integrate(m_pIntegrand, xi, 1., params);
    }

    return integrate(m_pIntegrand, 0., 1., params);
}

bool IoffeTimeDistributionModule::isSingletEvenInX(GPDType::Type gpdType) {

    switch (gpdType) {
    case GPDType::Ht:
    case GPDType::Et:
        return true;
    default:
        return false;
    }
}

void IoffeTimeDistributionModule::transform(GPDType::Type gpdType,
        PartonDistribution& realPart, PartonDistribution& imaginaryPart) {

    //parameters of the integrand
    std::vector<double> params(2, 0.);

    //the singlet combination is odd in x for vector-like GPDs and even for axial-like ones,
    //the gluon GPD has the opposite parity
    bool singletIsEven = isSingletEvenInX(gpdType);

    //gluons
    params[0] = GLUON;

    double gluonRe = 0.;
    double gluonIm = 0.;

    if (singletIsEven) {
        params[1] = IMAGINARY_PART;
        gluonIm = integrateWithBreakPoints(params);
    } else {
        params[1] = REAL_PART;
        gluonRe = integrateWithBreakPoints(params);
    }

    realPart.setGluonDistribution(GluonDistribution(gluonRe));
    imaginaryPart.setGluonDistribution(GluonDistribution(gluonIm));

    //quark flavors provided by the GPD model (taken from the cache filled by the gluon integrals)
    std::vector<QuarkFlavor::Type> flavors;

    if (!m_GPDCache.empty()) {
        flavors = m_GPDCache.begin()->second.listTypeOfQuarkFlavor();
    }

    //loop over flavors
    for (size_t i = 0; i < flavors.size(); i++) {

        params[0] = static_cast<double>(flavors[i]);

        //even part of the GPD with the real part of the kernel
        params[1] = REAL_PART;
        double re = integrateWithBreakPoints(params);

        //odd part of the GPD with the imaginary part of the kernel
        params[1] = IMAGINARY_PART;
        double im = integrateWithBreakPoints(params);

        //store: full distribution and its singlet (plus) and non-singlet (minus) parts
        if (singletIsEven) {
            realPart.addQuarkDistribution(
                    QuarkDistribution(flavors[i], re, re, 0.));
            imaginaryPart.addQuarkDistribution(
                    QuarkDistribution(flavors[i], im, 0., im));
        } else {
            realPart.addQuarkDistribution(
                    QuarkDistribution(flavors[i], re, 0., re));
            imaginaryPart.addQuarkDistribution(
                    QuarkDistribution(flavors[i], im, im, 0.));
        }
    }
}

} /* namespace PARTONS */
