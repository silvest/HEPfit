/*
 * Copyright (C) 2016 HEPfit Collaboration
 *
 * For the licensing terms see doc/COPYING.
 */

#include "CMFV.h"
#include "Flavour.h"
#include "AmpDB2.h"
#include <cmath>
#include <stdexcept>

const std::string CMFV::CMFVvars[NCMFVvars] = {"Ftt", "CMFV_dX", "CMFV_dY", "CMFV_dZ", "CMFV_dC7", "CMFV_muNP"};

CMFV::CMFV() : StandardModel(), CMFVM(*this) {
    setModelName("CMFV");
    SMM.setObj((StandardModelMatching&) CMFVM.getObj());
    ModelParamMap.insert(std::make_pair("Ftt", std::cref(Ftt)));
    // Delta F = 1 master functions
    ModelParamMap.insert(std::make_pair("CMFV_dX", std::cref(dX)));
    ModelParamMap.insert(std::make_pair("CMFV_dY", std::cref(dY)));
    ModelParamMap.insert(std::make_pair("CMFV_dZ", std::cref(dZ)));
    ModelParamMap.insert(std::make_pair("CMFV_dC7", std::cref(dC7)));
    ModelParamMap.insert(std::make_pair("CMFV_muNP", std::cref(muNP)));
    // optional theory-uncertainty factors, used as "<factor>*<observable>" in the configuration (default 1)
    ModelParamMap.insert(std::make_pair("CMFV_r_bsg", std::cref(r_bsg)));
    ModelParamMap.insert(std::make_pair("CMFV_r_bsll", std::cref(r_bsll)));
    ModelParamMap.insert(std::make_pair("CMFV_r_Bmumu", std::cref(r_Bmumu)));
    // optional shift of the gluon-penguin function E (Delta S = 1 QCD penguins, K -> pi pi; default 0)
    ModelParamMap.insert(std::make_pair("CMFV_dE", std::cref(dE)));
    // optional theory value of Delta M_s, sampled instead of BBs1 with the flag CMFV_DMsParametrization
    ModelParamMap.insert(std::make_pair("CMFV_DMsTh", std::cref(DMsTh)));
}

///////////////////////////////////////////////////////////////////////////
// Initialization

void CMFV::setParameter(const std::string name, const double& value){
    if(name.compare("Ftt") == 0)
        Ftt = value;
    else if(name.compare("CMFV_dX") == 0)
        dX = value;
    else if(name.compare("CMFV_dY") == 0)
        dY = value;
    else if(name.compare("CMFV_dZ") == 0)
        dZ = value;
    else if(name.compare("CMFV_dC7") == 0)
        dC7 = value;
    else if(name.compare("CMFV_muNP") == 0)
        muNP = value;
    else if(name.compare("CMFV_r_bsg") == 0)
        r_bsg = value;
    else if(name.compare("CMFV_r_bsll") == 0)
        r_bsll = value;
    else if(name.compare("CMFV_r_Bmumu") == 0)
        r_Bmumu = value;
    else if(name.compare("CMFV_dE") == 0)
        dE = value;
    else if(name.compare("CMFV_DMsTh") == 0)
        DMsTh = value;
    else
        StandardModel::setParameter(name,value);
}

bool CMFV::setFlag(const std::string name, const bool value)
{
    if (name.compare("CMFV_ZPenguinDominance") == 0) {
        FlagZPenguinDominance = value;
        return true;
    }
    if (name.compare("CMFV_DMsParametrization") == 0) {
        FlagDMsParametrization = value;
        return true;
    }
    return StandardModel::setFlag(name, value);
}

bool CMFV::CheckParameters(const std::map<std::string, double>& DPars) {
    for (int i = 0; i < NCMFVvars; i++) {
        if (DPars.find(CMFVvars[i]) == DPars.end()) {
            std::cout << "ERROR: missing mandatory CMFV parameter " << CMFVvars[i] << std::endl;
            raiseMissingModelParameterCount();
            addMissingModelParameter(CMFVvars[i]);
        }
    }
    return(StandardModel::CheckParameters(DPars));
}

bool CMFV::PostUpdate()
{
    if (!StandardModel::PostUpdate()) return (false);
    logPriorCorrection = 0.;
    if (!FlagDMsParametrization) return (true);
    if (!(DMsTh > 0.))
        throw std::runtime_error("CMFV: the flag CMFV_DMsParametrization requires the parameter CMFV_DMsTh > 0");
    // Delta M_s = 2 C_Bs |M21| (DmBs) is linear in BBs1: D = Delta M_s at BBs1 = 1. Checked at BBs1 = 2 (only the
    // operator Q1 contributes in CMFV; contributions of Q2-Q5 would make it affine).
    AmpDB2& amp = getFlavour().getDB2(1);
    setBBs1Derived(1.);
    const double D = 2. * getCBs() * amp.getM21(FULLNLO).abs();
    setBBs1Derived(2.);
    const double D2 = 2. * getCBs() * amp.getM21(FULLNLO).abs();
    if (!(D > 0.) || !std::isfinite(D)) return (false);
    if (std::fabs(D2 / (2. * D) - 1.) > 1.e-10)
        throw std::runtime_error("CMFV: Delta M_s is not linear in BBs1 (operators other than Q1?): "
                                 "CMFV_DMsParametrization does not apply");
    setBBs1Derived(DMsTh / D);
    logPriorCorrection = -std::log(D);
    return (true);
}
