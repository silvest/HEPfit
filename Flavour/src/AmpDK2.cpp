/* 
 * Copyright (C) 2012 HEPfit Collaboration
 *
 *
 * For the licensing terms see doc/COPYING.
 */

#include "AmpDK2.h"
#include "StandardModel.h"
#include "HeffDF2.h"

AmpDK2::AmpDK2(const StandardModel& SM_i) 
: mySM(SM_i) 
{
    mySM.initializeBParameter("BK");
}

namespace {
gslpp::complex kaonMixingAmplitude(const StandardModel& mySM, orders order,
                                   gslpp::complex* slope = nullptr)
{
    const auto& bag = mySM.getBK();
    if (order != FULLNLO && order != LO)
        throw std::runtime_error("AmpDK2::AmpDK(): order not implemented");
    if (mySM.getFlavour().getHDF2().getCoeffK().getOrder() < order % 3)
        throw std::runtime_error("AmpDK::computeThValue(): requires cofficient of order not computed"); 

#if SUSYFIT_DEBUG & 4
    std::cout << "alsmu" << mySM.Als(2.) << std::endl;
#endif
    
    auto allcoeff = mySM.getFlavour().ComputeCoeffK(bag.getMu(), bag.getScheme());
    const auto& coeff = order == FULLNLO ? *allcoeff[LO] + *allcoeff[NLO] : *allcoeff[LO];
    gslpp::vector<double> me(bag.getBpars());
#if SUSYFIT_DEBUG & 2
    std::cout << "B-parameter: " << me(0) << std::endl;
#endif
#if SUSYFIT_DEBUG & 4
    std::cout << "alsmu" << mySM.Als(2.) << std::endl;
#endif

    double MK = mySM.getMesons(QCD::K_0).getMass();
    double Ms = mySM.Mrun(bag.getMu(),
                mySM.getQuarks(QCD::STRANGE).getMass_scale(),
                mySM.getQuarks(QCD::STRANGE).getMass(), QCD::STRANGE, FULLNNLO);
    double Md = mySM.Mrun(bag.getMu(),
                mySM.getQuarks(QCD::DOWN).getMass_scale(),
                mySM.getQuarks(QCD::DOWN).getMass(), QCD::DOWN, FULLNNLO);
    double KK = MK/(Ms+Md)*MK/(Ms+Md);
    double FK = mySM.getMesons(QCD::K_0).getDecayconst();
    double mm = MK*FK*FK;
    KK *= mm;
    const double unitQ1 = 1./3.*mm;
    if (slope) {
        *slope = coeff(0) * unitQ1 / HCUT * 1.e3;
        me(0) = 0.; // leave only Q2-Q5 in the constant term
    } else {
        me(0) *= unitQ1;
    }
    me(1) *= -5./24.*KK;
    me(2) *= 1./24.*KK;
    me(3) *= 1./4.*KK;
    me(4) *= 1./12.*KK;

#if SUSYFIT_DEBUG & 2
    std::cout << "matrix element: " << me(0) << std::endl;
#endif
#if SUSYFIT_DEBUG & 4
    std::cout << "alsmu" << mySM.Als(2.) << std::endl;
#endif
    return coeff * me / HCUT * 1.e3; // ns^-1
}
}

gslpp::complex AmpDK2::AmpDK(orders order)
{
    return kaonMixingAmplitude(mySM, order);
}

std::pair<gslpp::complex, gslpp::complex> AmpDK2::kaonMixingTerms(const StandardModel& model)
{
    gslpp::complex slope;
    const auto offset = kaonMixingAmplitude(model, FULLNLO, &slope);
    return {slope, offset};
}

gslpp::complex AmpDK2::AmpDMKNP(orders order) 
{
    if (mySM.getFlavour().getHDF2().getCoeffmK().getOrder() < order % 3)
        throw std::runtime_error("AmpDMKNP::computeThValue(): requires cofficient of order not computed");

    gslpp::vector<gslpp::complex> ** allcoeff = mySM.getFlavour().ComputeCoeffmK(
            mySM.getBK().getMu(),
            mySM.getBK().getScheme());

    gslpp::vector<double> me(mySM.getBK().getBpars());
    double MK = mySM.getMesons(QCD::K_0).getMass();
    double Ms = mySM.Mrun(mySM.getBK().getMu(),
                mySM.getQuarks(QCD::STRANGE).getMass_scale(),
                mySM.getQuarks(QCD::STRANGE).getMass(), QCD::STRANGE, FULLNNLO);
    double Md = mySM.Mrun(mySM.getBK().getMu(),
                mySM.getQuarks(QCD::DOWN).getMass_scale(),
                mySM.getQuarks(QCD::DOWN).getMass(), QCD::DOWN, FULLNNLO);
    double KK = MK/(Ms+Md)*MK/(Ms+Md);
    double FK = mySM.getMesons(QCD::K_0).getDecayconst();
    double mm = MK*FK*FK;
    KK *= mm;
    me(0) *= 1./3.*mm;
    me(1) *= -5./24.*KK;
    me(2) *= 1./24.*KK;
    me(3) *= 1./4.*KK;
    me(4) *= 1./12.*KK;

    switch(order) {
        case FULLNLO:
            return(((*(allcoeff[LO]) + *(allcoeff[NLO])) * me) / HCUT * 1.e3); // ns^-1
        case LO:
            return(((*(allcoeff[LO])) * me) / HCUT * 1.e3); // ns^-1
        default:
            throw "AmpDM2::AmpDMKNP(): order not implemented";
    }
}

