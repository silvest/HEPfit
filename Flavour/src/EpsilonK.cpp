/* 
 * Copyright (C) 2012 HEPfit Collaboration
 *
 *
 * For the licensing terms see doc/COPYING.
 */

#include "EpsilonK.h"
#include "StandardModel.h"
#include "std_make_vector.h"

EpsilonK::EpsilonK(const StandardModel& SM_i): ThObservable(SM_i), AmpDK2(SM_i)
{
    setParametersForObservable(make_vector<std::string>() << "DeltaMK" << "KbarEpsK" << "phiEpsK" << "DeltattEpsK");
}

namespace {
double epsilonKFromImaginaryPart(const StandardModel& model, double imaginaryPart)
{
    return model.getCepsK() / model.getOptionalParameter("DeltaMK") * imaginaryPart
            * model.getOptionalParameter("KbarEpsK") * 1.01 // Tarantino et al. 2021
            * sin(model.getOptionalParameter("phiEpsK") * M_PI / 180.);
}
}

double EpsilonK::computeThValue()
{
    const double imaginaryPart = AmpDK(FULLNLO).imag();
#if SUSYFIT_DEBUG & 2
    std::cout << "amplitude = " << imaginaryPart << std::endl;
#endif
    return epsilonKFromImaginaryPart(SM, imaginaryPart);
}

std::pair<double, double> EpsilonK::mixingTerms(const StandardModel& model)
{
    const auto terms = kaonMixingTerms(model);
    return {epsilonKFromImaginaryPart(model, terms.first.imag()),
            epsilonKFromImaginaryPart(model, terms.second.imag())};
}
