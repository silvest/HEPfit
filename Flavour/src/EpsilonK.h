/* 
 * Copyright (C) 2012 HEPfit Collaboration
 *
 *
 * For the licensing terms see doc/COPYING.
 */

#ifndef EPSILONK_H
#define	EPSILONK_H

#include "ThObservable.h"
#include "AmpDK2.h"
#include <utility>

/**
 * @class EpsilonK
 * @ingroup Flavour
 * @brief A class for @f$\epsilon_K@f$ that parametrizes
 * indirect CPV in the Kaon sector
 * @author HEPfit Collaboration
 * @copyright GNU General Public License
 * @details This class is used to compute the theoretical value of
 * @f$\epsilon_K@f$. This parameter gets contributions both
 * from the SM and many NP models. It is an important
 * constraint on FCNC from NP models, specially those contributing
 * to chirality flipping @f$\Delta F = 2@f$ operators due to large
 * enhancement by QCD running of these operators to Koan mass scales.
 */

class EpsilonK : public ThObservable, AmpDK2 {
public:   
     /**
    * @brief Constructor.
    * @param[in] SM_i a reference to an object of type StandardModel
    */
    EpsilonK(const StandardModel& SM_i);
    
    /**
     * 
     * @return theoretical value of @f$\epsilon_K@f$ 
     */
    double computeThValue();

    /// Full NLO coefficients (a,b) of epsilon_K = a BK1 + b, including all prefactors.
    static std::pair<double, double> mixingTerms(const StandardModel& model);
    
};

#endif	/* EPSILONK_H */
