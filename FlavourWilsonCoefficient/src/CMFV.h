/*
 * Copyright (C) 2012 HEPfit Collaboration
 *
 * For the licensing terms see doc/COPYING.
 */

#ifndef CMFV_H
#define CMFV_H

#include "StandardModel.h"
#include "CMFVMatching.h"

/**
 * @addtogroup FlavourWilsonCoefficent
 * @brief A module for EFT models for flavour observaqbles.
 * @details This module has implementations of several EFTs for flavour
 * analyses like the Weak Effective Theory at low energy and generalized
 * EFT models for @f$\Delta F = 1@f$ and @f$\Delta F = 2@f$.
 * @{
 */

/**
 * @class CMFV
 * @ingroup FlavourWilsonCoefficent
 * @brief %Model for CMFV contributions to flavour.
 * @author HEPfit Collaboration
 * @copyright GNU General Public License
 * @details New physics enters through real, flavour-universal shifts of the
 * gauge-independent master functions:
 * @li Ftt: shift of the top-top box function @f$S@f$ (all @f$\Delta F=2@f$ sectors),
 *   implemented by shifting @f$S_0(x_t,x_t)@f$ in the matching;
 * @li CMFV_dX, CMFV_dY, CMFV_dZ: shifts of @f$X@f$, @f$Y@f$, @f$Z@f$ ,
 *   added at leading order with the SM normalisation to @f$s\to d\nu\bar\nu@f$,
 *   @f$b\to q\nu\bar\nu@f$, @f$B_q\to\mu\mu@f$ and @f$b\to s\ell\ell@f$, with
 *   @f$\Delta C_{10}=-\Delta Y/s_W^2@f$ and @f$\Delta C_9=\Delta Y/s_W^2-4\Delta Z@f$;
 * @li CMFV_dC7: shift of @f$C_7^{\rm eff}@f$ at the scale CMFV_muNP .
 *
 * Model flag CMFV_DMsParametrization (default false), with the parameter CMFV_DMsTh: the theory prediction of
 * @f$\Delta M_s@f$ is sampled instead of the bag parameter @f$B_{B_s}@f$ (BBs1), which is derived from it:
 * @f$\Delta M_s@f$ is linear in BBs1 (only the operator @f$Q_1@f$ is generated in CMFV), so
 * BBs1 = CMFV_DMsTh / D with D = @f$\Delta M_s@f$(BBs1 = 1), computed by HEPfit at the current point. The leading
 * @f$B_d@f$ bag parameter follows (BBs1/BBsoBBd). This is a change of variables (BBs1 -> CMFV_DMsTh) that removes
 * the degeneracy between Ftt and @f$f_{B_s}^2B_{B_s}@f$ along the @f$\Delta M_s@f$ constraint from the sampled
 * coordinates; the posterior is unchanged when the configuration (i) fixes the parameter BBs1, (ii) puts its
 * lattice prior on the derived value (Observable BBs1 with MCMC weight), (iii) gives CMFV_DMsTh a flat prior covering
 * the region allowed by the likelihood. The Jacobian 1/D is returned by getLogPriorCorrection().
 *
 * Model flag CMFV_DMdParametrization (default false), with the parameter CMFV_DMdTh: the same for @f$\Delta M_d@f$.
 * The theory prediction of @f$\Delta M_d@f$ is sampled instead of BBsoBBd: @f$\Delta M_d@f$ is linear in the leading
 * @f$B_d@f$ bag parameter BBd1, so BBd1 = CMFV_DMdTh / D_d with D_d = @f$\Delta M_d@f$(BBd1 = 1), and
 * BBsoBBd = BBs1/BBd1 is derived. The configuration fixes the parameter BBsoBBd, puts its lattice prior on the derived
 * value (Observable BBsoBBd with MCMC weight) and gives CMFV_DMdTh a flat prior covering the region allowed by the
 * likelihood. Applied after the @f$\Delta M_s@f$ parametrization when both flags are set (D_d does not depend on
 * BBs1). The Jacobian of BBsoBBd -> CMFV_DMdTh at fixed BBs1 is BBsoBBd/CMFV_DMdTh; with both flags the Jacobian of
 * (BBs1, BBsoBBd) -> (CMFV_DMsTh, CMFV_DMdTh) is triangular, (1/D) (BBsoBBd/CMFV_DMdTh), and getLogPriorCorrection()
 * returns its log.
 *
 * Optional parameters CMFV_r_bsg, CMFV_r_bsll, CMFV_r_Bmumu (default 1): multiplicative theory-uncertainty factors,
 * applied in the configuration as "CMFV_r_bsg*BR_bsgamma" etc. (see ScaledObs).
 *
 * Model flag CMFV_ZPenguinDominance (default false): @f$Z^0@f$-penguin dominance,
 * @f$\Delta X=\Delta Y=\Delta Z=\Delta C@f$, with @f$\Delta C@f$ given by CMFV_dX; the parameters CMFV_dY and
 * CMFV_dZ are then ignored.
 */

class CMFV : public StandardModel {
public:

    static const int NCMFVvars = 6;

    static const std::string CMFVvars[NCMFVvars];

    /**
     * @brief CMFV constructor
     */
    CMFV();

    /**
     * @brief A method to check if all the mandatory parameters for %CMFV
     * have been provided in model initialization.
     * @param[in] DPars a map of the parameters that are being updated in the Monte Carlo run
     * (including parameters that are varied and those that are held constant)
     * @return a boolean that is true if the execution is successful
     */
    virtual bool CheckParameters(const std::map<std::string, double>& DPars);

    /**
     * @brief A get method to access the member reference of type %CMFVMatching
     * @return a reference to a %CMFVMatching object
     */
    virtual CMFVMatching& getMatching() const
    {
        return CMFVM.getObj();
    }

    /**
     *
     * @return Ftt
     */
    double getFtt() const
    {
        return Ftt;
    }

    /** @return the shift of the master function X */
    double getdX() const { return dX; }
    /** @return the shift of the master function Y (CMFV_dX with the flag CMFV_ZPenguinDominance) */
    double getdY() const { return FlagZPenguinDominance ? dX : dY; }
    /** @return the shift of the master function Z (CMFV_dX with the flag CMFV_ZPenguinDominance) */
    double getdZ() const { return FlagZPenguinDominance ? dX : dZ; }
    /** @return true with the flag CMFV_ZPenguinDominance: dX = dY = dZ = dC, CMFV_dY and CMFV_dZ ignored */
    bool getFlagZPenguinDominance() const { return FlagZPenguinDominance; }
    /** @return the shift of the gluon-penguin function E (optional parameter CMFV_dE, default 0; K -> pi pi only) */
    double getdE() const { return dE; }
    /** @return the shift of C7eff at the scale muNP */
    double getdC7() const { return dC7; }
    /** @return the scale of the low-energy shifts dC7, dC9, dC10 */
    double getmuNP() const { return muNP; }


    /** @return true with the flag CMFV_DMsParametrization: BBs1 derived from the sampled CMFV_DMsTh */
    bool getFlagDMsParametrization() const { return FlagDMsParametrization; }

    /** @return true with the flag CMFV_DMdParametrization: BBsoBBd derived from the sampled CMFV_DMdTh */
    bool getFlagDMdParametrization() const { return FlagDMdParametrization; }

    /**
     * @brief Model flags: CMFV_ZPenguinDominance (default false), dX = dY = dZ = dC given by CMFV_dX;
     * CMFV_DMsParametrization (default false), BBs1 derived from the sampled theory value of Delta M_s;
     * CMFV_DMdParametrization (default false), BBsoBBd derived from the sampled theory value of Delta M_d.
     */
    virtual bool setFlag(const std::string name, const bool value);

    /**
     * @brief With CMFV_DMsParametrization, derives BBs1 (and the leading BBd) from CMFV_DMsTh after the update;
     * then, with CMFV_DMdParametrization, the leading BBd (and BBsoBBd) from CMFV_DMdTh.
     */
    virtual bool PostUpdate();

    /**
     * @brief The log of the Jacobian of the Delta M_s and Delta M_d parametrizations at the current point:
     * -ln D with CMFV_DMsParametrization, plus ln(BBsoBBd/CMFV_DMdTh) with CMFV_DMdParametrization (zero otherwise).
     */
    virtual double getLogPriorCorrection() const
    {
        return logPriorCorrection;
    }

protected:

    virtual void setParameter(const std::string, const double&);
    mutable Matching<CMFVMatching,CMFV> CMFVM;

private:
    double Ftt;
    double dX, dY, dZ, dC7, muNP; ///< 
    bool FlagZPenguinDominance = false; ///< Z0-penguin dominance: dY and dZ follow dX
    double r_bsg = 1., r_bsll = 1., r_Bmumu = 1.; ///< theory-uncertainty factors (optional parameters)
    double dE = 0.; ///< shift of the gluon-penguin function E (optional parameter CMFV_dE)
    bool FlagDMsParametrization = false; ///< BBs1 derived from the sampled theory value of Delta M_s
    double DMsTh = 0.; ///< theory value of Delta M_s (optional parameter CMFV_DMsTh, with CMFV_DMsParametrization)
    bool FlagDMdParametrization = false; ///< BBsoBBd derived from the sampled theory value of Delta M_d
    double DMdTh = 0.; ///< theory value of Delta M_d (optional parameter CMFV_DMdTh, with CMFV_DMdParametrization)
    double logPriorCorrection = 0.; ///< log-Jacobian of the Delta M_s and Delta M_d parametrizations at the current point

};

/**
 * @}
 */

#endif /* CMFV_H */

