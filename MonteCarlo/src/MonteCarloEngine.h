/*
 * Copyright (C) 2012 HEPfit Collaboration
 *
 *
 * For the licensing terms see doc/COPYING.
 */

#ifndef __MONTECARLOENGINE__H
#define __MONTECARLOENGINE__H

#include "Observable.h"
#include "Observable2D.h"
#include "CorrelatedGaussianObservables.h"
#include "CorrelatedGaussianParameters.h"
#include "ModelParameter.h"
#include "Model.h"
#include "gslpp.h"
#include <BAT/BCModel.h>
#include <BAT/BCH1D.h>
#include <BAT/BCH2D.h>
#include <TFile.h>
#include <TPrincipal.h>
#include <TColor.h>
#include <map>
#include <string>
#include <sstream>
#include <boost/ptr_container/ptr_vector.hpp>

#define NBINS1D 100
#define NBINS2D 100
#define NSTEPS 1e5
/* Relative step of the direct Hessian stencil, in units of the prior width of
   each parameter. See MonteCarloEngine::getDerivativeStep(). With the step
   calibration enabled this is only the starting guess. */
#define HESSIAN_RELSTEP 1.e-2
/* The change in the log posterior that the calibrated step aims for (by default:
   HessianTarget in the MonteCarlo configuration sets it for the first pass), the
   factor within which that change is accepted, and the number of rounds allowed.
   See MonteCarloEngine::calibrateDerivativeSteps(). */
#define HESSIAN_TARGET 1.
#define HESSIAN_WINDOW 10.
#define HESSIAN_MAXITER 12
/* The eigenvalue of the Hessian normalised to unit diagonal below which a
   direction is recomputed. The directions above it keep the values of the first
   pass, whose noise must be negligible against their curvature: at 1.e-3 it still
   shows in the covariance, the more so the narrower the prior.
   See MonteCarloEngine::refineHessianSoftDirections(). */
#define HESSIAN_SOFTTHRESHOLD 1.e-2
/* A soft direction whose curvature changes by more than HESSIAN_SOFTTOL when the
   step is doubled is retried once with a smaller step, but not so small that the
   noise of the log posterior, estimated from the first pass, would exceed
   1 / HESSIAN_SOFTNOISEFACTOR of its change. See
   MonteCarloEngine::refineHessianSoftDirections(). */
#define HESSIAN_SOFTNOISEFACTOR 1.e3
#define HESSIAN_SOFTTOL 1.e-2
/* The step of the gradient that HEPfit computes for Minuit with ParallelMinuit, in units of
   the step calibrated for the Hessian at the starting point: small for the truncation error,
   large against the numerical noise of the model. See MonteCarloEngine::findModeParallel(). */
#define MINUIT_GRADIENT_STEP 0.1

/**
 * @class MonteCarloEngine
 * @ingroup MonteCarlo
 * @brief An engine class for Monte Carlo.
 * @author HEPfit Collaboration
 * @copyright GNU General Public License
 * @details The MonteCarlo engine is has overloaded from BCEngineMCMC class in the
 * <a href="https://www.mppmu.mpg.de/bat/?page=home" target=blank>BAT</a> libraries 
 * and user defined fumctions to facilitate the Monte Carlo run.
 */
class MonteCarloEngine : public BCModel {
public:

    /**
     * @brief Constructor.
     * @param[in] ModPars_i the vector of model parameters as defined in SomeModel.conf
     * @param[in] Obs_i the vector of observables as defined in SomeModel.conf
     * @param[in] Obs2D_i the vector of observables2D as defined in SomeModel.conf
     * @param[in] CGO_i the vector of correlated Gaussian observables as defined in SomeModel.conf
     */
    MonteCarloEngine(const std::vector<ModelParameter>& ModPars_i,
            boost::ptr_vector<Observable>& Obs_i,
            std::vector<Observable2D>& Obs2D_i,
            std::vector<CorrelatedGaussianObservables>& CGO_i,
            std::vector<CorrelatedGaussianParameters>& CGP_i);

    /**
     * @brief The default destructor. Some pointers defined in this class are explicitly freed.
     */
    ~MonteCarloEngine();

    /**
     * @brief Initialization of the Monte Carlo Engine.
     * @details The initialization of the Monte Carlo Engine performs the following tasks
     * \li The observables and observables2D lists are checked and sorted into the ones which are included
     * in the MCMC and the ones which are not.
     * \li The experimental likelihood for observables and observalbes2D are read if provided through a .root
     * file.
     * \li The correlated Gaussian observables are sorted for inclusion in the MCMC.
     * @param[in] Mod_i the pointer to the model defined in SomeModel.conf
     */
    void Initialize(StandardModel* Mod_i);

#ifdef _MPI
    /** @brief Size of one MPI reply containing observables and their requested weights. */
    int getObservableBufferSize() const;

    /** @brief Fills one MPI reply using the model state for the supplied chain parameters. */
    void fillObservableBuffer(const std::vector<double>& parameters, double* buffer);
#endif
    
    /**
     * @brief Creation of the histogram maps for Observables, Observable2D and Correlated Gaussian Observable.
     */
    void CreateHistogramMaps();

    /**
     * @brief A member to classify the prior of the model parameters varied in the Monte Carlo
     * @details The model parameters being varied are first sorted out checking for the existence of 
     * of Gaussian error (\f$\delta_{g}\f$) or flat error (\f$\delta_{f}\f$). The SetPriorGaus method 
     * and SetPriorConstant method in BCEngineMCMC 
     * (<a href="https://www.mppmu.mpg.de/bat/?page=home" target=blank>BAT</a>) is used to set a Gaussian
     * or flat prior for the model parameters respectively. In case a model parameter has both a Gaussian
     * and a flat error then the combined function is built using <a href="http://root.cern.ch/root/html/TF1.html"
     * target=blank>TF1</a>. The definition of the combined error is
     * \f[
     * \delta_{combined}(x) = \frac{1}{4\delta_f}\left(\frac{Erf(x - x_{ave}+\delta_f)}{\sqrt{2}\delta_g}
       - \frac{Erf(x - x_{ave}-\delta_f)}{\sqrt{2}\delta_g}\right),
     * \f]
     * with
     * \f[
     * Erf(x)=\frac{1}{\sqrt{2}\pi}\int_0^x \exp^{-\frac{t^2}{2}}dt.
     * \f]
     */
    void DefineParameters();

    /** Set the coordinates of disjoint flat priors to their configured central values.
     *  Returns true if the point includes such a parameter. */
    bool applyFlatIntervalCenters(std::vector<double>& point) const;

    /** Before an MCMC run, warn once about disjoint priors if bat_MPI cannot step across their gaps. */
    void warnAboutFlatIntervalGaps() const;

    /** Warn before a Minuit run without MCMC: Minuit cannot cross the gaps of disjoint flat priors. */
    void warnAboutMinuitInDisjointPriors() const;

    /**
     * @brief Describe the parameters of disjoint flat priors whose mode lies at the edge of a gap.
     * @details There -log(posterior) jumps to +infinity, so Migrad may not converge and the
     * Hessian, the errors and the Laplace approximation do not describe the posterior.
     * @return an empty string if no such parameter exists
     */
    std::string modeAtGapEdge(const std::vector<double>& mode) const;

    /**
     * @brief Why the Laplace (LME) normalization cannot be computed, if it cannot.
     * @details It cannot when a parameter of a disjoint flat prior has its mode at the edge of a
     * gap, or when more than 1% of the main-run samples of such a parameter lie outside the
     * interval of the mode: the Laplace approximation only describes one interval.
     * @return an empty string if the LME normalization can be computed
     */
    std::string lmeNotApplicable(const std::vector<double>& mode) const;

    /** The configured central values of the varied parameters, in BAT coordinate order
     *  (the starting point of MCMCInitialPosition CentralValues). */
    std::vector<double> centralValues() const;

    /**
     * @brief This member calculates the loglikelihood for the observables included in the MCMC run.
     * @details The model is updated with the new set of parameters through the Model::Update() method.
     * If this is successful this even is counted as a used event. Otherwise it is counted as a 
     * discarded event. The log probability is calculated using Weight(const Observable&, const double& )
     * function for the observables, Weight(const Observable2D&, const double&, const double& ) for 
     * the observable2D and Weight(const CorrelatedGaussianObservables& ) for the correlated Gaussian
     * observables. Overloaded from BCEngineMCMC in <a href="https://www.mppmu.mpg.de/bat/?page=home" target=blank>BAT</a>.
     * If the model throws an exception while it is updated or while the observables are computed,
     * the point is rejected and counted as a discarded event as well, instead of ending the run.
     * @param[in] parameters the vector of the parameters that are being varied in the Monte Carlo
     * @return the loglikelihood
     */
    double LogLikelihood(const std::vector <double>& parameters) override;

    /**
     * @brief This member checks if there is overflow of the 1D histogram.
     * @param[in] hist a reference to an object of type <a href="http://root.cern.ch/root/html/TH1D.html"
     * target=blank>TH1D</a> as defined in the ROOT libraries
     * @param[in] name the name for the histogram
     */
    void CheckHistogram(TH1& hist, const std::string name);

    /**
     * @brief This member checks if there is overflow of the 2D histogram.
     * @param[in] hist a reference to an object of type <a href="http://root.cern.ch/root/html/TH2D.html"
     * target=blank>TH2D</a> as defined in the ROOT libraries
     * @param[in] name the name for the histogram
     */
    void CheckHistogram(TH2& hist, const std::string name);
    
    void Print1D(BCH1D hist1D, const char * filename, int ww=0, int wh=0);
    
    void Print2D(BCH2D hist2D, const char * filename, int ww=0, int wh=0);

    /**
     * @brief Overloaded from PrintHistogram(BCModelOutput&, const std::string) to print
     * histogram for observables.
     * @param[in] out a reference to an object of type BCModelOutput as defined in the
     * <a href="https://www.mppmu.mpg.de/bat/?page=home" target=blank>BAT libraries</a>
     * @param[in] it a reference to an object of type Observable
     * @param[in] OutputDir the name of the output directory
     */
    void PrintHistogram(std::string& OutFile, Observable & it, const std::string OutputDir);

    /**
     * @brief Member used for printing histograms for observables, observable2D, correlated Gaussian observables
     * and model parameters vs. observables.
     * @param[in] out a reference to an object of type BCModelOutput as defined in the
     * <a href="https://www.mppmu.mpg.de/bat/?page=home" target=blank>BAT libraries</a>
     * @param[in] OutputDir the name of the output directory
     */
    void PrintHistogram(std::string& OutFile, const std::string OutputDir);

    /**
     * @brief Overloaded from BCEngineMCMC in <a href="https://www.mppmu.mpg.de/bat/?page=home" target=blank>BAT</a>
     * @details The interface is used to update the model parameters using the Model::Update() method. Then the
     * values of the observables are computed and the respective histograms are filled. If the checkTheoryRange
     * flag is true then the minimum and maximum of the theory value is checked and reset to include the current
     * theory values.
     */
    void MCMCUserIterationInterface() override;

    /**
     * @brief A set method to fix the number of chains.
     * @details The number of chains are set using the MCMCSetNChains() from
     * BCEngineMCMC class in <a href="https://www.mppmu.mpg.de/bat/?page=home" target=blank>BAT</a>.
     * This also creates pointers to the vector of observable values and weights for all the chains.
     * @param[in] i the number of chains
     */
    void setNChains(unsigned int i);

    /// Number of posterior chains; excludes heated replicas in PT runs.
    unsigned int GetNPosteriorChains() const;
    /// Replica identity currently occupying a posterior chain.
    unsigned int GetPosteriorReplica(unsigned int chain) const;

    /// Ask BAT to open the output at the start of production, after validating the restart.
    void PrepareOutput(const std::string& filename, bool writeChains,
                       const std::vector<std::string>& staleDiagnostics);
    void InitializeMarkovChainTree(bool replacetree = false, bool replacefile = false) override;
#if defined(BAT_HAS_FULL_PRODUCTION_CONVERGENCE) && BAT_HAS_FULL_PRODUCTION_CONVERGENCE
    /// Save rejected draws' histograms separately from standard fit products.
    bool WriteFailedProductionHistograms();
#endif

    /**
     * @brief A method to add the observable values and weights to the chain information.
     * @details If the WriteChain flag is set to true in the MonteCarlo.conf file then chain information
     * is written. This method adds the observable values and weights (for the observables included in the MCMC)
     * to the chain information.
     */
    void AddChains();
    
    void InChainFillObservablesTree();
    
    void InChainFillParametersTree();

    /**
     * @brief A get method to access the stream that stores the log messages coming from histogram printing and checking.
     * @return a string containing the log messages
     */
    std::string getHistoLog() const
    {
        return HistoLog.str().c_str();
    }
    
    /**
     * @brief A get method to access the number of Observable chains requested.
     * @return an integer for the number of Observable chains
     */
    int getchainedObsSize() const
    {
        return kchainedObs;
    }

    /**
     * @brief A get method to compute the mean and rms of the computed observables.
     * @return a string containing the statistics
     */
    std::string computeStatistics();

    /**
     * @brief A method to write in a text file the best fit parameters and the prerun scale factors.
     * @return a string containing the data
     */
    std::string writePreRunData();

    /**
     * @brief A method to write in a text file the results of the last minimization by Minuit.
     * @details The status of the minimization; the mode and the parabolic errors, in the
     * format of the global mode of the summary of BAT; the correlation matrix; and the
     * Hessian of -log(posterior) at the mode, the inverse of the covariance matrix of
     * Minuit, as an observable in the format of ComputeHessianOnly.
     * @param[in] hessian the Hessian of -log(posterior) at the mode computed by HEPfit after
     * findModeParallel(), whose results are then written, with the errors and the correlations
     * from the inverse of this Hessian; NULL for the results of the last FindMode() of BAT
     * @return a string containing the results
     */
    std::string writeMinuitResults(const gslpp::matrix<double> * hessian = NULL);

    /**
     * @brief A method to find the mode with Minuit, with the gradient computed in parallel.
     * @details Migrad minimizes -log(posterior) with the gradient given by HEPfit: central
     * differences at 2 N points evaluated at once over the MPI ranks by computeFunction_h(), with
     * steps MINUIT_GRADIENT_STEP times those calibrated for the Hessian at the starting point.
     * Strategy 0 keeps Migrad from computing the Hessian serially. The minimizer is not the one
     * of BAT, whose global mode is not updated.
     * @param[in] start the starting point; if empty, as for FindMode() of BAT
     * @return the mode
     */
    std::vector<double> findModeParallel(std::vector<double> start = std::vector<double>());

    /**
     * @brief This member generates the correlation matrix using BCH2D from the
     * <a href="https://www.mppmu.mpg.de/bat/?page=home" target=blank>BAT libraries</a>.
     * @param[in] filename the name of the file where the correlation matrix is printed
     */
    void PrintCorrelationMatrixToLaTeX(const std::string filename);

    /**
     * @brief A get method to access the number of events discarded due to failure to update model.
     * These events are not used for the MCMC run.
     * @return the number of discarded events
     */
    int getNumOfDiscardedEvents() const
    {
        return NumOfDiscardedEvents;
    }

    /**
     * @brief A get method to access the number of events used in the MCMC run.
     * @return the number of events used in the MCMC run
     */
    int getNumOfUsedEvents() const
    {
        return NumOfUsedEvents;
    }
    
    /**
     * @brief A get method to access the map of 1D histograms.
     * @return the map of 1D histograms
     */
    std::map<std::string, BCH1D> getHistograms1D() const
    {
        return Histo1D;
    }

    /**
     * @brief A get method to access the map of 2D histograms.
     * @return the map of 2D histograms
     */
    std::map<std::string, BCH2D> getHistograms2D() const
    {
        return Histo2D;
    }
    
    /**
     * @brief A method to calculate the normalization based on the Laplace-Metropolis Estimator
     * @return the normalization
     */
    double computeNormalizationLME();
    
    /**
     * @brief A method to calculate the normalization based on the Monte Carlo Simulation
     * @return the normalization
     */
    std::vector<double> computeNormalizationMC(int NIterationNormalizationMC);
    
    /**
     * @brief A method to evaluate Function_h() at several points at once.
     * @details Under MPI the points are distributed over the ranks waiting in the
     * worker loop of MonteCarlo::Run(), so this must only be called from rank 0.
     * Without MPI the points are evaluated in sequence.
     * @param[in] points the points in parameter space
     * @return the value of Function_h() at each point, in the same order
     */
    std::vector<double> computeFunction_h(const std::vector<std::vector<double> >& points);

    /**
     * @brief A method to calculate the finite-difference step along a parameter.
     * @details The step is a fixed fraction of the width of the prior of the
     * parameter, shrunk where needed to keep point +- 2 steps inside the range of
     * the parameter. Scaling with the prior width, rather than with the range, is
     * what keeps the step matched to the curvature the Hessian is meant to resolve.
     * @param[in] i the index of the parameter
     * @param[in] point the point at which the derivative is taken
     * @param[in] relStep the step in units of the width of the prior
     * @return the step
     */
    double getDerivativeStep(unsigned int i, const std::vector<double>& point,
            double relStep = HESSIAN_RELSTEP) const;

    /**
     * @brief A method to calculate the Hessian matrix of Function_h().
     * @details Uses the direct symmetric stencil, which needs 2 N^2 + 2 N + 1
     * evaluations of Function_h() for N parameters, distributed over the MPI ranks. The
     * curvature along each parameter is also recomputed with a doubled step and the
     * two are compared, which detects a step size spoiled by the noise of the model.
     * @param[in] point the point at which the Hessian is calculated
     * @param[in] relStep the step in units of the width of the prior
     * @param[in] adaptive whether the step is calibrated to each parameter
     * @param[in] target the change in the log posterior the calibrated steps aim
     * for: larger steps have less noise, but are more sensitive to a posterior that
     * is not quadratic, which the doubled-step check detects
     * @param[in] checkExpansion for HessianPoints, validate the final stencil
     * and converge the gradient separately. The extra axis evaluations also
     * allow a checked extrapolation of adaptive diagonal entries.
     * @return the Hessian matrix, symmetric by construction
     */
    gslpp::matrix<double> computeHessian(const std::vector<double>& point,
            double relStep = HESSIAN_RELSTEP, bool adaptive = true,
            double target = HESSIAN_TARGET, bool checkExpansion = false);

    /**
     * @brief A method to calibrate the finite-difference step of every parameter.
     * @details The width of the prior is only a guess at the scale over which the
     * posterior curves, and a poor one when the prior is deliberately uninformative:
     * a flat prior of +-628 on a Wilson coefficient says nothing about a posterior
     * of width 0.003. This drives each step towards the one that changes the log
     * posterior by @p target, which is a property of the posterior alone. Since that
     * change grows as the square of the step, the correction is
     * @f$h \to h\sqrt{target/d}@f$, exact in one round for a quadratic. Steps whose
     * model does not evaluate are shrunk, steps that see no change at all are grown,
     * and everything stays inside the range of the parameter.
     * @param[in] point the point at which the derivatives will be taken
     * @param[in] relStep the starting guess, in units of the width of the prior
     * @param[in] target the change in the log posterior to aim for
     * @return the calibrated step of each parameter
     */
    std::vector<double> calibrateDerivativeSteps(const std::vector<double>& point,
            double relStep = HESSIAN_RELSTEP, double target = HESSIAN_TARGET);

    /**
     * @brief A method to recompute the Hessian along its soft directions.
     * @details The steps of computeHessian() are calibrated along each parameter,
     * so a combination of parameters that the data leave (almost) unconstrained is
     * only seen through the cancellation of large, correlated elements, whose
     * numerical noise then swamps its true curvature (and that of the prior). This
     * normalises the matrix to unit diagonal, diagonalises it, and recomputes, in
     * the eigenbasis, every element involving an eigenvector with eigenvalue below
     * @p threshold, with a step calibrated along each eigenvector as
     * calibrateDerivativeSteps() does along each parameter. The soft x stiff
     * elements have to be recomputed as well: they are of the order of the noise of
     * the first pass, which, squared over a stiff eigenvalue, can exceed the soft
     * curvatures. Only the stiff block is kept from the first pass.
     *
     * Every element involving a soft direction is computed with the step h and with
     * 2h and extrapolated as (4 M(h) - M(2h)) / 3 (Richardson), which cancels the h^2
     * error of a posterior that is not quadratic over the step. This is needed because
     * the soft eigenvalues span orders of magnitude, so the covariance amplifies errors
     * of these elements many times over. The steps aim for a change @p target of the
     * log posterior (HESSIAN_TARGET by default), and are set on it once calibrated: a
     * large target keeps the numerical noise small, which matters for the same reason.
     * A mixed element reuses the points of its two directions on their axes, so it
     * needs two new points per step. Where a soft curvature changes by more than
     * HESSIAN_SOFTTOL between h and 2h, the direction is retried once with a step
     * shrunk as that change requires (by at most 16, and not below the step at which
     * the noise would dominate); the retry is decided on the diagonal alone, before
     * the pairs are computed, so that no pair is computed twice, and the pairs of a
     * direction whose smaller step is kept have both steps shrunk. A pair can be far
     * from quadratic where neither of its directions is, so every pair changing by
     * more than HESSIAN_SOFTTOL on the scale of its element is retried in the same way.
     * A smaller step replaces the first only if its extrapolation differs by more
     * than three times its noise: where the terms beyond h^2 vanish (a log posterior
     * quartic in the parameters) the first is right, and less noisy. The noise of
     * Function_h() is measured on the first pass, from the width of the band of its
     * eigenvalues that the noise spreads. The soft directions that remain
     * non-quadratic are listed.
     *
     * A pass costs, for k soft directions out of N, 4 N + 2 k (k - 1) + 4 k (N - k)
     * evaluations of Function_h(), plus at most 2 N HESSIAN_MAXITER for the steps
     * (usually two rounds), plus 4 for each direction retried and about 4 N more for
     * each whose smaller step is kept, plus 8 for each pair retried. A second pass,
     * along the eigenvectors of the first, starts from a matrix whose soft directions
     * are no longer mixed by the noise, and removes most of what is left of it.
     * @param[in] point the point at which the Hessian is calculated
     * @param[in] curvature minus the Hessian of Function_h(): from computeHessian(),
     * or from an earlier pass
     * @param[in] threshold the eigenvalue, in units of the normalised matrix, below
     * which a direction is recomputed
     * @param[in] target the change in the log posterior the steps aim for; zero or
     * negative for HESSIAN_TARGET
     * @param[in] noise the noise of Function_h(); zero or negative to measure it on
     * @p curvature, which must then come from computeHessian()
     * @return minus the Hessian of Function_h(), with the soft block recomputed
     */
    gslpp::matrix<double> refineHessianSoftDirections(const std::vector<double>& point,
            const gslpp::matrix<double>& curvature, double threshold = HESSIAN_SOFTTHRESHOLD,
            double target = 0., double noise = 0.);

    /**
     * @brief A get method for the noise of Function_h() used by the last call to
     * refineHessianSoftDirections(), to be passed on to a later pass.
     * @return the noise of the log posterior
     */
    double getHessianNoise() const
    {
        return hessianNoise;
    }

    /**
     * @brief A get method for the steps used by the last call to computeHessian().
     * @return the finite-difference step of each parameter
     */
    const std::vector<double>& getDerivativeSteps() const
    {
        return derivativeSteps;
    }

    /**
     * @brief The gradient of Function_h() at the point of the last call to
     * computeHessian(). With checkExpansion, successive central differences
     * are extrapolated at decreasing steps independently of the Hessian.
     * @return the gradient. Entries with status 3 are unusable. With status 1 or 2,
     * a component that does not settle above the model noise is NaN.
     */
    const std::vector<double>& getHessianGradient() const
    {
        return hessianGradient;
    }

    /**
     * @brief Function_h() at the point of the last call to computeHessian().
     */
    double getHessianCentreValue() const
    {
        return hessianCentreValue;
    }

    /**
     * @brief The input parameter behind BAT parameter @p i.
     */
    const ModelParameter& getVariedParameter(unsigned int i) const
    {
        return *variedParameters.at(i);
    }

    /**
     * @brief The distance from @p x to the nearest end of the interval of the prior of
     * parameter @p i that contains it (its range, or one of its flat intervals); 0 on a
     * boundary, outside the range or inside a gap.
     */
    double getDistanceToPriorBoundary(unsigned int i, double x) const
    {
        return distanceToPriorBoundary(i, x);
    }

    /**
     * @brief Outcome of the last step calibration and any final stencil checks.
     * @return per parameter, 1 for a resolved curvature, 2 for no curvature that
     * would change the log posterior by 0.01 across the prior range, 3 for failed
     * evaluations or an unresolved curvature.
     */
    const std::vector<int>& getDerivativeStepStatus() const
    {
        return derivativeStepStatus;
    }

    /**
     * @brief A method to calculate the Hessian matrix with the legacy stencil.
     * @details Uses SecondDerivative() for every element, which needs 36 N^2 serial
     * evaluations of Function_h(). Kept to cross-check computeHessian().
     * @param[in] point the point at which the Hessian is calculated
     * @return the Hessian matrix
     */
    gslpp::matrix<double> computeHessianLegacy(const std::vector<double>& point);

    /**
     * @brief A method to calculate the second derivative.
     * @return the second derivative
     */
    double SecondDerivative(const BCParameter& par1, const BCParameter& par2, const std::vector<double>& point);
    
    /**
     * @brief A method to calculate the first derivative.
     * @return the first derivative
     */
    double FirstDerivative(const BCParameter& par, const std::vector<double>& point);
    
    /**
     * @brief A method to calculate the LogLikelihood + LogAprioriProbability.
     * @param[in] point the set of points in the parameter space
     * @return LogLikelihood + LogAprioriProbability
     */
    double Function_h(const std::vector<double>& point);
    
    /**
     * @brief A method to rotate the diagonalized parameters to the original basis for correlated parameters.
     * @param[in] parameters the parameters in the diagonal basis
     * @param[in] DPars_i the parameters in the in the input basis
     */
    void setDParsFromParameters(const std::vector<double>& parameters, std::map<std::string,double>& DPars_i);
    
    /**
     * @brief A set method to toggle the printing of logo on the histogram pdf
     * @param[in] print a boolean to toggle the printing
     */
    void setPrintLogo(bool print)
    {
        printLogo = print;
    };
    
    /**
     * @brief A set method to toggle the printing of legends in 1D and 2D histograms.
     * @param[in] legend a boolean to toggle the printing of legends
     */
    void setNoLegend(bool legend)
    {
        noLegend = legend;
    };
    
    /**
     * @brief A set method to toggle the printing of Parameters vs. Loglikelihood
     * @param[in] legend a boolean to toggle the printing of the 2D plots
     */
    void setPrintLoglikelihoodPlots(bool plot)
    {
        PrintLoglikelihoodPlots = plot;
    };
    
    /**
     * @brief A set method to toggle the writing of  Loglikelihood in the ROOT tree
     * @param[in] LL a boolean to toggle the writing of  Loglikelihood in the ROOT tree
     */
    void setWriteLogLikelihoodChain(bool LL)
    {
        WriteLogLikelihoodChain = LL;
    };
    
    /**
     * @brief A get method to get the value of the bool the writing of  Loglikelihood in the ROOT tree
     */
    bool getWriteLogLikelihoodChain()
    {
        return WriteLogLikelihoodChain;
    };
    
    /**
     * @brief A set method to toggle the writing of  parameters in the ROOT tree
     * @param[in] LL a boolean to toggle the writing of parameters in the ROOT tree
     */
    void setWriteParametersChain(bool LL)
    {
        WriteParametersChain = LL;
    };
    
    /**
     * @brief A get method to get the value of the bool the writing of parameters in the ROOT tree
     */
    bool getWriteParametersChain()
    {
        return WriteParametersChain;
    };
    
    /**
     * @brief A set method to toggle the writing of MCMC weights for TMCMC observables in the ROOT tree
     * @param[in] flag a boolean to toggle the writing of MCMC weights
     */
    void setWriteMCMCweights(bool flag)
    {
        WriteMCMCweights = flag;
    };
    
    /**
     * @brief A get method to get the value of the bool for writing MCMC weights in the ROOT tree
     */
    bool getWriteMCMCweights()
    {
        return WriteMCMCweights;
    };
    
    /**
     * @brief A set method to toggle the printing of legends in 1D and 2D histograms.
     * @param[in] legend a boolean to toggle the the printing of legends
     */
    void setAlpha2D(double alpha)
    {
        alpha2D = alpha;
    };
    
    /**
     * @brief A set method to set the number of smoothing passes for ROOT in 1D histograms
     * @param[in] int_N number of smoothing passes for ROOT
     */
    void setSmooth(int int_N)
    {
        nSmooth = int_N;
    };
    
    /**
     * @brief A set method to set the band fill type for 2D histograms
     * @param[in] type 2D Histogram type, 1001 -> Lego, 101 -> Filled, 0 -> Contour
     */
    void setHistogram2DType(int type)
    {
        histogram2Dtype = type;
    };
    
    /**
     * @brief A set method to set the number of bins for a 1D histograms
     * @param[in] nbins the number of bins in the 1D histogram
     */
    void setNBins1D(unsigned int nbins)
    {
        nBins1D = nbins;
    };

    /**
     * @brief A set method to set the number of bins for a 2D histograms
     * @param[in] nbins the number of bins in the 2D histogram
     */
    void setNBins2D(unsigned int nbins)
    {
        nBins2D = nbins;
    };
    
    /**
     * @brief A set method to set the number of significant digits in the output
     * @param[in] significants_i the number of significant digits in the output
     */
    void setSignificants(unsigned int significants_i)
    {
        significants = significants_i;
    };
    
    /**
     * @brief A set method to set the size of the buffer used by the histograms
     * @param[in] histogramBufferSize_i the size of the buffer used by the histograms
     */
    void setHistogramBufferSize(unsigned int histogramBufferSize_i)
    {
        histogramBufferSize = histogramBufferSize_i;
    };
    
    /**
     * @brief A get method to get the number of MPI world size.
     * @return the size of the MPI world
     */    
    int getMPIWorldSize() 
    {
#ifdef _MPI
        return procnum;
#else
        return 1;
#endif
    }
    
private:
#if defined(BAT_HAS_TARGET_CONVERGENCE) && BAT_HAS_TARGET_CONVERGENCE
    void ResolveConvergenceAxis(ConvergenceTarget& target) override;
#endif
    bool outputPending = false;
    bool writeProductionChains = false;
    std::vector<std::string> staleOutputDiagnostics;

    /**
     * @brief The body of LogLikelihood(), which may throw if the model does.
     * @param[in] parameters the vector of the parameters that are being varied in the Monte Carlo
     * @return the loglikelihood
     */
    double ComputeLogLikelihood(const std::vector<double>& parameters);

    /**
     * @brief Counts a point rejected because the model threw. Prints the first few such points,
     * then a warning each time their number grows by a factor of ten. Each report gives the
     * message of the exception, what was being computed (the model update, an observable or the
     * prior) and the values of the varied parameters at the point.
     * @param[in] message the message of the exception
     * @param[in] inPrior true if the prior threw, false if the likelihood did
     * @param[in] pars the varied parameters at the point
     */
    void rejectThrowingPoint(const std::string& message, bool inPrior, const std::map<std::string, double>& pars);

    /**
     * @brief A get method to calculate the precision of the numbers in the Statistics file based on the rms.
     * @param[in] value the mean value
     * @param[in] rms the rms value
     * @return the number of digits of precision
     */
    int getPrecision(double value, double rms, int rmsPrecision = 2);
    
    /**
     * @brief A get method to format the numbers in the Statistics file.
     * @param[in] value the mean value
     * @param[in] rms the rms value
     * @param[in] rmsPrecision the precision of the rms value
     * @return a string containing the formatted number
     */
    std::string goodFormat(double value, double rms, int rmsPrecision = 2);

    /**
     * @brief A get method to format the rms in the Statistics file.
     * @param[in] rms the rms value
     * @param[in] rmsPrecision the number of significant digits of the rms
     * @return a string containing the formatted rms
     */
    std::string formatRMS(double rms, int rmsPrecision = 2);

    bool collectObservableWeight(const Observable& observable) const;
    void fillLogLikelihoodPlots(const std::map<std::string, double>& physicalParameters, double logLikelihood);

    /// Validate the axial stencil and compute the local gradient for HessianPoints.
    unsigned int checkHessianAxes(const std::vector<double>& point, bool adaptive,
            std::vector<double>& step, std::vector<double>& values, std::vector<double>& extrapolated);
    double distanceToPriorBoundary(unsigned i, double x) const;
    /// Warn once per coordinate if operators other than Q1 contribute to B mixing and the range sampled does not
    /// include both signs of the amplitude.
    void checkMixingRange();
    std::string oneSidedDMs, oneSidedDMd; ///< Varied B mixing coordinates with such a range, until the warning is given.
    double fKMin = 0., fKMax = 0.; ///< Original lattice prior bounds when fK is derived from PmunuTh.
    std::vector<const ModelParameter*> variedParameters; ///< Parameters in BAT coordinate order.
    std::vector<std::vector<unsigned long> > flatIntervalVisits; ///< Main-run samples in each interval of a disjoint flat prior, per parameter.
    std::vector<unsigned> disjointParameters() const; ///< Varied parameters with a disjoint flat prior.
    std::string disjointParameterNames() const;
    int flatInterval(unsigned i, double x) const; ///< Index of the interval of parameter i containing x, or -1.
    const std::vector<ModelParameter>& ModPars; ///< A vector of model parameters.
    const std::vector<CorrelatedGaussianParameters>& CGP; ///< A vector of correlated Gaussian parameters.
    boost::ptr_vector<Observable>& Obs_ALL; ///< A vector of all observables.
    std::vector<Observable2D>& Obs2D_ALL; ///< A vector of all pairs of observable for Observable2D.
    std::vector<CorrelatedGaussianObservables>& CGO; ///< A vector of correlated Gaussian observables.
    StandardModel* Mod; ///< A pointer to an abject of type Model.
    std::map<std::string, double> DPars; ///< A map between parameter names and their values.
    std::map<std::string, BCH1D> Histo1D; ///< A map between pointers to objects of type BCH1D (<a href="https://www.mppmu.mpg.de/bat/?page=home" target=blank>BAT</a>) and their given names.
    std::map<std::string, BCH2D> Histo2D; ///< A map between pointers to objects of type BCH2D (<a href="https://www.mppmu.mpg.de/bat/?page=home" target=blank>BAT</a>) and their given names.
    std::map<std::string, double> thMin; ///< A map between the name of a theory observable and its minimum value.
    std::map<std::string, double> thMax; ///< A map between the name of a theory observable and its maximum value.
    std::map<std::string, TPrincipal *> CorrelationMap; ///< A map between the name of a theory observable and its maximum value.
    std::vector<double> obval; ///< The vector of observable values.
    std::vector<double> obweight; ///< The vector of observable weights.
    unsigned int kwmax; ///< The number of observables whose weights are used for the MCMC.
    unsigned int kmax; ///< The number of observables.
    unsigned int kchainedObs; ///< The number of observables for which the chains should be written.
    unsigned int kwmcmc; ///< The number of TMCMC observables whose weights can be written.
    std::ostringstream HistoLog; ///< A stream to store the output messages from printing and checking histograms.
    int NumOfUsedEvents; ///< The number of events for which the model is successfully updated and hence used for the MCMC run.
    int NumOfDiscardedEvents; ///< The number of events for which the update of the model fails and these events are not used for the MCMC run.
    int NumOfThrowingEvents; ///< The number of discarded events for which the model threw an exception.
    int NextThrowingWarning; ///< The value of NumOfThrowingEvents at which the next warning is printed (0 while each message is still printed).
    const Observable* ObservableBeingComputed; ///< The observable whose weight ComputeLogLikelihood() is computing, NULL outside the loop over the observables.
    const CorrelatedGaussianObservables* CGOBeingComputed; ///< The correlated Gaussian observables whose weight ComputeLogLikelihood() is computing, NULL outside that loop.
    int rank; ///< Rank of the process for a MPI run. Value is 0 for a serial run.
    std::vector<double> derivativeSteps; ///< The finite-difference step of each parameter in the last call to computeHessian().
    std::vector<int> derivativeStepStatus; ///< The outcome of the last step calibration, per parameter.
    std::vector<double> hessianGradient; ///< The gradient of Function_h() at the point of the last call to computeHessian().
    double hessianCentreValue = 0.; ///< Function_h() at the point of the last call to computeHessian().
    double hessianNoise; ///< The noise of Function_h() used by the last call to refineHessianSoftDirections().
    std::shared_ptr<TMinuitMinimizer> parallelMinimizer; ///< The minimizer of the last findModeParallel(), separate from that of BAT.
    std::shared_ptr<ROOT::Math::IMultiGradFunction> parallelFunction; ///< The function minimized by the last findModeParallel(), with its gradient.
    TTree * hMCMCObservableTree; ///< A ROOT tree that contains the observables values and weight when the chains are written.
    TTree * hMCMCParameterTree; ///< A ROOT tree that contains the parameter values when the chains are written.
    std::vector<std::vector<double> > hMCMCObservables; ///< A vector of vectors containing the observables values of all the chains to be put into the ROOT tree.
    std::vector<std::vector<double> > hMCMCObservables_weight; ///< A vector of vectors containing the observables weight of all the chains to be put into the ROOT tree.
    std::vector<std::vector<double> > hMCMCParameters; ///< A vector of vectors containing the parameter values of all the chains to be put into the ROOT tree.
    std::vector<double> hMCMCTree_Observables; ///< A vector containing the observables values to be put into the ROOT tree.
    std::vector<double> hMCMCTree_Observables_weight; ///< A vector containing the observables weight to be put into the ROOT tree.
    std::vector<double> hMCMCTree_Parameters; ///< A vector containing the parameter values to be put into the ROOT tree.
    double hMCMCLogLikelihood; ///< A variable containing the LogLikelihood values to be put into the ROOT tree.
    double hMCMCLogProbability; ///< A variable containing the LogProbability values to be put into the ROOT tree.
    double hMCMCLogPriorProbability; ///< A variable containing the LogPriorProbability values to be put into the ROOT tree.
    unsigned int hMCMCReplica; ///< Walker identity written alongside the cold-chain slot.
    unsigned int cindex;///< An index to distinguish between succesive canvases used to draw histograms.
    std::ofstream ofi;
    std::vector<std::string> unknownParameters; ///< A vector to contain the unkenown parameters passed in the configuration file.
    bool printLogo; ///< A flag that is set to true for printing the logo on the histogram pdf.
    int nSmooth; ///< The number of times a 1D  histogram should be smoothed.
    int histogram2Dtype; ///< Type of 2D Histogram 1001 -> box pixel, 101 -> filled, 1 -> contour.
    bool noLegend; ///< A flag to toggle the histogram legends.
    bool PrintLoglikelihoodPlots; ///< A flag to toggle the printing of Parameters vs. Loglikelihood.
    bool WriteLogLikelihoodChain; ///< A flag to toggle the writing of Loglikelihood chains in the ROOT tree.
    bool WriteParametersChain; ///< A flag to toggle the writing of parameters chains in the ROOT tree.
    bool WriteMCMCweights; ///< A flag to toggle the writing of MCMC weights for TMCMC observables in the ROOT tree.
    double alpha2D;///< A number between 0. and 1. that sets the opacity level of 2D Histograms, 1. being fully opaque.
    int gIdx;
    int rIdx;
    unsigned int nBins1D; ///< The number of bins in a 1D histogram.
    unsigned int nBins2D; ///< The number of bins in a 2D histogram.
    int significants; /// < The number of significant digits in the Statistics File.
    TColor * HEPfit_green; /// < The colour green for HEPfit.
    TColor * HEPfit_red; /// < The colour red for HEPfit.
    unsigned int histogramBufferSize; /// < The size of the buffer used for the histograms.
    std::vector<double> par_at_LL_max; /// < vector to store the value of the parameters at maximum LogLikelihood;
    double LogLikelihood_max; /// < Maximum value of LogLikelihood
};

#endif

