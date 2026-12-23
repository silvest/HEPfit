/* 
 * Copyright (C) 2012 HEPfit Collaboration
 *
 *
 * For the licensing terms see doc/COPYING.
 */

#include "MonteCarlo.h"
#include "ParallelTemperingConfig.h"
#include "WarmupConfig.h"
#include "ProposalConfig.h"
#include "ModelFactory.h"
#include "ThObsFactory.h"
#include <BAT/BCParameter.h>
#include <TSystem.h>
#include <BAT/BCAux.h>
#include <BAT/BCLog.h>
#include <boost/io/ios_state.hpp>
#ifdef _MPI
#include <mpi.h>
#endif
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <locale>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <ctime>
#include <iostream>
#include <iomanip>

namespace {

template<class Engine>
auto setFactorizedPreRun(Engine& engine, unsigned int iterations, int)
    -> decltype(engine.SetNIterationsPreRunFactorized(iterations), void())
{
    engine.SetNIterationsPreRunFactorized(iterations);
}

template<class Engine>
void setFactorizedPreRun(Engine&, unsigned int iterations, long)
{
    if (iterations != 0)
        throw std::runtime_error("NIterationsPreRunFactorized requires a BAT build with factorized prerun support.");
}

template<class Engine>
auto getFactorizedPreRun(const Engine& engine, int)
    -> decltype(engine.GetNIterationsPreRunFactorized())
{
    return engine.GetNIterationsPreRunFactorized();
}

template<class Engine>
unsigned int getFactorizedPreRun(const Engine&, long)
{
    return 0;
}

/// Interval-jump statistics of the run writing `outFile` (".root"), with or without PT.
/// One suffix for both modes keeps the name a function of the ROOT prefix alone, so job
/// tags cannot collide (an ordinary run tagged "_pt" and an untagged PT run). It is also
/// the file BAT clears by itself, at MCMC initialization, for a PT run with diagnostics
/// and jumps off: prefix + "_" + "pt_interval_jumps.csv".
std::string intervalJumpStatisticsFile(const std::string& outFile)
{
    return outFile.substr(0, outFile.size() - 5) + "_pt_interval_jumps.csv";
}

std::string gapFillStatisticsFile(const std::string& outFile)
{
    return outFile.substr(0, outFile.size() - 5) + "_pt_gap_fill.csv";
}

#ifdef HEPFIT_BAT_HAS_PT_GAP_FILL
static_assert(BCEngineMCMC::kGapFillEvaluation == 6., "the MPI workers answer code 6 with the log-likelihood alone");
#endif

}

MonteCarlo::MonteCarlo(
        ModelFactory& ModelF, ThObsFactory& ThObsF,
        const std::string& ModelConf_i,
        const std::string& MonteCarloConf_i,
        const std::string& OutFile_i,
        const std::string& JobTag_i,
        const std::string& FileIn_i)
: myInputParser(ModelF, ThObsF), MCEngine(ModPars, Obs, Obs2D, CGO, CGP) {
    ModelConf = ModelConf_i;
    MCMCConf = MonteCarloConf_i;
    JobTag = JobTag_i;
    FileIn = FileIn_i;
    if (OutFile_i.compare("") == 0) OutFile = "MCout" + JobTag + ".root";
    else OutFile = OutFile_i + JobTag + ".root";
    ObsDirName = "Observables" + JobTag;
    FindModeWithMinuit = false;
    RunMinuitOnly = false;
    ParallelMinuit = false;
    ComputeHessianOnly = false;
    CrossCheckHessian = false;
    HessianRelativeStep = HESSIAN_RELSTEP;
    AdaptiveHessianStep = true;
    HessianTarget = HESSIAN_TARGET;
    RefineHessianSoftDirections = false;
    HessianSoftThreshold = HESSIAN_SOFTTHRESHOLD;
    HessianSoftTarget = 0.;
    HessianSoftPasses = 2;
    HessianPoints = "";
    CalculateNormalization = "false";
    NIterationNormalizationMC = 0;
    PrintAllMarginalized = false;
    PrintCorrelationMatrix = false;
    PrintKnowledgeUpdatePlots = false;
    PrintParameterPlot = false;
    PrintTrianglePlot = false;
    WritePreRunData = false;
    checkrun = false;
    writechains = false;
    parallelTempering = false;
    ptDiagnostics = true;
    writeMCMCweights = false;
}

MonteCarlo::~MonteCarlo() 
{
    Obs.clear();
    boost::ptr_vector<Observable>().swap(Obs);
}

void MonteCarlo::TestRun(int rank) {
    if (checkrun == true) {
        if (rank == 0) throw std::runtime_error("ERROR: MonteCarlo::TestRun() cannot be called after calling MonteCarlo::Run().\n");
        else sleep (2);
    } else {
        checkrun = true;
    }

    if (rank == 0) {
        ModelName = myInputParser.ReadParameters(ModelConf, rank, ModPars, Obs, Obs2D, CGO, CGP);
        std::map<std::string, double> DP;
        if (Obs.size() == 0 && CGO.size() == 0) throw std::runtime_error("\nMonteCarlo::TestRun(): No observables or correlated Gaussian observables defined in SomeModel.conf file\n");

        for (std::vector<ModelParameter>::iterator it = ModPars.begin(); it < ModPars.end(); it++) {
            if (it->IsCorrelated()) {
                for (unsigned int i = 0; i < CGP.size(); i++) {
                    if (CGP[i].getName().compare(it->getCgp_name()) == 0) {
                        std::string index = it->getname().substr(CGP[i].getName().size());
                        long int lindex = strtol(index.c_str(), NULL, 10);
                        if (lindex > 0)
                            DP[CGP[i].getPar(lindex - 1).getname()] = CGP[i].getPar(lindex - 1).getave();
                        else {
                            std::stringstream out;
                            out << it->getname();
                            throw std::runtime_error("MonteCarlo::Run(): " + out.str() + "seems to be part of a CorrelatedGaussianParameters object, but I couldn't find the corresponding object");
                        }
                    }
                }
            } else
                DP[it->getname()] = it->getave();
        }
        
        if (!myInputParser.getModel()->Init(DP)) {
            if (myInputParser.getModel()->getmissingModelParameters().size() > 0) {
                std::cout << "\nPlease set the following parameters in the model configuration files:\n" << std::endl;
                std::vector<std::string> missingParameters = myInputParser.getModel()->getmissingModelParameters(); // Store the result in a variable to avoid dangling pointer warning 
                for (std::vector<std::string>::iterator it = missingParameters.begin(); it != missingParameters.end(); it++) {
                    std::cout << "ModelParameter\t" << *it << std::endl;
                }
                std::cout << std::endl;
                myInputParser.getModel()->getmissingModelParameters().clear();
            }
            if (rank == 0) throw std::runtime_error("ERROR: Parameter(s) missing in model initialization. \n");
            else sleep (2);
        }
        std::vector<std::string> unknownParameters = myInputParser.getModel()->getUnknownParameters();
        if (unknownParameters.size() > 0 && rank == 0) {
            std::cout << "\n" << std::endl;
            for (std::vector<std::string>::iterator it = unknownParameters.begin(); it != unknownParameters.end(); it++)
                std::cout << "WARNING: unknown parameter " << *it << " not added to MCMC Test Run" << std::endl;
        }
        if (Obs.size() > 0) std::cout << "\nObservables: \n" << std::endl;
        for (boost::ptr_vector<Observable>::iterator it = Obs.begin(); it < Obs.end(); it++) {
            double th = it->computeTheoryValue();
            std::cout << it->getName() << " = " << th << std::endl;
        }

        if (CGO.size() > 0) std::cout << "\nCorrelated Gaussian Observables: \n" << std::endl;
        for (std::vector<CorrelatedGaussianObservables>::iterator it1 = CGO.begin(); it1 < CGO.end(); it1++) {
            std::cout << it1->getName() << ":" << std::endl;
            std::vector<Observable> ObsInCGO = it1->getObs();
            for (std::vector<Observable>::iterator it2 = ObsInCGO.begin(); it2 < ObsInCGO.end(); it2++) {
                double th = it2->computeTheoryValue();
                std::cout << it2->getName() << " = " << th << std::endl;
            }
            std::cout << std::endl;
        }
    }
}

void MonteCarlo::Run(const int rank) {
    if (checkrun == true) {
        if (rank == 0) throw std::runtime_error("ERROR: MonteCarlo::Run() cannot be called after calling MonteCarlo::TestRun().\n");
        else sleep(2);
    } else {
        checkrun = true;
    }
    
    try {

        /* set model parameters */
        ModelName = myInputParser.ReadParameters(ModelConf, rank, ModPars, Obs, Obs2D, CGO, CGP);
        int buffsize = 0;
        std::map<std::string, double> DP;
        for (std::vector<ModelParameter>::iterator it = ModPars.begin(); it < ModPars.end(); it++) {
                if (!it->IsFixed())
                    buffsize++;
                if (it->IsCorrelated()) {
                    for (unsigned int i = 0; i < CGP.size(); i++) {
                        if (CGP[i].getName().compare(it->getCgp_name()) == 0) {
                            std::string index = it->getname().substr(CGP[i].getName().size());
                            long int lindex = strtol(index.c_str(), NULL, 10);
                            if (lindex > 0)
                                DP[CGP[i].getPar(lindex - 1).getname()] = CGP[i].getPar(lindex - 1).getave();
                            else {
                                std::stringstream out;
                                out << it->getname();
                                throw std::runtime_error("MonteCarlo::Run(): " + out.str() + "seems to be part of a CorrelatedGaussianParameters object, but I couldn't find the corresponding object");
                            }
                        }
                    }
                } else
                    DP[it->getname()] = it->getave();
            }
        if (buffsize == 0){
            if (rank == 0) throw std::runtime_error("No parameters being varied. Aborting MCMC run.\n");
            else sleep(2);
        }
        buffsize++;
        if (!myInputParser.getModel()->Init(DP)) {
            if (myInputParser.getModel()->getmissingModelParameters().size() > 0) {
                if (rank == 0) std::cout << "\nPlease set the following parameters in the model configuration files:\n" << std::endl;
                std::vector<std::string> missingParameters = myInputParser.getModel()->getmissingModelParameters(); // Store the result in a variable to avoid dangling pointer warning
                for (std::vector<std::string>::iterator it = missingParameters.begin(); it != missingParameters.end(); it++) {
                    if (rank == 0) std::cout << "ModelParameter\t" << *it << std::endl;
                }
                std::cout << std::endl;
                myInputParser.getModel()->getmissingModelParameters().clear();
            }
        
            if (rank == 0) throw std::runtime_error("\nERROR: " + ModelName + " cannot be initialized.\n");
            else sleep(2);
        }
        int discardbuffer = 0;
        std::vector<std::string> unknownParameters = myInputParser.getModel()->getUnknownParameters();
        for (std::vector<ModelParameter>::iterator it = ModPars.begin(); it < ModPars.end(); it++) {
            if (std::find(unknownParameters.begin(), unknownParameters.end(), it->getname()) != unknownParameters.end()) {
                if (!it->IsFixed()) {
                    discardbuffer++;
                    if (rank == 0) std::cout << "\nWARNING: " << it->getname() << " is varied in the configuration file even though it is an unknown parameter.\n";
                }
            }
        }
        buffsize = buffsize - discardbuffer;
        if (buffsize == 1){
            if (rank == 0) throw std::runtime_error("No relevant parameters being varied. Aborting MCMC run.\n");
            else sleep(2);
        }

        /* create a directory for outputs */
        if (rank == 0) {
            FileStat_t info;
            if (gSystem->GetPathInfo(ObsDirName.c_str(), info) != 0) {
                if (gSystem->MakeDirectory(ObsDirName.c_str()) == 0) std::cout << ObsDirName << " directory has been created." << std::endl;
                else throw std::runtime_error("ERROR: " + ObsDirName + " directory cannot be created.\n");
            }
        }

        MCEngine.SetName(ModelName.c_str());
        MCEngine.Initialize(myInputParser.getModel());
        MCEngine.SetInitialPositionAttemptLimit(10000);   

        if (rank == 0) ParseMCMCConfig(MCMCConf);
#ifdef _MPI
        // Every rank must use the same observable and weight layout for the gather.
        int collectWeights = writeMCMCweights;
        MPI_Bcast(&collectWeights, 1, MPI_INT, 0, MPI_COMM_WORLD);
        writeMCMCweights = collectWeights != 0;
        double *recvbuff = new double[buffsize];
#endif
        MCEngine.setWriteMCMCweights(writeMCMCweights);

        if (rank != 0) {
#ifdef _MPI
            double **sendbuff = new double*[1];
            sendbuff[0] = new double[1];

            std::vector<double> pars;
            const int obsbuffsize = MCEngine.getObservableBufferSize();
            std::vector<double> observableBuffer(obsbuffsize);

            while (true) {
                MPI_Scatter(sendbuff[0], buffsize, MPI_DOUBLE, recvbuff, buffsize, MPI_DOUBLE, 0, MPI_COMM_WORLD);

                if (recvbuff[0] == 0.) { // do nothing and return ll
                    double ll = log(0.);
                    MPI_Gather(&ll, 1, MPI_DOUBLE, sendbuff[0], 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
                } else if (recvbuff[0] == 1.) { //compute log likelihood
                    pars.assign(recvbuff + 1, recvbuff + buffsize);
                    double ll = MCEngine.LogEval(pars);
                    MPI_Gather(&ll, 1, MPI_DOUBLE, sendbuff[0], 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
                } else if (recvbuff[0] == 6.) { // PT gap filling: the log-likelihood alone, for a point
                    // inside a gap of a flat_intervals prior; rank 0 adds the prior of the hot target.
                    pars.assign(recvbuff + 1, recvbuff + buffsize);
                    double ll = MCEngine.LogLikelihood(pars);
                    MPI_Gather(&ll, 1, MPI_DOUBLE, sendbuff[0], 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
                } else if (recvbuff[0] == 4.) { // compute LogLikelihood + LogAPrioriProbability
                    pars.assign(recvbuff + 1, recvbuff + buffsize);
                    double fh = MCEngine.Function_h(pars);
                    MPI_Gather(&fh, 1, MPI_DOUBLE, sendbuff[0], 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
                } else if (recvbuff[0] == 2. || recvbuff[0] == 3.) {
                    if (recvbuff[0] == 2.) {
                        pars.assign(recvbuff + 1, recvbuff + buffsize);
                        MCEngine.fillObservableBuffer(pars, observableBuffer.data());
                    }
                    MPI_Gather(observableBuffer.data(), obsbuffsize, MPI_DOUBLE, sendbuff[0], obsbuffsize, MPI_DOUBLE, 0, MPI_COMM_WORLD);
                } else if (recvbuff[0] == 5.) { // send the event counters (collectMPIEventCounters())
                    double counters[2] = {(double) MCEngine.getNumOfUsedEvents(), (double) MCEngine.getNumOfDiscardedEvents()};
                    MPI_Gather(counters, 2, MPI_DOUBLE, sendbuff[0], 2, MPI_DOUBLE, 0, MPI_COMM_WORLD);
                } else if (recvbuff[0] == -1.)
                    break;
                else {
                    std::cout << "recvbuff = " << recvbuff[0] << " rank " << rank << std::endl;
                    throw std::runtime_error("MonteCarlo::Run(): error in MPI message!\n");
                }
            }
            delete [] sendbuff[0];
            delete [] sendbuff;
#endif
        } else {
            if (!RunMinuitOnly && !ComputeHessianOnly) std::cout << std::endl << "\nRunning in MonteCarlo mode...\n" << std::endl;
            else if (RunMinuitOnly) std::cout << std::endl << "\nRunning Minuit Minimizer..." << std::endl;
            else if (!HessianPoints.empty()) std::cout << "\nComputing Hessians at points from " << HessianPoints << std::endl;
            else std::cout << std::endl << "\nComputing the Hessian for central values of the input parameters..." << std::endl;
            std::cout << std::endl;
            if (ModPars.size() > 0) std::cout << ModPars.size() - unknownParameters.size() << " parameters defined." << std::endl;
            if (Obs.size() > 0) std::cout << Obs.size() << " observables defined." << std::endl;
            if (Obs2D.size() > 0) std::cout << Obs2D.size() << " 2D observables defined." << std::endl;
            if (CGO.size() > 0) std::cout << CGO.size() << " correlated gaussian observables defined:" << std::endl;
            for (std::vector<CorrelatedGaussianObservables>::iterator it1 = CGO.begin();
                    it1 != CGO.end(); ++it1)
                std::cout << "  " << it1->getName() << " containing "
                << it1->getObs().size() << " observables." << std::endl;
            std::cout << std::endl;
                                  
            if (RunMinuitOnly) {
                BCLog::OpenLog(("MinuitMinimizationResults" + JobTag + ".txt").c_str(), BCLog::debug, BCLog::debug);
                RedirectHandle_t * rHandle = NULL;
                gSystem->RedirectOutput(("MinuitMinimizationResults" + JobTag + ".txt").c_str(), "a", rHandle);
                std::time_t ti = std::time(NULL);
#if __GNUC__ >= 5 || defined __clang__
                std::cout << "\nMinuit Minimization started at " << std::put_time(std::localtime(&ti), "%c %Z") << " (" << ti << "s since the Epoch)" << "\n" << std::endl;
#else
                char mitime[128];
                strftime(mitime,sizeof(mitime),"%c %Z", std::localtime(&ti));
                std::cout << "\nMinuit Minimization started at " << mitime << " (" << ti << "s since the Epoch)" << "\n" << std::endl;
#endif      
                std::cout << "          " <<std::endl;
                MCEngine.warnAboutMinuitInDisjointPriors();
                if (ParallelMinuit)
                    RunParallelMinuit();
                else {
                    std::cout << "\t\t*** Minimizer Options ***" << std::endl;
                    MCEngine.GetMinuit().Options().Print();
                    std::cout << "          " <<std::endl;
                    auto start = MCEngine.GetParameters().GetRangeCenters();
                    if (MCEngine.applyFlatIntervalCenters(start))
                        MCEngine.FindMode(start);
                    else
                        MCEngine.FindMode();
                    std::ofstream(("Minuit_results" + JobTag + ".txt").c_str()) << MCEngine.writeMinuitResults();
                }
                std::time_t tf = std::time(NULL);
#if __GNUC__ >= 5 || defined __clang__
                std::cout << "\nMinuit Minimization ended at " << std::put_time(std::localtime(&tf), "%c %Z") << " (" << tf << "s since the Epoch)" << "\n" << std::endl;
#else
                char mftime[128];
                strftime(mitime,sizeof(mftime),"%c %Z", std::localtime(&tf));
                std::cout << "\nMinuit Minimization ended at " << mftime << " (" << tf << "s since the Epoch)" << "\n" << std::endl;
#endif                
                gSystem->RedirectOutput(0);
                BCLog::OutSummary(("Minuit results printed in MinuitMinimizationResults" + JobTag + ".txt").c_str());
                BCLog::SetPrefix(false);
                BCLog::OutSummary("");
                BCLog::SetPrefix(true);
                BCLog::CloseLog();               
                MCEngine.GetMinuit().PrintResults();
                std::cout << std::endl;
#ifdef _MPI
                terminateMPIWorkers(buffsize);
#endif
                return;
            }
            else if (ComputeHessianOnly) {
                const std::string logName = "HessianComputationResults" + JobTag + ".txt";
                if (!HessianPoints.empty()) {
                    try {
                        // BAT's screen messages and the engine's progress both use cout.
                        // Give them one writer and restore cout even when a point fails.
                        std::ofstream log(logName);
                        if (!log) throw std::runtime_error("HessianPoints: cannot open " + logName);
                        boost::io::ios_rdbuf_saver redirect(std::cout, log.rdbuf());
                        RunHessianPoints();
                        if (!std::cout.flush()) throw std::runtime_error("HessianPoints: cannot write " + logName);
                    } catch (...) {
#ifdef _MPI
                        terminateMPIWorkers(buffsize);
#endif
                        throw;
                    }
                    BCLog::OutSummary(("Hessians written to HessianPointsResults" + JobTag + ".txt").c_str());
#ifdef _MPI
                    terminateMPIWorkers(buffsize);
#endif
                    return;
                }
                BCLog::OpenLog(logName.c_str(), BCLog::debug, BCLog::debug);
                RedirectHandle_t * rHandle = NULL;
                gSystem->RedirectOutput(logName.c_str(), "a", rHandle);
                std::vector<double> point;
                unsigned int Npars = MCEngine.GetNParameters();
                for (unsigned int i = 0; i < Npars; i++)
                    point.push_back(MCEngine.GetParameter(i).GetPriorMean());
                MCEngine.applyFlatIntervalCenters(point);
                for (unsigned int i = 0; i < Npars; i++)
                    std::cout << "Parameter " << MCEngine.GetParameter(i).GetName() << " = " << point[i] << std::endl;
                /* The refinement keeps the stiff block of the first pass and starts from
                   its eigenvectors. Fixed steps are set by the width of the prior, not of
                   the posterior, so they bias both wherever the posterior is not quadratic
                   over them, and nothing downstream detects it. */
                if (RefineHessianSoftDirections && !AdaptiveHessianStep)
                    BCLog::OutWarning("MonteCarlo::Run(): RefineHessianSoftDirections with AdaptiveHessianStep false: the refinement keeps the stiff block of the first pass, whose fixed steps are biased, with no warning, wherever the posterior is not quadratic over them. Use AdaptiveHessianStep true, with a larger HessianTarget for larger steps.");
                /* The whole matrix at once: symmetric by construction, and its
                   2 N^2 + 2 N + 1 evaluations of the model are distributed over the
                   MPI ranks waiting in the worker loop above. */
                gslpp::matrix<double> Hessian(-MCEngine.computeHessian(point, HessianRelativeStep, AdaptiveHessianStep, HessianTarget));

                if (AdaptiveHessianStep) {
                    const std::vector<double>& hstep = MCEngine.getDerivativeSteps();
                    const std::vector<int>& hstat = MCEngine.getDerivativeStepStatus();
                    std::cout << std::endl << "Calibrated finite-difference steps:" << std::endl;
                    for (unsigned int i = 0; i < Npars; i++) {
                        std::cout << "  " << MCEngine.GetParameter(i).GetName() << "  step = " << hstep.at(i);
                        if (hstat.at(i) == 2) std::cout << "   (flat over the range of the parameter)";
                        else if (hstat.at(i) == 3) std::cout << "   (the model could not be evaluated at any step)";
                        std::cout << std::endl;
                    }
                    std::cout << std::endl;
                }

                /* The first pass, kept for the cross-check with the legacy stencil. Each
                   pass of the refinement steps along the eigenvectors of the last; the
                   noise of the log posterior is measured once, on the first pass. */
                gslpp::matrix<double> FirstPass(Hessian);
                if (RefineHessianSoftDirections)
                    for (unsigned int pass = 0; pass < HessianSoftPasses; pass++) {
                        if (HessianSoftPasses > 1)
                            std::cout << std::endl << "Refinement, pass " << pass + 1 << " of " << HessianSoftPasses << ":" << std::endl;
                        Hessian = MCEngine.refineHessianSoftDirections(point, Hessian, HessianSoftThreshold, HessianSoftTarget,
                                pass == 0 ? 0. : MCEngine.getHessianNoise());
                    }

                std::vector<double> n;
                for (unsigned int i = 0; i < Npars; i++) {
                    n.push_back(sqrt(fabs(Hessian(i, i))));
                    std::cout << "Sqrt(|Hessian(" << MCEngine.GetParameter(i).GetName() << "," << MCEngine.GetParameter(i).GetName() << ")|) = " << n[i] << std::endl;
                }
                
                std::cout << " " << std::endl;           
                std::cout << "( NormHessian(i,j) = Hessian(i,j)/Sqrt(|Hessian(i,i) x Hessian(j,j)|) )" << std::endl;
                std::cout << " " << std::endl;
                
                for (unsigned int i = 0; i < Npars; i++)
                    for (unsigned int j = i; j < Npars; j++)
                        std::cout << "NormHessian(" << MCEngine.GetParameter(i).GetName() << "," << MCEngine.GetParameter(j).GetName() << ") = " << Hessian(i, j)/n[i]/n[j] << std::endl;

                if (CrossCheckHessian) CompareHessianWithLegacy(point, FirstPass);
                
                std::cout << std::endl; 
                std::cout << " ---------------------------------------------------------- "<< std::endl;
                std::cout << " Full Hessian matrix as observable"<< std::endl;
                std::cout << std::endl;   
                                
                std::streamsize ss_prec = std::cout.precision();
                
                // Increase precision
                std::cout << std::setprecision(15);
                
                // Centred at the point where the Hessian was computed
                std::cout << "ObservablesWithCovarianceInverse Hessian "<<Npars<< std::endl;
                for (unsigned int i = 0; i < Npars; i++) {
                    std::cout << "Observable " << MCEngine.GetParameter(i).GetName() << "_Hess  " << MCEngine.GetParameter(i).GetName()<< "    " << MCEngine.GetParameter(i).GetName() << "  1. -1. MCMC weight  " << point[i] << "  1.  0." << std::endl;
                }
                
                for (unsigned int i = 0; i < Npars; i++){
                        // Write the entries of each row consecutively 
                        for (unsigned int j = 0; j < Npars; j++) {                        
                            std::cout << Hessian(i, j) << "  ";
                        }
                        // Next row
                        std::cout << std::endl;
                }
                                
                // Restore original precision
                std::cout << std::setprecision(ss_prec);
                
#ifdef _MPI
                terminateMPIWorkers(buffsize);
#endif
                return;
            }

  
            MCEngine.CreateHistogramMaps();
            
            std::time_t ti = std::time(NULL);
#if __GNUC__ >= 5 || defined __clang__
            std::cout << "\nMCMC run started at " << std::put_time(std::localtime(&ti), "%c %Z") << " (" << ti << "s since the Epoch)" << "\n" << std::endl;
#else
            char mitime[128];
            strftime(mitime,sizeof(mitime),"%c %Z", std::localtime(&ti));
            std::cout << "\nMCMC run started at " << mitime << " (" << ti << "s since the Epoch)" << "\n" << std::endl;
#endif
            // open log file
            BCLog::OpenLog(("log" + JobTag + ".txt").c_str(), BCLog::debug, BCLog::debug);
            // run the MCMC and marginalize w.r.t. to all parameters
            MCEngine.BCIntegrate::SetNbins(NBINSMODELPARS);
            MCEngine.SetMarginalizationMethod(BCIntegrate::kMargMetropolis);
            if (!FileIn.empty())
                MCEngine.LoadMCMC(FileIn);
            MCEngine.warnAboutFlatIntervalGaps();
            MCEngine.MarginalizeAll();
#ifdef HEPFIT_BAT_HAS_CONVERGENCE_CHECKS
            // Preserve the chains for diagnosis, but never publish the ordinary
            // fit products or return a successful job on a failed posterior check.
            const auto& status = MCEngine.GetPreRunStatus();
            bool reject = status.posterior_convergence_assessed && !status.posterior_convergence_passed;
#if defined(BAT_HAS_TARGET_CONVERGENCE) && BAT_HAS_TARGET_CONVERGENCE
            if (status.targeted) {
                reject = !status.posterior_convergence_assessed || !status.production_accepted;
                BCLog::OutSummary("Selected marginals: " + status.production_decision);
                if (!reject && !status.posterior_convergence_passed)
                    BCLog::OutWarning("Only the selected marginals were accepted. Check the convergence CSV before using any other results.");
            }
#endif
            if (reject) {
                bool saved = false;
                try {
                    saved = MCEngine.WriteFailedProductionHistograms();
                } catch (const std::exception& error) {
                    BCLog::OutError(std::string("Cannot save rejected production histograms: ") + error.what());
                }
                MCEngine.CloseOutputFile();
                BCLog::CloseLog();
                BCLog::OpenLog(("MonteCarlo_results" + JobTag + ".txt").c_str(), BCLog::summary, BCLog::nothing);
                MCEngine.PrintSummary();
                BCLog::CloseLog();
                throw std::runtime_error("Production convergence checks failed: do not use this fit for inference. See " +
                                         OutFile.substr(0, OutFile.size() - 5) + "_convergence.csv. " +
                                         (saved ? "Diagnostic histograms are in " + OutFile + " under failed_production/"
                                                : "Failed to write all diagnostic histograms") +
                                         (writechains ? ". The ROOT chain is kept for diagnosis only."
                                                      : ". Set WriteChain true to keep the chain for diagnosis."));
            }
#endif
#ifdef HEPFIT_BAT_HAS_PT
            if (parallelTempering && ptDiagnostics) {
                const std::string prefix = OutFile.substr(0, OutFile.size() - 5) + "_";
                MCEngine.WriteParallelTemperingDiagnostics(prefix + "pt_swaps.csv");
                MCEngine.WriteParallelTemperingTransport(prefix);
            }
#endif
            std::time_t tf = std::time(NULL);
#if __GNUC__ >= 5 || defined __clang__
            std::cout << "\nMCMC run ended at  " << std::put_time(std::localtime(&tf), "%c %Z") << " (" << tf << "s since the Epoch)" << std::endl;
#else
            char mftime[128];
            strftime(mftime,sizeof(mftime),"%c %Z", std::localtime(&tf));
            std::cout << "\nMCMC run ended at " << mftime << " (" << tf << "s since the Epoch)" << "\n" << std::endl;
#endif            
            int hour = (tf-ti)/3600;
            int min = ((tf-ti)%3600) / 60;
            int sec = ((tf-ti)%3600) % 60;
            std::cout << "Time taken by the MCMC run: ";
            std::cout << std::setfill('0') << std::setw(2) << hour << ":"; 
            std::cout << std::setfill('0') << std::setw(2) << min  << ":" ;
            std::cout << std::setfill('0') << std::setw(2) << sec   << "\n" << std::endl;

            // find mode using the best fit parameters as start values
            if (FindModeWithMinuit && ParallelMinuit)
                RunParallelMinuit();
            else if (FindModeWithMinuit) {
                MCEngine.FindMode(MCEngine.GetBestFitParameters());
                std::ofstream(("Minuit_results" + JobTag + ".txt").c_str()) << MCEngine.writeMinuitResults();
            }

            // draw all marginalized distributions into a pdf file
            if (PrintAllMarginalized) MCEngine.PrintAllMarginalized(("MonteCarlo_plots" + JobTag + ".pdf").c_str());
           
            // print histograms
            MCEngine.PrintHistogram(OutFile, ObsDirName);

            // draw the correlation matrix into a pdf file and make the tex files
            if (PrintCorrelationMatrix) {
                MCEngine.PrintCorrelationMatrix(("CorrelationMatrix" + JobTag + ".pdf").c_str());
                MCEngine.PrintCorrelationMatrix(("CorrelationMatrix" + JobTag + ".tex").c_str());
                MCEngine.PrintCorrelationMatrixToLaTeX(("ParameterCorrelations" + JobTag + ".tex").c_str());
            }
            
            // print comparisons of the prior knowledge to the posterior knowledge 
            // for all parameters into a pdf file
            if (PrintKnowledgeUpdatePlots) MCEngine.PrintKnowledgeUpdatePlots(("ParamUpdate" + JobTag + ".pdf").c_str());

            // draw an overview plot of the parameters into a pdf file
            if (PrintParameterPlot) MCEngine.PrintParameterPlot(("ParamSummary" + JobTag + ".pdf").c_str());

            MCEngine.WriteMarginalizedDistributions(OutFile, "UPDATE");

            // print logs for the histograms of the observables into a text file
            std::ofstream outHistoLog;
            outHistoLog.open((ObsDirName + "/HistoLog" + JobTag + ".txt").c_str(), std::ios::out);
            outHistoLog << MCEngine.getHistoLog();
            outHistoLog.close();

            // print statistics for the theory values of the observables into a text file
            std::ofstream outStatLog;
            outStatLog.open((ObsDirName + "/Statistics" + JobTag + ".txt").c_str(), std::ios::out);
            outStatLog << MCEngine.computeStatistics();
            outStatLog.close();
            
            // print global mode and scale factors for the 1st chain into a text file
            if (WritePreRunData) {
                std::ofstream outPreRun;
                outPreRun.open(("PreRun" + JobTag + ".txt").c_str(), std::ios::out);
                outPreRun << MCEngine.writePreRunData();
                outPreRun.close();
            }

            /* Number of events (summed over the MPI ranks, which evaluate the likelihood in parallel) */
            double usedEvents = MCEngine.getNumOfUsedEvents(), discardedEvents = MCEngine.getNumOfDiscardedEvents();
#ifdef _MPI
            collectMPIEventCounters(buffsize, usedEvents, discardedEvents);
#endif
            std::stringstream ss;
            ss << ""; 
            BCLog::SetPrefix(false);
            BCLog::OutSummary(ss.str().c_str());
            BCLog::SetPrefix(true);
            ss << "Number of used events: " << std::fixed << std::setprecision(0) << usedEvents;
            BCLog::OutSummary(ss.str().c_str());
            ss.str("");
            ss << "Number of discarded events: " << discardedEvents << "\n";
            BCLog::OutSummary(ss.str().c_str());
            // close log file
            BCLog::CloseLog();
            
            // print results of the analysis into a text file
            BCLog::SetPrefix(false);
            BCLog::OpenLog(("MonteCarlo_results" + JobTag + ".txt").c_str(), BCLog::summary, BCLog::nothing);
            MCEngine.PrintSummary();
            BCLog::CloseLog();
            
            // Calculate and print normalization        
            if (CalculateNormalization.compare("false") != 0) {
                std::ofstream outStatLog;
                outStatLog.open((ObsDirName + "/Statistics" + JobTag + ".txt").c_str(), std::ios::app);
                
                if (CalculateNormalization.compare("LME") == 0) {
                    // Make sure mode is found by MINUIT for normalization computation.
                    if (!FindModeWithMinuit) MCEngine.FindMode(MCEngine.GetBestFitParameters());
                    const std::string notApplicable = MCEngine.lmeNotApplicable(MCEngine.GetBestFitParameters());
                    if (notApplicable.empty())
                        outStatLog << "\nNormalization for " << ModelName.c_str() << ": " << MCEngine.computeNormalizationLME() << "\n" << std::endl;
                    else {
                        BCLog::OutWarning("LME normalization not computed: " + notApplicable);
                        outStatLog << "\nNormalization for " << ModelName.c_str() << " (LME) not computed: " << notApplicable << "\n" << std::endl;
                    }
                } 
                else if (CalculateNormalization.compare("MC") == 0) {
                    std::vector<double> normalizationMC = MCEngine.computeNormalizationMC(NIterationNormalizationMC);
                    outStatLog << "\nNormalization for " << ModelName.c_str() << ": " << normalizationMC[0] << " +- " << normalizationMC[1] << "\n" << std::endl;
                }
                else 
                    throw std::runtime_error(("\n ERROR: Normalization method " + CalculateNormalization + " not implemented.\n").c_str());
                
                outStatLog.close();
            }
            
            // Print the triangle plot (the size of the file is quite large for large number of parameters).
            // this is done last for now since BAT sometimes crashes while doing this. Did not look for the fix.
            if (PrintTrianglePlot) {
                BCLog::OpenLog(("log_CorrelationPlots" + JobTag + ".txt").c_str(), BCLog::debug, BCLog::debug);
                MCEngine.PrintCorrelationPlot("CorrelationPlots" + JobTag + ".pdf");
                BCLog::CloseLog();
            }
            
            
#ifdef _MPI
            terminateMPIWorkers(buffsize);
#endif
        }
#ifdef _MPI
        delete [] recvbuff;
#endif
    } catch (std::string message) {
        std::cerr << message << std::endl;
        exit(EXIT_FAILURE);
    }
}

#ifdef _MPI
void MonteCarlo::terminateMPIWorkers(int buffsize)
{
    int procnum = MCEngine.getMPIWorldSize();
    double ** sendbuff = new double *[procnum];
    sendbuff[0] = new double[procnum * buffsize];
    for (int il = 1; il < procnum; il++) {
        sendbuff[il] = sendbuff[il - 1] + buffsize;
        sendbuff[il][0] = -1.; //Exit command
    }
    double * recvbuff = new double[buffsize];
    MPI_Scatter(sendbuff[0], buffsize, MPI_DOUBLE, recvbuff, buffsize, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    delete [] recvbuff;
    delete [] sendbuff[0];
    delete [] sendbuff;
}

void MonteCarlo::collectMPIEventCounters(int buffsize, double& used, double& discarded)
{
    int procnum = MCEngine.getMPIWorldSize();
    std::vector<double> sendbuff(procnum * buffsize, 0.);
    for (int il = 1; il < procnum; il++)
        sendbuff[il * buffsize] = 5.; // 5 = send the event counters
    std::vector<double> recvbuff(buffsize);
    MPI_Scatter(&sendbuff[0], buffsize, MPI_DOUBLE, &recvbuff[0], buffsize, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    double counters[2] = {used, discarded}; // rank 0's own counters
    std::vector<double> gathbuff(2 * procnum, 0.);
    MPI_Gather(counters, 2, MPI_DOUBLE, &gathbuff[0], 2, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    used = 0.;
    discarded = 0.;
    for (int il = 0; il < procnum; il++) {
        used += gathbuff[2 * il];
        discarded += gathbuff[2 * il + 1];
    }
}
#endif

void MonteCarlo::ParseMCMCConfig(std::string file)
{
    bool startFromCentralValues = false; // MCMCInitialPosition CentralValues
    bool initialPositionSet = false; // an explicit MCMCInitialPosition line
    std::ifstream ifile(file.c_str());
    if (!ifile.is_open())
        throw std::runtime_error("\nERROR: " + MCMCConf + " does not exist. Make sure to specify a valid Monte Carlo configuration file.\n");
    std::string line;
    HEPfitPTConfig pt;
    HEPfitWarmupConfig warmup;
    HEPfitProposalConfig proposal;
    std::string preRunData;
    while (std::getline(ifile, line)) {
        if (pt.ParseLine(line) || warmup.ParseLine(line) || proposal.ParseLine(line)) continue;
        if (!line.empty() && *line.rbegin() == '\r') line.erase(line.length() - 1); // for CR+LF
        if (line.empty() || line.at(0) == '#')
            continue;
        boost::char_separator<char> sep(" \t");
        boost::tokenizer<boost::char_separator<char> > tok(line, sep);
        boost::tokenizer<boost::char_separator<char> >::iterator beg = tok.begin();
        if (beg == tok.end() || beg->at(0) == '#') continue;
        if (beg->compare("NChains") == 0) {
            ++beg;
            if (isdigit(beg->at(0)) && atoi((*beg).c_str()) > 0) MCEngine.setNChains(atoi((*beg).c_str()));
            else if (isdigit(beg->at(0)) && atoi((*beg).c_str()) == 0) 
                if (MCEngine.getMPIWorldSize() > 1) MCEngine.setNChains(MCEngine.getMPIWorldSize());
                else throw std::runtime_error("\nERROR: NChains in the MonteCarlo configuration file: " + MCMCConf + " can only be an integer > 0.\n");
            else
                throw std::runtime_error("\nERROR: NChains in the MonteCarlo configuration file: " + MCMCConf + " can only be an integer >= 0.\n");
        } else if (beg->compare("PrerunMaxIter") == 0) {
            ++beg;
            if (isdigit(beg->at(0)) && atoi((*beg).c_str()) > 0) MCEngine.SetNIterationsPreRunMax(atoi((*beg).c_str()));
            else
                throw std::runtime_error("\nERROR: PrerunMaxIter in the MonteCarlo configuration file: " + MCMCConf + " can only be an integer > 0.\n");
        } else if (beg->compare("NIterationsUpdateMax") == 0) {
            ++beg;
            if (isdigit(beg->at(0)) && atoi((*beg).c_str()) > 0) MCEngine.SetNIterationsPreRunCheck(atoi((*beg).c_str()));
            else
                throw std::runtime_error("\nERROR: NIterationsUpdateMax in the MonteCarlo configuration file: " + MCMCConf + " can only be an integer > 0.\n");
        } else if (beg->compare("NIterationsPreRunFactorized") == 0) {
            ++beg;
            if (isdigit(beg->at(0)) && atoi((*beg).c_str()) >= 0) setFactorizedPreRun(MCEngine, atoi((*beg).c_str()), 0);
            else
                throw std::runtime_error("\nERROR: NIterationsPrerunFactorized in the MonteCarlo configuration file: " + MCMCConf + " can only be a non-negative integer.\n");
        } else if (beg->compare("Seed") == 0) {
            ++beg;
            if (!isdigit(beg->at(0))) throw std::runtime_error("\nERROR: Seed in the MonteCarlo configuration file: " + MCMCConf + " can only be a number.\n");
            int seed = atoi((*beg).c_str());
            if (seed != 0)
                MCEngine.SetRandomSeed(seed);
        } else if (beg->compare("Iterations") == 0) {
            ++beg;
            if (isdigit(beg->at(0))) MCEngine.SetNIterationsRun(atoi((*beg).c_str()));
            else
                throw std::runtime_error("\nERROR: Iterations in the MonteCarlo configuration file: " + MCMCConf + " can only be an integer.\n");
        } else if (beg->compare("MinimumEfficiency") == 0) {
            ++beg;
            double efficiency = atof((*beg).c_str());
            if (efficiency > 0. && efficiency <= 1.) MCEngine.SetMinimumEfficiency(efficiency);
            else
                throw std::runtime_error("\nERROR: MinimumEfficiency in the MonteCarlo configuration file: " + MCMCConf + " can only be a real number greater than 0.0 and less than or equal to 1.0.\n");
        } else if (beg->compare("MaximumEfficiency") == 0) {
            ++beg;
            double efficiency = atof((*beg).c_str());
            if (efficiency > 0. && efficiency <= 1.) MCEngine.SetMaximumEfficiency(efficiency);
            else
                throw std::runtime_error("\nERROR: MaximumEfficiency in the MonteCarlo configuration file: " + MCMCConf + " can only be a real number greater than 0.0 and less than or equal to 1.0.\n");
        } else if (beg->compare("RValueForConvergence") == 0) {
            ++beg;
            double rvalue = atof((*beg).c_str());
            if (rvalue > 1. ) MCEngine.SetRValueParametersCriterion(rvalue);
            else
                throw std::runtime_error("\nERROR: RValueForConvergence in the MonteCarlo configuration file: " + MCMCConf + " can only be a real number greater than 1.0.\n");
        } else if (beg->compare("WriteChain") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) writechains = (beg->compare("true") == 0);
            else
                throw std::runtime_error("\nERROR: WriteChain in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("WriteMCMCWeights") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) writeMCMCweights = (beg->compare("true") == 0);
            else
                throw std::runtime_error("\nERROR: WriteMCMCWeights in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("FindModeWithMinuit") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) FindModeWithMinuit = (beg->compare("true") == 0);
            else
                throw std::runtime_error("\nERROR: FindModeWithMinuit in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("ParallelMinuit") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) ParallelMinuit = (beg->compare("true") == 0);
            else
                throw std::runtime_error("\nERROR: ParallelMinuit in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("RunMinuitOnly") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) RunMinuitOnly = (beg->compare("true") == 0);
            else
                throw std::runtime_error("\nERROR: RunMinuitOnly in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("AdaptiveHessianStep") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) AdaptiveHessianStep = (beg->compare("true") == 0);
            else
                throw std::runtime_error("\nERROR: AdaptiveHessianStep in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("HessianRelativeStep") == 0) {
            ++beg;
            HessianRelativeStep = atof((*beg).c_str());
            if (HessianRelativeStep <= 0.)
                throw std::runtime_error("\nERROR: HessianRelativeStep in the MonteCarlo configuration file: " + MCMCConf + " must be positive.\n");
        } else if (beg->compare("HessianTarget") == 0) {
            ++beg;
            HessianTarget = atof((*beg).c_str());
            if (HessianTarget <= 0.)
                throw std::runtime_error("\nERROR: HessianTarget in the MonteCarlo configuration file: " + MCMCConf + " must be positive.\n");
        } else if (beg->compare("RefineHessianSoftDirections") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) RefineHessianSoftDirections = (beg->compare("true") == 0);
            else
                throw std::runtime_error("\nERROR: RefineHessianSoftDirections in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("HessianSoftThreshold") == 0) {
            ++beg;
            HessianSoftThreshold = atof((*beg).c_str());
            if (HessianSoftThreshold <= 0.)
                throw std::runtime_error("\nERROR: HessianSoftThreshold in the MonteCarlo configuration file: " + MCMCConf + " must be positive.\n");
        } else if (beg->compare("HessianSoftPasses") == 0) {
            ++beg;
            int passes = atoi((*beg).c_str());
            if (passes < 1)
                throw std::runtime_error("\nERROR: HessianSoftPasses in the MonteCarlo configuration file: " + MCMCConf + " must be a positive integer.\n");
            HessianSoftPasses = passes;
        } else if (beg->compare("HessianSoftTarget") == 0) {
            ++beg;
            HessianSoftTarget = atof((*beg).c_str());
            if (HessianSoftTarget < 0.)
                throw std::runtime_error("\nERROR: HessianSoftTarget in the MonteCarlo configuration file: " + MCMCConf + " must be positive, or 0 for the default.\n");
        } else if (beg->compare("CrossCheckHessian") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) CrossCheckHessian = (beg->compare("true") == 0);
            else
                throw std::runtime_error("\nERROR: CrossCheckHessian in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("HessianPoints") == 0) {
            std::istringstream input(line);
            std::string key;
            input >> key >> std::ws;
            if (input.peek() == '#' || !(input >> std::quoted(HessianPoints)) || HessianPoints.empty()
                    || (!(input >> std::ws).eof() && input.peek() != '#'))
                throw std::runtime_error("HessianPoints requires exactly one file name (quote paths containing spaces).");
        } else if (beg->compare("ComputeHessianOnly") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) ComputeHessianOnly = (beg->compare("true") == 0);
            else
                throw std::runtime_error("\nERROR: ComputeHessianOnly in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("CalculateNormalization") == 0) {
            ++beg;
            /* 'true' predates the choice of method and has always meant the Laplace estimate. */
            if (beg->compare("true") == 0) CalculateNormalization = "LME";
            else if (beg->compare("false") == 0 || beg->compare("LME") == 0 || beg->compare("MC") == 0) CalculateNormalization = *beg;
            else
                throw std::runtime_error("\nERROR: CalculateNormalization in the MonteCarlo configuration file: " + MCMCConf + " can only be 'false', 'LME', 'MC' or 'true' (same as 'LME').\n");
        } else if (beg->compare("NIterationNormalizationMC") == 0) {
            ++beg;
            if (isdigit(beg->at(0))) NIterationNormalizationMC = atoi((*beg).c_str());
            else
                throw std::runtime_error("\nERROR: NIterationNormalizationMC in the MonteCarlo configuration file: " + MCMCConf + " can only be an integer.\n");
        } else if (beg->compare("PrintAllMarginalized") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) PrintAllMarginalized = (beg->compare("true") == 0);
            else
                throw std::runtime_error("\nERROR: PrintAllMarginalized in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("PrintCorrelationMatrix") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) PrintCorrelationMatrix = (beg->compare("true") == 0);
            else
                throw std::runtime_error("\nERROR: PrintCorrelationMatrix in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("PrintKnowledgeUpdatePlots") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) PrintKnowledgeUpdatePlots = (beg->compare("true") == 0);
            else
                throw std::runtime_error("\nERROR: PrintKnowledgeUpdatePlots in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("PrintParameterPlot") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) PrintParameterPlot = (beg->compare("true") == 0);
            else
                throw std::runtime_error("\nERROR: PrintParameterPlot in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("PrintTrianglePlot") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) PrintTrianglePlot = (beg->compare("true") == 0);
            else
                throw std::runtime_error("\nERROR: PrintTrianglePlot in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("WritePreRunData") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) WritePreRunData = (beg->compare("true") == 0);
            else
                throw std::runtime_error("\nERROR: WritePreRunData in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("ReadPreRunData") == 0) {
            ++beg;
            preRunData = *beg;
        } else if (beg->compare("MultivariateProposal") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) MCEngine.SetProposeMultivariate((beg->compare("true") == 0));
            else
                throw std::runtime_error("\nERROR: MultivariateProposal in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("Histogram1DSmooth") == 0) {
            ++beg;
            if (beg->compare("true") == 0) {
                MCEngine.setSmooth(1);
            } else if (beg->compare("false") == 0) {
                MCEngine.setSmooth(0); /* Default */
            } else if (isdigit(beg->at(0))) {
                if (atoi((*beg).c_str()) >= 0 && atoi((*beg).c_str()) <= 5) MCEngine.setSmooth(atoi((*beg).c_str()));
            } else
                throw std::runtime_error("\nERROR: Histogram1DSmooth in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true', 'false' or an integer from 0 to 5.\n");
        } else if (beg->compare("Histogram2DType") == 0) {
            ++beg;
            if (!isdigit(beg->at(0)))
                throw std::runtime_error("\nERROR: Histogram2DType in the MonteCarlo configuration file : " + MCMCConf + "can only be an integer amongst 1001 -> Lego, 101 -> Filled, 1 -> Contour.\n");
            int type = atoi((*beg).c_str());
            if (type == 1 || type == 101 || type == 1001) {
                MCEngine.setHistogram2DType(type);
            } else
                throw std::runtime_error("\nERROR: Histogram2DType in the MonteCarlo configuration file : " + MCMCConf + "can only be an integer amongst 1001 -> Lego, 101 -> Filled, 1 -> Contour.\n");
        } else if (beg->compare("MCMCInitialPosition") == 0) {
            ++beg;
            startFromCentralValues = false; // the last MCMCInitialPosition line wins
            initialPositionSet = true;
            if (beg->compare("Center") == 0) {
                MCEngine.SetInitialPositionScheme(BCEngineMCMC::kInitCenter);
            } else if (beg->compare("RandomUniform") == 0) {
                MCEngine.SetInitialPositionScheme(BCEngineMCMC::kInitRandomUniform);
            } else if (beg->compare("RandomPrior") == 0) {
                MCEngine.SetInitialPositionScheme(BCEngineMCMC::kInitRandomPrior);
            } else if (beg->compare("CentralValues") == 0) {
                startFromCentralValues = true;
            } else
                throw std::runtime_error("\nERROR: MCMCInitialPosition in MonteCarlo config file: " + MCMCConf + " can only be 'Center', 'CentralValues', 'RandomUniform' or 'RandomPrior'.\n");
        } else if (beg->compare("PrintLogo") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) MCEngine.setPrintLogo((beg->compare("true") == 0));
            else
                throw std::runtime_error("\nERROR: PrintLogo in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("NoHistogramLegend") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) MCEngine.setNoLegend((beg->compare("true") == 0));
            else
                throw std::runtime_error("\nERROR: PrintLogo in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("PrintLoglikelihoodPlots") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) MCEngine.setPrintLoglikelihoodPlots((beg->compare("true") == 0));
            else
                throw std::runtime_error("\nERROR: PrintLoglikelihoodPlots in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
            if (beg->compare("true") == 0) gSystem->MakeDirectory((ObsDirName + "/LogLikelihoodPlots").c_str());
        } else if (beg->compare("WriteLogLikelihoodChain") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) MCEngine.setWriteLogLikelihoodChain((beg->compare("true") == 0));
            else
                throw std::runtime_error("\nERROR: WriteLogLikelihoodChain in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("WriteParametersChains") == 0) {
            ++beg;
            if (beg->compare("true") == 0 || beg->compare("false") == 0) MCEngine.setWriteParametersChain((beg->compare("true") == 0));
            else
                throw std::runtime_error("\nERROR: WriteParametersChain in the MonteCarlo configuration file: " + MCMCConf + " can only be 'true' or 'false'.\n");
        } else if (beg->compare("Histogram2DAlpha") == 0) {
            ++beg;
            double alpha = atof((*beg).c_str());
            if (alpha > 0. && alpha <= 1.) MCEngine.setAlpha2D(alpha);
            else
                throw std::runtime_error("\nERROR: Histogram2DAlpha in the MonteCarlo configuration file: " + MCMCConf + " can only be a real number greater than 0.0 and less than or equal to 1.0.\n");
        } else if (beg->compare("NBinsHistogram1D") == 0) {
            ++beg;
            int nBins1D = atoi((*beg).c_str());
            if (nBins1D > 0) MCEngine.setNBins1D(nBins1D);
            else if (nBins1D == 0) MCEngine.setNBins1D(NBINS1D);
            else throw std::runtime_error("\nERROR: NBinsHistogram1D in the MonteCarlo configuration file: " + MCMCConf + " can only be a integer greater than 0 or 0 to set to default value (100).\n");
        } else if (beg->compare("NBinsHistogram2D") == 0) {
            ++beg;
            int nBins2D = atoi((*beg).c_str());
            if (nBins2D > 0) MCEngine.setNBins2D(nBins2D);
            else if (nBins2D == 0) MCEngine.setNBins2D(NBINS2D);
            else throw std::runtime_error("\nERROR: NBinsHistogram2D in the MonteCarlo configuration file: " + MCMCConf + " can only be a integer greater than 0 or 0 to set to default value (100).\n");
        } else if (beg->compare("InitialPositionAttemptLimit") == 0) {
            ++beg;
            int max_tries = atoi((*beg).c_str());
            if (max_tries > 0) MCEngine.SetInitialPositionAttemptLimit(max_tries);
            else if (max_tries == 0) MCEngine.SetInitialPositionAttemptLimit(10000);
            else throw std::runtime_error("\nERROR: InitialPositionAttemptLimit in the MonteCarlo configuration file: " + MCMCConf + " can only be a integer greater than 0 or 0 to set to default value (10000).\n");
        } else if (beg->compare("SignificantDigits") == 0) {
            ++beg;
            int significants = atoi((*beg).c_str());
            if (significants >= 0) MCEngine.setSignificants(significants);
            else throw std::runtime_error("\nERROR: SignificantDigits in the MonteCarlo configuration file: " + MCMCConf + " can only be a integer greater than 0 or 0 to set to default values.\n");
        } else if (beg->compare("HistogramBufferSize") == 0) {
            ++beg;
            int histogramBufferSize = atoi((*beg).c_str());
            if (histogramBufferSize >= 0) MCEngine.setHistogramBufferSize(histogramBufferSize);
            else throw std::runtime_error("\nERROR: HistogramBufferSize in the MonteCarlo configuration file: " + MCMCConf + " can only be a integer greater than 0 or 0 to set to default values.\n");
        } else if (beg->compare("ScaleFactorLowerLimit") == 0) {
            ++beg;
            double ScaleFactorLowerLimit = atof((*beg).c_str());
            if (ScaleFactorLowerLimit >= 0) MCEngine.SetScaleFactorLowerLimit(ScaleFactorLowerLimit);
            else throw std::runtime_error("\nERROR: ScaleFactorLowerLimit in the MonteCarlo configuration file: " + MCMCConf + " can only be a double greater or equal to 0.\n");
        } else
            throw std::runtime_error("\nERROR: Wrong keyword in MonteCarlo config file: " + MCMCConf + "\n Make sure to specify a valid Monte Carlo configuration file.\n");
    }
    proposal.ValidateRun(warmup.staged, warmup.smooth, !FileIn.empty(), !preRunData.empty(),
                         RunMinuitOnly || ComputeHessianOnly);
#ifndef HEPFIT_BAT_HAS_PROPOSAL_CACHE
    if (proposal.Enabled())
        throw std::runtime_error("SaveProposal/LoadProposal require an updated bat_MPI installation; rebuild HEPfit against it with BAT_INSTALL=OFF.");
#endif
    // A saved multivariate proposal is already using the joint kernel.
    const unsigned int factorizedPreRun = proposal.resumeAdaptation ? 0 : getFactorizedPreRun(MCEngine, 0);
    warmup.ValidateRun(MCEngine.GetNIterationsPreRunMax(), factorizedPreRun,
                       MCEngine.GetProposeMultivariate(), !FileIn.empty(), !preRunData.empty(),
                       RunMinuitOnly || ComputeHessianOnly);
    warmup.ValidateReseed(MCEngine.GetNChains(), !proposal.load.empty() && !proposal.resumeAdaptation);
    warmup.ValidateConvergence(MCEngine.GetNChains(), MCEngine.GetNIterationsRun(),
                               !proposal.load.empty() && !proposal.resumeAdaptation, proposal.warmup,
                               !FileIn.empty() || !preRunData.empty() || RunMinuitOnly || ComputeHessianOnly);
    // Every BAT version thins the production chain with SetNLag.
    if (warmup.lag != 1) MCEngine.SetNLag(warmup.lag);
#ifdef HEPFIT_BAT_HAS_CONVERGENCE_CHECKS
    // The cap limits the settling sample. BAT checks all retained production
    // draws from the ROOT tree or its own storage when WriteChain is false.
    if (warmup.convergenceWindow) {
#if !defined(BAT_HAS_FAILED_SETTLING_OUTPUT) || !BAT_HAS_FAILED_SETTLING_OUTPUT
        std::cerr << "WARNING: This BAT build cannot save failed settling draws. "
                  << "Rebuild with bat_MPI supporting failed-settling-output to retain them." << std::endl;
#endif
        MCEngine.SetConvergenceChecks(warmup.convergenceWindow, warmup.essPerChain,
                                     OutFile.substr(0, OutFile.size() - 5) + "_convergence.csv",
                                     warmup.maxDrawsPerChain);
    }
    if (!warmup.targets.empty()) {
#if defined(BAT_HAS_TARGET_CONVERGENCE) && BAT_HAS_TARGET_CONVERGENCE
        std::vector<std::string> freeNames;
        for (unsigned p = 0; p < MCEngine.GetNParameters(); ++p)
            if (!MCEngine.GetParameter(p).Fixed()) freeNames.push_back(MCEngine.GetParameter(p).GetName());
        BCEngineMCMC::ProductionPolicy policy;
        policy.check_interval = warmup.checkInterval;
        policy.max_iterations = warmup.maxIterations;
        policy.ess_advisory = warmup.advisoryESS;
        policy.interval_tolerance = warmup.intervalTolerance;
        policy.scale_tolerance = warmup.ScaleTolerance();
        for (const auto& name : warmup.ResolveTargets(freeNames)) {
            policy.targets.emplace_back(name);
            std::cout << "Convergence target: " << name << std::endl;
        }
        MCEngine.SetProductionPolicy(policy);
#else
        throw std::runtime_error("ConvergenceTarget requires bat_MPI with target-convergence. Rebuild HEPfit against it with BAT_INSTALL=OFF.");
#endif
    }
#else
    if (warmup.convergenceWindow)
        throw std::runtime_error("ConvergenceWindow requires bat_MPI with full production diagnostics "
                                 "(BAT_HAS_FULL_PRODUCTION_CONVERGENCE). Rebuild HEPfit against it with BAT_INSTALL=OFF.");
#endif
#ifndef HEPFIT_BAT_HAS_CHAIN_RESEEDING
    if (warmup.chainReseed)
        throw std::runtime_error("ChainReseed requires an updated bat_MPI installation; rebuild HEPfit against it with BAT_INSTALL=OFF.");
#endif
#ifndef HEPFIT_BAT_HAS_STAGED_WARMUP
    if (warmup.staged)
        throw std::runtime_error("PreRunPolicy staged requires an updated bat_MPI installation; rebuild HEPfit against it with BAT_INSTALL=OFF.");
#else
    MCEngine.SetPreRunPolicy(warmup.staged ? BCEngineMCMC::kPreRunStaged : BCEngineMCMC::kPreRunLegacy,
                             warmup.settlingSweeps);
    if (FileIn.empty() && !RunMinuitOnly && !ComputeHessianOnly)
        MCEngine.SetPreRunStatusOutput(OutFile.substr(0, OutFile.size() - 5) + "_warmup_status.csv");
#endif
#ifndef HEPFIT_BAT_HAS_SMOOTH_ADAPTATION
    if (warmup.smooth)
        throw std::runtime_error("SmoothAdaptation true requires an updated bat_MPI installation; rebuild HEPfit against it with BAT_INSTALL=OFF.");
#else
    MCEngine.SetScaleAdaptation(warmup.smooth ? BCEngineMCMC::kScaleSmooth : BCEngineMCMC::kScaleLegacy);
#endif
    pt.Validate();
    pt.ValidateAdaptation(warmup.staged, !proposal.load.empty() && !proposal.resumeAdaptation, warmup.settlingSweeps,
                         MCEngine.GetNIterationsPreRunMax(), factorizedPreRun,
                         MCEngine.GetNIterationsPreRunCheck(), MCEngine.GetProposeMultivariate());
#ifndef HEPFIT_BAT_HAS_PT_TEMPERATURE_ADAPTATION
    if (pt.adaptTemperatures)
        throw std::runtime_error("PTAdaptTemperatures requires an updated bat_MPI installation; rebuild HEPfit against it with BAT_INSTALL=OFF.");
#endif
#ifndef HEPFIT_BAT_HAS_PT_RESEEDING
    if (pt.reseed)
        throw std::runtime_error("PTReseed requires an updated bat_MPI installation; rebuild HEPfit against it with BAT_INSTALL=OFF.");
#endif
#ifndef HEPFIT_BAT_HAS_INTERVAL_JUMPS
    if (pt.intervalJump)
        throw std::runtime_error("IntervalJump requires an updated bat_MPI installation; rebuild HEPfit against it with BAT_INSTALL=OFF.");
#endif
#ifndef HEPFIT_BAT_HAS_PT_GAP_FILL
    if (!pt.gapFillWeights.empty())
        throw std::runtime_error("PTGapFillWeights requires an updated bat_MPI installation; rebuild HEPfit against it with BAT_INSTALL=OFF.");
#endif
#ifndef HEPFIT_BAT_HAS_PROPOSAL_TRANSFORMS
    if (!pt.proposalTransforms.empty())
        throw std::runtime_error("ProposalTransform requires an updated bat_MPI installation; rebuild HEPfit against it with BAT_INSTALL=OFF.");
#endif
    // Both modes return before sampling, so neither kind of move would be used.
    if (!pt.proposalTransforms.empty() && (RunMinuitOnly || ComputeHessianOnly))
        throw std::runtime_error("ProposalTransform cannot be combined with RunMinuitOnly or ComputeHessianOnly: neither mode samples.");
    if (pt.intervalJump && (RunMinuitOnly || ComputeHessianOnly))
        throw std::runtime_error("IntervalJump cannot be combined with RunMinuitOnly or ComputeHessianOnly: neither mode samples.");
    if (!HessianPoints.empty() && (!ComputeHessianOnly || RunMinuitOnly))
        throw std::runtime_error("HessianPoints requires ComputeHessianOnly true (and RunMinuitOnly false).");
    parallelTempering = pt.enabled;
    ptDiagnostics = pt.diagnostics;
    if (parallelTempering) {
#ifndef HEPFIT_BAT_HAS_PT
        throw std::runtime_error("ParallelTempering requires a PT-enabled bat_MPI installation; rebuild HEPfit against it with BAT_INSTALL=OFF.");
#else
#ifndef _MPI
        throw std::runtime_error("ParallelTempering requires HEPfit configured with MPIBAT=ON.");
#endif
        if (!FileIn.empty() || !preRunData.empty())
            throw std::runtime_error("PT cannot use --loadRun or ReadPreRunData: these legacy files do not restore a tempered ensemble.");
        if (RunMinuitOnly || ComputeHessianOnly)
            throw std::runtime_error("ParallelTempering cannot be combined with RunMinuitOnly or ComputeHessianOnly.");
        const unsigned ladders = MCEngine.GetNChains();
        if (ladders < 2)
            throw std::runtime_error("PT requires NChains >= 2 independent ladders for convergence diagnostics.");
        MCEngine.SetParallelTempering(pt.temperatures, ladders, pt.swapInterval);
#ifdef HEPFIT_BAT_HAS_PT_TEMPERATURE_ADAPTATION
        MCEngine.SetPTTemperatureAdaptation(pt.adaptTemperatures, pt.adaptInterval, pt.adaptRounds, pt.adaptDamping);
        if (pt.adaptTemperatures)
            MCEngine.SetPTTemperatureAdaptationOutput(OutFile.substr(0, OutFile.size() - 5) + "_pt_temperature_adaptation.csv");
#endif
#ifdef HEPFIT_BAT_HAS_PT_RESEEDING
        // Prerun only: stuck hot replicas copy their colder neighbour (discarded samples).
        MCEngine.SetPTPreRunReseeding(pt.reseed, pt.reseedThreshold, pt.reseedMinSwaps);
        if (pt.reseed)
            MCEngine.SetPTPreRunReseedingOutput(OutFile.substr(0, OutFile.size() - 5) + "_pt_reseeds.csv");
#endif
#ifdef HEPFIT_BAT_HAS_PT_STREAMING
        if (ptDiagnostics)
            MCEngine.SetPTDiagnosticsOutput(OutFile.substr(0, OutFile.size() - 5) + "_", 1000, 100);
#endif
#ifdef HEPFIT_BAT_HAS_PT_GAP_FILL
        // Hot replicas may sample inside the gaps of flat_intervals priors; the cold chains
        // keep the true prior. BAT checks the parameters here.
        try {
            MCEngine.SetPTGapFill(pt.gapFillWeights, pt.gapFillParameters);
        } catch (const std::invalid_argument& e) {
            throw std::runtime_error(std::string("PTGapFill: ") + e.what());
        }
        if (!pt.gapFillWeights.empty())
            MCEngine.SetPTGapFillOutput(gapFillStatisticsFile(OutFile));
#endif
        MCEngine.setNChains(MCEngine.GetNChains());
        writechains = true; // Cold samples are required for production diagnostics.
#ifdef HEPFIT_BAT_HAS_CHAIN_RESEEDING
        if (warmup.chainReseed)
            MCEngine.SetPreRunReseedingOutput(OutFile.substr(0, OutFile.size() - 5) + "_pt_reseeds.csv");
#endif
        std::cout << "Parallel tempering: " << ladders << " ladders, "
                  << pt.temperatures.size() << " temperatures, "
                  << MCEngine.GetNChains() << " total replicas; saving cold chains.\n";
#endif
    }
#ifdef HEPFIT_BAT_HAS_CHAIN_RESEEDING
    // Prerun only: a chain (PT: cold slot) stuck far below the others copies another one.
    MCEngine.SetPreRunChainReseeding(warmup.chainReseed, warmup.chainReseedThreshold,
                                     warmup.chainReseedPatience, warmup.chainReseedMaxPerChain);
    if (warmup.chainReseed && !parallelTempering)
        MCEngine.SetPreRunReseedingOutput(OutFile.substr(0, OutFile.size() - 5) + "_reseeds.csv");
#endif
#ifdef HEPFIT_BAT_HAS_INTERVAL_JUMPS
    // Every sweep and replica, all phases: optional Metropolis jumps between equal-width
    // flat_intervals (sign flips), with or without PT. BAT rejects unsupported layouts here.
    try {
        MCEngine.SetIntervalJumps(pt.intervalJump, pt.intervalJumpProbability, pt.intervalJumpMaxBlock,
            pt.intervalJumpTranslate ? BCEngineMCMC::kIntervalJumpTranslate : BCEngineMCMC::kIntervalJumpMirror);
    } catch (const std::invalid_argument& e) {
        throw std::runtime_error(std::string("IntervalJump: ") + e.what());
    }
    if (pt.intervalJump)
        MCEngine.SetIntervalJumpOutput(intervalJumpStatisticsFile(OutFile));
#endif
#ifdef HEPFIT_BAT_HAS_PROPOSAL_TRANSFORMS
    // Local moves of these parameters step in log x or logit x, with the Jacobian in the
    // acceptance. Checked here against the varied parameters, and again by BAT at its
    // initialization (limits, priors).
    for (const auto& t : pt.proposalTransforms) {
        const unsigned index = MCEngine.GetParameters().Index(t.first);
        if (index >= MCEngine.GetNParameters())
            throw std::runtime_error("ProposalTransform: " + t.first + " is not a varied model parameter.");
        const BCParameter& par = MCEngine.GetParameter(index);
        const auto model = std::find_if(ModPars.begin(), ModPars.end(),
                                        [&](const ModelParameter& p) { return p.getname() == t.first; });
        if (model != ModPars.end() && model->getFlatIntervals().size() > 1)
            throw std::runtime_error("ProposalTransform: " + t.first + " has a flat_intervals prior, whose "
                                     "proposals step in its gap-free coordinate.");
        if (!t.second && par.GetLowerLimit() < 0.)
            throw std::runtime_error("ProposalTransform: log needs a lower limit >= 0, and " + t.first +
                                     " starts at " + std::to_string(par.GetLowerLimit()) + ".");
        MCEngine.SetProposalTransform(t.first, t.second ? BCEngineMCMC::kProposalLogit : BCEngineMCMC::kProposalLog);
        std::cout << "Proposals of " << t.first << " step in " << (t.second ? "logit(" : "log(") << t.first << ").\n";
    }
#endif
#ifdef HEPFIT_BAT_HAS_PROPOSAL_CACHE
    // Configure after final chain/temperature/proposal settings, before BAT initializes.
    // BAT validates the full cache against this model and saves at the end of warmup.
    if (!proposal.save.empty()) MCEngine.SetProposalFunctionOutput(proposal.save);
    if (proposal.resumeAdaptation) {
#ifdef HEPFIT_BAT_HAS_PROPOSAL_RESUME
        MCEngine.ResumeProposalFunction(proposal.load);
#else
        throw std::runtime_error("ResumeProposalAdaptation requires an updated bat_MPI installation. Rebuild HEPfit against it with BAT_INSTALL=OFF.");
#endif
    } else if (!proposal.load.empty()) MCEngine.LoadProposalFunction(proposal.load, proposal.warmup);
    if (proposal.resumeRValueHistory) {
#ifdef HEPFIT_BAT_HAS_RESUME_RVALUE_HISTORY
        MCEngine.SetResumeRValueHistory(true);
#else
        throw std::runtime_error("ResumeRValueHistory requires an updated bat_MPI installation. Rebuild HEPfit against it with BAT_INSTALL=OFF.");
#endif
    }
#endif
    if (!preRunData.empty()) ReadPreRunData(preRunData);
    else if (!proposal.load.empty()) {
        // BAT restarts every chain from the positions saved with the proposal.
        if (initialPositionSet)
            BCLog::OutWarning("MCMCInitialPosition is ignored with LoadProposal: the chains start from the positions saved in "
                              + proposal.load + ".");
    } else if (startFromCentralValues) {
        // Every chain starts from the central values given in the model configuration file.
        MCEngine.SetInitialPositions(std::vector<std::vector<double>>(MCEngine.GetNChains(), MCEngine.centralValues()));
        std::cout << "MCMC chains start from the configured central values of the parameters." << std::endl;
    } else if (MCEngine.GetInitialPositionScheme() == BCEngineMCMC::kInitCenter) {
        auto center = MCEngine.GetParameters().GetRangeCenters();
        if (MCEngine.applyFlatIntervalCenters(center))
            MCEngine.SetInitialPositions(std::vector<std::vector<double>>(MCEngine.GetNChains(), center));
    }
    if (FindModeWithMinuit || RunMinuitOnly) 
        MCEngine.SetOptimizationMethod(BCIntegrate::kOptMinuit);
    /* Have Minuit run Hesse after every Migrad that converges, also when Migrad deems its
       own approximation of the covariance matrix accurate, so that the errors and the
       Hessian in Minuit_results.txt come from the second derivatives at the mode. */
    MCEngine.GetMinuit().SetValidError(true);
    if (MCEngine.GetMaximumEfficiency() <= MCEngine.GetMinimumEfficiency()) 
        throw std::runtime_error("\nERROR: MaximumEfficiency (default 0.5) must be greater than MaximumEfficiency (default 0.15) in the MonteCarlo configuration file: " + MCMCConf + ".\n");
     if (CalculateNormalization.compare("MC") == 0 && NIterationNormalizationMC <= 0) 
        throw std::runtime_error(("\nMonteCarlo ERROR: CalculateNormalization cannot be set to MC without setting NIterationNormalizationMC > 0 in " + MCMCConf + " .\n").c_str());

    // LoadProposal is checked by BAT during warmup. Defer replacing the previous
    // fit and removing disabled diagnostics until BAT opens the production tree.
    if (!RunMinuitOnly && !ComputeHessianOnly) {
        std::vector<std::string> stale;
        if (!pt.intervalJump) stale.push_back(intervalJumpStatisticsFile(OutFile));
        if (pt.gapFillWeights.empty()) stale.push_back(gapFillStatisticsFile(OutFile));
#ifdef HEPFIT_BAT_HAS_CONVERGENCE_CHECKS
        if (!warmup.convergenceWindow)
            stale.push_back(OutFile.substr(0, OutFile.size() - 5) + "_convergence.csv");
#endif
        MCEngine.PrepareOutput(OutFile, writechains, stale);
    }
}

void MonteCarlo::ReadPreRunData(std::string file)
{
    std::ifstream ifile(file.c_str());
    if (!ifile.is_open())
        throw std::runtime_error("\nMonteCarlo::ReadPreRunData ERROR: " + file + " does not exist.\n");
    std::string line;
    bool IsEOF = false;
    std::vector<double> mode;
    std::vector<double> scale;
    do {
        IsEOF = getline(ifile, line).eof();
        if (line.empty())
            continue;   
        boost::char_separator<char> sep(" ");
        boost::tokenizer<boost::char_separator<char> > tok(line, sep);
        boost::tokenizer<boost::char_separator<char> >::iterator beg = tok.begin();
        ++beg;
        mode.push_back(atof((*beg).c_str()));
        ++beg;
        scale.push_back(atof((*beg).c_str()));
    } while (!IsEOF);
    if (mode.size() != MCEngine.GetNParameters())
        throw std::runtime_error("\nMonteCarlo::ReadPreRunData ERROR: wrong data size.\n");
    // BAT broadcasts one parameter vector to every chain. A joint proposal
    // uses a single scale, repeated on each row of the legacy file.
    MCEngine.SetInitialPositions(mode);
    if (MCEngine.GetProposeMultivariate() && !getFactorizedPreRun(MCEngine, 0))
        scale.resize(1);
    MCEngine.SetInitialScaleFactors(scale);
}

void MonteCarlo::CompareHessianWithLegacy(const std::vector<double>& point, const gslpp::matrix<double>& FirstPass)
{
    const unsigned int Npars = MCEngine.GetNParameters();
    /* The same matrix from the legacy nested stencil, 36 N^2 serial
       evaluations of the model, for comparison. */
    std::cout << std::endl;
    std::cout << " ---------------------------------------------------------- " << std::endl;
    std::cout << " Cross-check against the legacy stencil" << std::endl;
    std::cout << " (direct stencil at a relative step of " << HessianRelativeStep << ")" << std::endl;
    std::cout << std::endl;
    gslpp::matrix<double> Legacy(-MCEngine.computeHessianLegacy(point));
    double worst = 0.;
    unsigned int wi = 0, wj = 0, nelem = 0, n1 = 0, n10 = 0, nsign = 0;
    for (unsigned int i = 0; i < Npars; i++)
        for (unsigned int j = i; j < Npars; j++) {
            if (!HessianPoints.empty() && !std::isfinite(Legacy(i, j)))
                throw std::runtime_error("CrossCheckHessian: nonfinite legacy stencil for "
                                         + MCEngine.GetParameter(i).GetName() + ", " + MCEngine.GetParameter(j).GetName());
            double scale = std::max(fabs(FirstPass(i, j)), fabs(Legacy(i, j)));
            if (scale == 0.) continue;
            nelem++;
            double reldiff = fabs(FirstPass(i, j) - Legacy(i, j)) / scale;
            if (reldiff > 1.e-2) n1++;
            if (reldiff > 1.e-1) n10++;
            if (FirstPass(i, j) * Legacy(i, j) < 0.) nsign++;
            if (reldiff > worst) {
                worst = reldiff;
                wi = i;
                wj = j;
            }
        }
    std::cout << nelem << " elements compared: " << n1 << " differ by more than 1%, "
            << n10 << " by more than 10%, " << nsign << " have opposite signs." << std::endl;
    std::cout << "Largest relative difference: " << worst << " on ("
            << MCEngine.GetParameter(wi).GetName() << "," << MCEngine.GetParameter(wj).GetName() << ")" << std::endl;
    std::cout << "  direct stencil: " << FirstPass(wi, wj) << std::endl;
    std::cout << "  legacy stencil: " << Legacy(wi, wj) << std::endl;
    std::cout << std::endl;
    std::cout << "Diagonal, direct vs legacy:" << std::endl;
    for (unsigned int i = 0; i < Npars; i++)
        std::cout << "  " << MCEngine.GetParameter(i).GetName() << ": "
                << FirstPass(i, i) << "  vs  " << Legacy(i, i) << std::endl;
}

namespace {
std::string quoteHessianLabel(const std::string& value)
{
    std::string result = "\"";
    for (char c : value) { if (c == '"') result += '"'; result += c; }
    return result + '"';
}

// One physical line per point. Strip padding outside quoted fields and
// decode CSV's doubled quotes before checking names and label uniqueness.
std::vector<std::string> splitCSVLine(const std::string& line, const std::string& where, unsigned int number)
{
    const auto invalid = [&]() {
        return std::runtime_error(where + "invalid CSV quoting on line " + std::to_string(number));
    };
    std::vector<std::string> fields;
    const size_t end = !line.empty() && line.back() == '\r' ? line.size() - 1 : line.size();
    if (line.find('\r') < end) throw invalid();
    size_t pos = 0;
    for (;;) {
        while (pos < end && (line[pos] == ' ' || line[pos] == '\t')) ++pos;
        std::string field;
        if (pos < end && line[pos] == '"') {
            ++pos;
            for (;;) {
                if (pos == end) throw invalid();
                const char ch = line[pos++];
                if (ch == '"') {
                    if (pos == end || line[pos] != '"') break;
                    ++pos;
                }
                field += ch;
            }
            while (pos < end && (line[pos] == ' ' || line[pos] == '\t')) ++pos;
            if (pos < end && line[pos] != ',') throw invalid();
        } else {
            while (pos < end && line[pos] != ',') {
                if (line[pos] == '"') throw invalid();
                field += line[pos++];
            }
            while (!field.empty() && (field.back() == ' ' || field.back() == '\t')) field.pop_back();
        }
        fields.push_back(field);
        if (pos == end) break;
        ++pos;
    }
    return fields;
}
}

void MonteCarlo::RunHessianPoints()
{
    const unsigned int Npars = MCEngine.GetNParameters();
    std::ifstream in(HessianPoints.c_str());
    if (!in)
        throw std::runtime_error("HessianPoints: cannot open " + HessianPoints);
    const std::string where = "HessianPoints " + HessianPoints + ": ";
    std::string line;
    if (!std::getline(in, line))
        throw std::runtime_error(where + "empty file");
    unsigned int lineNumber = 1;
    const std::vector<std::string> header = splitCSVLine(line, where, lineNumber);
    if (header.empty() || header[0] != "label")
        throw std::runtime_error(where + "the header must start with 'label'");
    // Column of every parameter.
    std::vector<int> column(Npars, -1);
    for (unsigned int c = 1; c < header.size(); c++) {
        unsigned int i = 0;
        while (i < Npars && MCEngine.GetParameter(i).GetName() != header[c]) i++;
        if (i == Npars)
            throw std::runtime_error(where + "unknown or fixed parameter " + header[c]);
        if (column[i] >= 0)
            throw std::runtime_error(where + "parameter " + header[c] + " appears twice");
        column[i] = c;
    }
    for (unsigned int i = 0; i < Npars; i++)
        if (column[i] < 0)
            throw std::runtime_error(where + "no column for parameter " + MCEngine.GetParameter(i).GetName());

    std::vector<std::string> labels;
    std::vector<std::vector<double> > points;
    while (std::getline(in, line)) {
        ++lineNumber;
        if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
        const std::vector<std::string> fields = splitCSVLine(line, where, lineNumber);
        if (fields.size() != header.size())
            throw std::runtime_error(where + "line " + std::to_string(lineNumber) + " has " + std::to_string(fields.size())
                                     + " fields, the header " + std::to_string(header.size()));
        const std::string& label = fields[0];
        if (label.find_first_not_of(" \t") == std::string::npos || std::find(labels.begin(), labels.end(), label) != labels.end())
            throw std::runtime_error(where + "point labels must be nonempty and distinct: " + label);
        std::vector<double> point(Npars);
        for (unsigned int i = 0; i < Npars; i++) {
            const std::string& text = fields[column[i]];
            std::istringstream value(text);
            value.imbue(std::locale::classic());
            if (!(value >> point[i]) || !(value >> std::ws).eof() || !std::isfinite(point[i]))
                throw std::runtime_error(where + "bad value '" + text + "' of " + MCEngine.GetParameter(i).GetName() + " at point " + label);
            const double room = MCEngine.getDistanceToPriorBoundary(i, point[i]);
            if (!(room > 0.))
                throw std::runtime_error(where + "point " + label + ": " + MCEngine.GetParameter(i).GetName()
                                         + " lies on or outside the boundary of its range, or inside a gap of its prior");
            // The legacy stencil nests two derivatives, each reaching three steps.
            if (CrossCheckHessian && room < 6. * (MCEngine.GetParameter(i).GetRangeWidth() / NSTEPS))
                throw std::runtime_error(where + "point " + label + ": CrossCheckHessian would step outside the prior of "
                                         + MCEngine.GetParameter(i).GetName());
        }
        labels.push_back(label);
        points.push_back(point);
    }
    if (in.bad()) throw std::runtime_error(where + "error reading points");
    if (points.empty())
        throw std::runtime_error(where + "no points");

    const std::string output = "HessianPointsResults" + JobTag + ".txt";
    std::vector<gslpp::matrix<double> > hessians;
    std::vector<std::vector<double> > gradients, steps;
    std::vector<std::vector<int> > statuses;
    std::vector<double> values;
    auto write = [&]() {
        const std::string tmp = output + ".tmp";
        {
            std::ofstream out(tmp.c_str(), std::ios::trunc);
            if (!out) throw std::runtime_error("HessianPoints: cannot open " + tmp);
            out.imbue(std::locale::classic());
            out << std::setprecision(17);
            out << "HEPFIT_HESSIANS 1\nPARAMETERS " << Npars << "\n";
            for (unsigned int i = 0; i < Npars; i++) {
                const BCParameter& par = MCEngine.GetParameter(i);
                const ModelParameter& input = MCEngine.getVariedParameter(i);
                out << quoteHessianLabel(par.GetName()) << ' ' << par.GetLowerLimit() << ' ' << par.GetUpperLimit();
                if (input.getFlatIntervals().size() > 1) {
                    out << " INTERVALS " << input.getFlatIntervals().size();
                    for (const auto& interval : input.getFlatIntervals()) out << ' ' << interval.first << ' ' << interval.second;
                } else if (input.getFlatIntervals().size() == 1 || (input.geterrf() != 0. && input.geterrg() == 0.))
                    out << " FLAT";
                else
                    out << " OTHER";
                out << '\n';
            }
            out << "POINTS " << hessians.size() << '\n';
            auto row = [&](const std::vector<double>& v) {
                for (unsigned int i = 0; i < v.size(); i++) out << (i ? " " : "") << v[i];
                out << '\n';
            };
            for (unsigned int k = 0; k < hessians.size(); k++) {
                out << "POINT " << quoteHessianLabel(labels[k]) << ' ' << values[k] << '\n';
                row(points[k]);
                row(gradients[k]);
                row(steps[k]);
                for (unsigned int i = 0; i < Npars; i++) out << (i ? " " : "") << statuses[k][i];
                out << '\n';
                for (unsigned int i = 0; i < Npars; i++) {
                    for (unsigned int j = 0; j < Npars; j++) out << (j ? " " : "") << hessians[k](i, j);
                    out << '\n';
                }
            }
            out << "END\n";
            out.flush();
            if (!out) throw std::runtime_error("HessianPoints: cannot write " + tmp);
        }
        if (std::rename(tmp.c_str(), output.c_str()) != 0)
            throw std::runtime_error("HessianPoints: cannot replace " + output);
    };

    std::cout << "Computing the Hessian at " << points.size() << " points from " << HessianPoints << std::endl;
    if (RefineHessianSoftDirections && !AdaptiveHessianStep)
        BCLog::OutWarning("MonteCarlo::RunHessianPoints(): RefineHessianSoftDirections with AdaptiveHessianStep false: the refinement keeps the stiff block of the first pass, whose fixed steps are biased wherever the posterior is not quadratic over them.");
    for (unsigned int k = 0; k < points.size(); k++) {
        std::cout << std::endl << "Point " << k + 1 << " of " << points.size() << ": " << labels[k] << std::endl;
        try {
            gslpp::matrix<double> Hessian(-MCEngine.computeHessian(points[k], HessianRelativeStep, AdaptiveHessianStep,
                                                                  HessianTarget, true));
            gradients.push_back(MCEngine.getHessianGradient());
            values.push_back(MCEngine.getHessianCentreValue());
            steps.push_back(MCEngine.getDerivativeSteps());
            statuses.push_back(MCEngine.getDerivativeStepStatus());
            unsigned int nflat = 0, nfail = 0, nnan = 0;
            for (int st : statuses.back()) { nflat += st == 2; nfail += st == 3; }
            for (double g : gradients.back()) nnan += !std::isfinite(g);
            std::cout << "  log posterior " << values.back() << "; " << nflat << " parameters flat on the stencil, "
                      << nfail << " unusable, " << nnan << " unresolved gradients" << std::endl;
            if (CrossCheckHessian) CompareHessianWithLegacy(points[k], Hessian);
            if (RefineHessianSoftDirections && nfail)
                BCLog::OutWarning("Skipping soft-direction refinement because some derivatives are unusable.");
            else if (RefineHessianSoftDirections) {
                for (unsigned int pass = 0; pass < HessianSoftPasses; pass++) {
                    Hessian = MCEngine.refineHessianSoftDirections(points[k], Hessian, HessianSoftThreshold, HessianSoftTarget,
                            pass == 0 ? 0. : MCEngine.getHessianNoise());
                    for (unsigned int i = 0; i < Npars; ++i)
                        for (unsigned int j = 0; j < Npars; ++j)
                            if (!std::isfinite(Hessian(i, j)))
                                throw std::runtime_error("nonfinite Hessian after soft-direction refinement");
                }
            }
            hessians.push_back(Hessian);
        } catch (const std::exception& e) {
            throw std::runtime_error(where + "point " + labels[k] + ": " + e.what());
        }
        write();
    }
}

void MonteCarlo::RunParallelMinuit()
{
    std::vector<double> mode(MCEngine.findModeParallel());
    /* The Hessian at the mode, in parallel and with the options of ComputeHessianOnly,
       instead of Hesse. */
    gslpp::matrix<double> Hessian(-MCEngine.computeHessian(mode, HessianRelativeStep, AdaptiveHessianStep, HessianTarget));
    if (RefineHessianSoftDirections)
        for (unsigned int pass = 0; pass < HessianSoftPasses; pass++)
            Hessian = MCEngine.refineHessianSoftDirections(mode, Hessian, HessianSoftThreshold, HessianSoftTarget,
                    pass == 0 ? 0. : MCEngine.getHessianNoise());
    std::ofstream(("Minuit_results" + JobTag + ".txt").c_str()) << MCEngine.writeMinuitResults(&Hessian);
}

void MonteCarlo::addCustomObservableType(const std::string name, std::function<Observable*() > funct) {
    myInputParser.addCustomObservableType(name, funct);
}
